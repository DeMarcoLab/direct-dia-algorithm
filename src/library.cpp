#include <cstdlib>
#include "fastdia/library.hpp"
#include "fastdia/mods.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace fastdia {

namespace {
constexpr double kProton = 1.007276466812;
constexpr double kWater = 18.0105646837;
}  // namespace

double residue_mass(char aa) {
  switch (aa) {
    case 'G': return 57.02146372;
    case 'A': return 71.03711379;
    case 'S': return 87.03202841;
    case 'P': return 97.05276385;
    case 'V': return 99.06841391;
    case 'T': return 101.0476785;
    case 'C': return 103.0091845 + 57.02146372;  // carbamidomethyl, fixed
    case 'L': return 113.0840640;
    case 'I': return 113.0840640;
    case 'N': return 114.0429275;
    case 'D': return 115.0269431;
    case 'Q': return 128.0585775;
    case 'K': return 128.0949630;
    case 'E': return 129.0425931;
    case 'M': return 131.0404846;
    case 'm': return 131.0404846 + 15.99491462;  // oxidation
    case 'H': return 137.0589119;
    case 'F': return 147.0684139;
    case 'R': return 156.1011110;
    case 'Y': return 163.0633285;
    case 'W': return 186.0793130;
    default: return code_mass(aa);  // other modified residues (mods.hpp)
  }
}

int64_t Library::n_targets() const {
  return static_cast<int64_t>(std::count(decoy.begin(), decoy.end(), uint8_t{0}));
}

void Library::check() const {
  const size_t n = mz.size();
  auto same = [&](size_t m, const char* what) {
    if (m != n) throw std::logic_error(std::string("library column size mismatch: ") + what);
  };
  same(sequence.size(), "sequence"); same(charge.size(), "charge"); same(rt.size(), "rt");
  same(decoy.size(), "decoy"); same(pair.size(), "pair"); same(prot_start.size(), "prot_start");
  same(prot_stop.size(), "prot_stop"); same(frag_start.size(), "frag_start");
  same(frag_stop.size(), "frag_stop");
  if (!gene_names.empty() && gene_names.size() != protein_names.size())
    throw std::logic_error("gene_names must be empty or parallel to protein_names");
  const size_t nf = frag_mz.size();
  if (frag_int.size() != nf || frag_type.size() != nf || frag_num.size() != nf || frag_charge.size() != nf)
    throw std::logic_error("fragment column size mismatch");
  for (size_t i = 0; i < n; ++i) {
    if (frag_start[i] > frag_stop[i] || frag_stop[i] > static_cast<int64_t>(nf))
      throw std::logic_error("bad fragment range");
    if (pair[i] >= static_cast<int64_t>(n)) throw std::logic_error("bad pair index");
  }
}

// ---------------------------------------------------------------- FASTA
std::vector<Protein> parse_fasta(const std::string& text) {
  std::vector<Protein> out;
  std::istringstream in(text);
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    if (line[0] == '>') {
      Protein p;
      const size_t end = line.find_first_of(" \t");
      p.accession = line.substr(1, end == std::string::npos ? std::string::npos : end - 1);
      const size_t gn = line.find(" GN=");
      if (gn != std::string::npos) {
        const size_t g0 = gn + 4, g1 = line.find_first_of(" \t", g0);
        p.gene = line.substr(g0, g1 == std::string::npos ? std::string::npos : g1 - g0);
      }
      out.push_back(std::move(p));
    } else if (!out.empty()) {
      for (char c : line)
        if (c >= 'A' && c <= 'Z') out.back().sequence.push_back(c);
    }
  }
  return out;
}

std::string uniprot_accession(const std::string& token) {
  const size_t a = token.find('|');
  if (a == std::string::npos) return token;
  const size_t b = token.find('|', a + 1);
  return token.substr(a + 1, b == std::string::npos ? std::string::npos : b - a - 1);
}

int64_t annotate_genes(Library& lib, const std::vector<Protein>& proteins) {
  std::unordered_map<std::string, std::string> gene;
  for (const auto& p : proteins) {
    if (p.gene.empty()) continue;
    gene.emplace(p.accession, p.gene);
    gene.emplace(uniprot_accession(p.accession), p.gene);
  }
  lib.gene_names.assign(lib.protein_names.size(), "");
  int64_t n = 0;
  for (size_t i = 0; i < lib.protein_names.size(); ++i) {
    auto it = gene.find(lib.protein_names[i]);
    if (it == gene.end()) it = gene.find(uniprot_accession(lib.protein_names[i]));
    if (it != gene.end()) { lib.gene_names[i] = it->second; ++n; }
  }
  return n;
}

std::vector<Protein> read_fasta(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot open FASTA: " + path);
  std::stringstream ss;
  ss << f.rdbuf();
  return parse_fasta(ss.str());
}

// ---------------------------------------------------------------- step 1
double precursor_mz(const std::string& seq, int charge) {
  double m = kWater;
  for (char c : seq) m += residue_mass(c);
  return (m + charge * kProton) / charge;
}

namespace {

bool all_known(const std::string& s) {
  for (char c : s)
    if (residue_mass(c) < 0) return false;
  return true;
}

struct ModChoice {
  std::vector<int> fixed, var;
};

ModChoice resolve_mods(const DigestParams& p) {
  ModChoice m;
  for (const auto& name : p.fixed_mods)
    for (int k : parse_mod_list(name)) m.fixed.push_back(k);
  for (const auto& name : p.var_mods)
    for (int k : parse_mod_list(name))
      if (std::find(m.fixed.begin(), m.fixed.end(), k) == m.fixed.end()) m.var.push_back(k);
  return m;
}

// Where a modification may go on peptide pep: -1 = nowhere; else the residue index.
int mod_place(const ModDef& d, const std::string& pep, size_t i, bool prot_n, bool prot_c) {
  const size_t L = pep.size();
  switch (d.pos) {
    case ModPos::Residue: return pep[i] == d.aa ? static_cast<int>(i) : -1;
    case ModPos::PeptideN: return i == 0 && (!d.aa || pep[0] == d.aa) ? 0 : -1;
    case ModPos::ProteinN: return i == 0 && prot_n && (!d.aa || pep[0] == d.aa) ? 0 : -1;
    case ModPos::PeptideC: return i == L - 1 && (!d.aa || pep[L - 1] == d.aa) ? static_cast<int>(L - 1) : -1;
    case ModPos::ProteinC: return i == L - 1 && prot_c && (!d.aa || pep[L - 1] == d.aa) ? static_cast<int>(L - 1) : -1;
  }
  return -1;
}

int slot_of(ModPos pos) {  // 0 residue, 1 N-terminal, 2 C-terminal modification of a residue
  return pos == ModPos::Residue ? 0 : (pos == ModPos::PeptideN || pos == ModPos::ProteinN) ? 1 : 2;
}

// All modified forms of peptide pep (plain residues): fixed modifications everywhere they fit, plus up to
// max_var variable ones (one per residue slot). Variants come in a fixed order: unmodified first, then by
// increasing bit mask over the variable sites (the order fastdia always used for oxidised Met).
void mod_variants(const std::string& pep, bool prot_n, bool prot_c, const ModChoice& mc, const DigestParams& p,
                  std::vector<std::string>& out) {
  const auto& t = mod_table();
  const size_t L = pep.size();
  std::vector<Residue> base(L);
  for (size_t i = 0; i < L; ++i) base[i].aa = pep[i];
  auto slot = [](Residue& r, int s) -> int& { return s == 0 ? r.rmod : s == 1 ? r.nmod : r.cmod; };
  for (int k : mc.fixed)
    for (size_t i = 0; i < L; ++i) {
      const int at = mod_place(t[k], pep, i, prot_n, prot_c);
      if (at >= 0 && slot(base[at], slot_of(t[k].pos)) < 0) slot(base[at], slot_of(t[k].pos)) = k;
    }
  struct Site { int at, s, k; };
  std::vector<Site> sites;
  for (size_t i = 0; i < L; ++i)
    for (int k : mc.var) {
      const int at = mod_place(t[k], pep, i, prot_n, prot_c);
      if (at >= 0 && slot(base[at], slot_of(t[k].pos)) < 0) sites.push_back({at, slot_of(t[k].pos), k});
    }
  auto emit = [&](const std::vector<Residue>& r) {
    std::string v(L, ' ');
    for (size_t i = 0; i < L; ++i) v[i] = residue_code(r[i]);
    out.push_back(std::move(v));
  };
  out.clear();
  emit(base);
  const int n = static_cast<int>(sites.size());
  if (n == 0 || p.max_var_mods <= 0) return;
  std::vector<Residue> r;
  auto try_set = [&](const std::vector<int>& chosen) {
    r = base;
    for (int c : chosen) {
      int& sl = slot(r[sites[c].at], sites[c].s);
      if (sl >= 0) return;  // two modifications on one slot
      sl = sites[c].k;
    }
    emit(r);
  };
  if (n <= 16) {
    std::vector<int> chosen;
    for (uint32_t mask = 1; mask < (1u << n) && static_cast<int>(out.size()) < p.max_variants; ++mask) {
      int bits = 0;
      for (uint32_t m = mask; m; m &= m - 1) ++bits;
      if (bits > p.max_var_mods) continue;
      chosen.clear();
      for (int k = 0; k < n; ++k)
        if (mask & (1u << k)) chosen.push_back(k);
      try_set(chosen);
    }
    return;
  }
  // many sites: subsets by size, up to max_variants
  std::vector<int> chosen;
  for (int size = 1; size <= p.max_var_mods && static_cast<int>(out.size()) < p.max_variants; ++size) {
    chosen.resize(size);
    for (int k = 0; k < size; ++k) chosen[k] = k;
    while (static_cast<int>(out.size()) < p.max_variants) {
      try_set(chosen);
      int k = size - 1;
      while (k >= 0 && chosen[k] == n - size + k) --k;
      if (k < 0) break;
      ++chosen[k];
      for (int j = k + 1; j < size; ++j) chosen[j] = chosen[j - 1] + 1;
    }
  }
}

}  // namespace

Library digest(const std::vector<Protein>& proteins, const DigestParams& p) {
  const ModChoice mc = resolve_mods(p);
  // peptide -> list of protein indices (deduplicated across the proteome), and where it occurs:
  // bit 1 = at a protein N-terminus, 2 = elsewhere; bit 4 = at a protein C-terminus, 8 = elsewhere
  std::unordered_map<std::string, std::pair<std::vector<uint32_t>, int>> peptides;
  std::vector<std::string> order;  // insertion order for deterministic output
  for (uint32_t pi = 0; pi < proteins.size(); ++pi) {
    const std::string& s = proteins[pi].sequence;
    std::vector<size_t> sites{0};
    for (size_t i = 0; i + 1 < s.size(); ++i)
      if ((s[i] == 'K' || s[i] == 'R') && (p.cut_before_p || s[i + 1] != 'P')) sites.push_back(i + 1);
    sites.push_back(s.size());
    // starts: every cleavage site, and position 1 after the initiator Met (Spectronaut's "toggle N-terminal M")
    const bool excise = p.met_excision && s.size() > 1 && s[0] == 'M' && (sites.size() < 3 || sites[1] != 1);
    for (size_t a = 0; a + 1 < sites.size() + (excise ? 1 : 0); ++a) {
      // a == sites.size() - 1 stands for the start after the initiator Met
      const bool met_start = excise && a == sites.size() - 1;
      const size_t start = met_start ? 1 : sites[a];
      const size_t first_end = met_start ? 1 : a + 1;  // index into sites of the first cleavage after start
      for (int mcl = 0; mcl <= p.missed_cleavages && first_end + mcl < sites.size(); ++mcl) {
        const size_t b = sites[first_end + mcl];
        const size_t len = b - start;
        if (static_cast<int>(len) < p.min_length) continue;
        if (static_cast<int>(len) > p.max_length) break;
        std::string pep = s.substr(start, len);
        if (!all_known(pep)) continue;
        const int where = (start == 0 || met_start ? 1 : 2) | (b == s.size() ? 4 : 8);
        auto it = peptides.find(pep);
        if (it == peptides.end()) {
          order.push_back(pep);
          peptides.emplace(pep, std::make_pair(std::vector<uint32_t>{pi}, where));
        } else {
          if (it->second.first.back() != pi) it->second.first.push_back(pi);
          it->second.second |= where;
        }
      }
    }
  }
  bool term_mods = false;
  for (const auto* list : {&mc.fixed, &mc.var})
    for (int k : *list) term_mods = term_mods || mod_table()[k].pos == ModPos::ProteinN || mod_table()[k].pos == ModPos::ProteinC;
  Library lib;
  lib.protein_names.reserve(proteins.size());
  for (const auto& pr : proteins) lib.protein_names.push_back(pr.accession);
  for (const auto& pr : proteins) lib.gene_names.push_back(pr.gene);
  std::vector<std::string> variants, all;
  for (const auto& pep : order) {
    const auto& entry = peptides[pep];
    const auto& prots = entry.first;
    const int where = entry.second;
    all.clear();
    // one pass per way the peptide occurs (protein terminus or not), only when protein-terminal mods are chosen
    for (int n_end : {1, 2}) {
      if (!(where & n_end) && term_mods) continue;
      for (int c_end : {4, 8}) {
        if (!(where & c_end) && term_mods) continue;
        mod_variants(pep, n_end == 1, c_end == 4, mc, p, variants);
        for (auto& v : variants)
          if (std::find(all.begin(), all.end(), v) == all.end()) all.push_back(std::move(v));
        if (!term_mods) break;
      }
      if (!term_mods) break;
    }
    for (const auto& v : all) {
      for (int z = p.min_charge; z <= p.max_charge; ++z) {
        const double mz = precursor_mz(v, z);
        if (mz < p.min_mz || mz > p.max_mz) continue;
        lib.sequence.push_back(v);
        lib.charge.push_back(static_cast<int8_t>(z));
        lib.mz.push_back(mz);
        lib.rt.push_back(0.f);
        lib.decoy.push_back(0);
        lib.pair.push_back(-1);
        lib.prot_start.push_back(static_cast<int64_t>(lib.prot_ids.size()));
        lib.prot_ids.insert(lib.prot_ids.end(), prots.begin(), prots.end());
        lib.prot_stop.push_back(static_cast<int64_t>(lib.prot_ids.size()));
        lib.frag_start.push_back(0);
        lib.frag_stop.push_back(0);
      }
    }
  }
  return lib;
}

// ---------------------------------------------------------------- step 2
void fragment_ions(const std::string& seq, int precursor_charge, const FragmentParams& fp,
                   std::vector<float>& mz, std::vector<uint8_t>& type, std::vector<uint8_t>& num,
                   std::vector<uint8_t>& charge) {
  mz.clear(); type.clear(); num.clear(); charge.clear();
  const int n = static_cast<int>(seq.size());
  std::vector<double> prefix(n + 1, 0.0);
  for (int i = 0; i < n; ++i) prefix[i + 1] = prefix[i] + residue_mass(seq[i]);
  const int zmax = std::min(fp.max_fragment_charge, std::max(1, precursor_charge - 1));
  for (int k = fp.min_ion_number; k < n; ++k) {
    const double b = prefix[k];                       // b_k neutral
    const double y = prefix[n] - prefix[n - k] + kWater;  // y_k neutral
    for (int z = 1; z <= zmax; ++z) {
      const double bmz = (b + z * kProton) / z, ymz = (y + z * kProton) / z;
      if (bmz >= fp.min_mz && bmz <= fp.max_mz) {
        mz.push_back(static_cast<float>(bmz)); type.push_back('b');
        num.push_back(static_cast<uint8_t>(k)); charge.push_back(static_cast<uint8_t>(z));
      }
      if (ymz >= fp.min_mz && ymz <= fp.max_mz) {
        mz.push_back(static_cast<float>(ymz)); type.push_back('y');
        num.push_back(static_cast<uint8_t>(k)); charge.push_back(static_cast<uint8_t>(z));
      }
    }
  }
}

namespace {

// Retention coefficients (Guo et al. 1986, pH 2), used only by the heuristic predictor.
double hydrophobicity(char aa) {
  switch (aa) {
    case 'W': return 8.8; case 'F': return 8.1; case 'L': return 8.1; case 'I': return 7.4;
    case 'M': return 5.5; case 'm': return 2.5; case 'V': return 5.0; case 'Y': return 4.5;
    case 'C': return -2.2; case 'P': return 2.0; case 'A': return -0.1; case 'E': return -0.5;
    case 'T': return 0.6; case 'D': return -2.8; case 'Q': return -2.5; case 'S': return -3.7;
    case 'G': return -0.5; case 'R': return -4.5; case 'N': return -1.6; case 'H': return -3.3;
    case 'K': return -3.2; default: return 0.0;
  }
}

}  // namespace

void HeuristicPredictor::predict(Library& lib, const FragmentParams& fp) const {
  const int64_t n = lib.size();
  // RT: summed retention coefficients, length-corrected, min-max scaled to [0, 1].
  std::vector<double> h(n);
  for (int64_t i = 0; i < n; ++i) {
    double s = 0;
    for (char c : lib.sequence[i]) s += hydrophobicity(c == 'm' ? c : base_aa(c));
    h[i] = s * (1.0 - 0.3 * std::log(static_cast<double>(lib.sequence[i].size())) / std::log(30.0));
  }
  if (n > 0) {
    const auto [lo, hi] = std::minmax_element(h.begin(), h.end());
    const double span = std::max(1e-9, *hi - *lo);
    for (int64_t i = 0; i < n; ++i) lib.rt[i] = static_cast<float>((h[i] - *lo) / span);
  }
  // Fragments: all b/y ions; intensity favours y ions, cleavage N-terminal to P and
  // C-terminal to D/E, and mid-sequence ions.
  lib.frag_mz.clear(); lib.frag_int.clear(); lib.frag_type.clear();
  lib.frag_num.clear(); lib.frag_charge.clear();
  std::vector<float> mz;
  std::vector<uint8_t> type, num, ch;
  for (int64_t i = 0; i < n; ++i) {
    const std::string& s = lib.sequence[i];
    const int L = static_cast<int>(s.size());
    fragment_ions(s, lib.charge[i], fp, mz, type, num, ch);
    lib.frag_start[i] = static_cast<int64_t>(lib.frag_mz.size());
    for (size_t k = 0; k < mz.size(); ++k) {
      const int cut = type[k] == 'b' ? num[k] : L - num[k];  // bond after residue cut-1
      const char left = s[cut - 1], right = s[cut];
      double w = type[k] == 'y' ? 1.0 : 0.45;
      if (right == 'P') w *= 3.0;
      if (left == 'D' || left == 'E') w *= 1.6;
      const double x = static_cast<double>(cut) / L;  // 0..1 along the backbone
      w *= 0.4 + std::sin(3.14159265358979 * x);
      if (ch[k] > 1) w *= lib.charge[i] >= 3 ? 0.5 : 0.15;
      lib.frag_mz.push_back(mz[k]);
      lib.frag_int.push_back(static_cast<float>(w));
      lib.frag_type.push_back(type[k]);
      lib.frag_num.push_back(num[k]);
      lib.frag_charge.push_back(ch[k]);
    }
    lib.frag_stop[i] = static_cast<int64_t>(lib.frag_mz.size());
  }
}

// ---------------------------------------------------------------- step 3
std::string mutate_decoy(const std::string& target) {
  static const std::string from = "GAVLIFMPWSCTYHKRQEND";
  static const std::string to = "LLLVVLLLLTSSSSLLNDQE";
  std::string d = target;
  auto mutate = [&](size_t i) {  // the residue's own modification is dropped, terminal ones are kept
    Residue r = residue_of(d[i]);
    const size_t k = from.find(r.aa);
    if (k == std::string::npos) return;
    r.aa = to[k];
    r.rmod = -1;
    d[i] = residue_code(r);
  };
  if (d.size() >= 3) {
    mutate(1);
    if (d.size() - 2 != 1) mutate(d.size() - 2);
  }
  return d;
}

void add_decoys(Library& lib, const FragmentParams& fp) {
  const int64_t n = lib.size();
  std::vector<float> mz;
  std::vector<uint8_t> type, num, ch;
  for (int64_t i = 0; i < n; ++i) {
    if (lib.decoy[i]) continue;
    const std::string d = mutate_decoy(lib.sequence[i]);
    const int L = static_cast<int>(d.size());
    // Recompute fragment m/z with the decoy sequence, keeping the target's intensity
    // for the same ion (type, number, charge).
    fragment_ions(d, lib.charge[i], fp, mz, type, num, ch);
    const int64_t row = lib.size();
    lib.sequence.push_back(d);
    lib.charge.push_back(lib.charge[i]);
    lib.mz.push_back(precursor_mz(d, lib.charge[i]));
    lib.rt.push_back(lib.rt[i]);
    lib.decoy.push_back(1);
    lib.pair.push_back(i);
    lib.pair[i] = row;
    lib.prot_start.push_back(lib.prot_start[i]);
    lib.prot_stop.push_back(lib.prot_stop[i]);
    lib.frag_start.push_back(static_cast<int64_t>(lib.frag_mz.size()));
    for (int64_t f = lib.frag_start[i]; f < lib.frag_stop[i]; ++f) {
      for (size_t k = 0; k < mz.size(); ++k) {
        if (type[k] == lib.frag_type[f] && num[k] == lib.frag_num[f] && ch[k] == lib.frag_charge[f]) {
          lib.frag_mz.push_back(mz[k]);
          lib.frag_int.push_back(lib.frag_int[f]);
          lib.frag_type.push_back(type[k]);
          lib.frag_num.push_back(num[k]);
          lib.frag_charge.push_back(ch[k]);
          break;
        }
      }
    }
    (void)L;
    lib.frag_stop.push_back(static_cast<int64_t>(lib.frag_mz.size()));
  }
}

namespace {
// DIA-NN 1.7.12 decoy mutation (src/diann.cpp, MutateAAto; CC BY 4.0) applied to a modified sequence:
// the 2nd and 2nd-to-last residues are replaced and their modifications dropped (e.g. C(UniMod:4) -> S).
std::string mutate_modseq(const std::string& s) {
  static const std::string from = "GAVLIFMPWSCTYHKRQEND", to = "LLLVVLLLLTSSSSLLNDQE";
  std::vector<std::string> res;  // residue tokens with their modifications
  for (size_t i = 0; i < s.size();) {
    std::string t(1, s[i++]);
    while (i < s.size() && (s[i] == '(' || s[i] == '[')) {
      const char close = s[i] == '(' ? ')' : ']';
      const size_t e = s.find(close, i);
      if (e == std::string::npos) break;
      t += s.substr(i, e - i + 1); i = e + 1;
    }
    res.push_back(t);
  }
  const int n = static_cast<int>(res.size());
  if (n >= 3)
    for (int p : {1, n - 2}) {
      const size_t a = from.find(res[p][0]);
      if (a != std::string::npos) res[p] = std::string(1, to[a]);
    }
  std::string out;
  for (auto& t : res) out += t;
  return out;
}
}  // namespace

int64_t add_predicted_decoys(Library& lib, const Library& dec) {
  auto key = [](const std::string& s, int z) {  // same residues and modifications, any order
    return composition_key(s) + "/" + std::to_string(z);
  };
  std::unordered_multimap<std::string, int64_t> free_t;
  const int64_t nt = lib.size();
  for (int64_t i = 0; i < nt; ++i)
    if (!lib.decoy[i] && lib.pair[i] < 0) free_t.emplace(key(lib.sequence[i], lib.charge[i]), i);
  int64_t paired = 0;
  std::unordered_multimap<std::string, int64_t> mut_t;
  if (std::getenv("FASTDIA_MUTATED_DECOYS"))
    for (int64_t i = 0; i < nt; ++i)
      if (!lib.decoy[i] && lib.pair[i] < 0) mut_t.emplace(mutate_modseq(lib.sequence[i]) + "/" + std::to_string(lib.charge[i]), i);
  for (int64_t j = 0; j < dec.size(); ++j) {
    if (dec.decoy[j]) continue;
    const int64_t row = lib.size();
    int64_t t = -1;
    const auto it = free_t.find(key(dec.sequence[j], dec.charge[j]));
    if (it != free_t.end()) { t = it->second; free_t.erase(it); ++paired; }
    else if (!mut_t.empty()) {  // mutated decoys (DIA-NN rule): pair with the target that mutates to this sequence
      const auto im = mut_t.find(dec.sequence[j] + "/" + std::to_string(dec.charge[j]));
      if (im != mut_t.end() && lib.pair[im->second] < 0) { t = im->second; mut_t.erase(im); ++paired; }
    }
    lib.sequence.push_back(dec.sequence[j]);
    lib.charge.push_back(dec.charge[j]);
    lib.mz.push_back(dec.mz[j]);
    lib.rt.push_back(dec.rt[j]);
    lib.decoy.push_back(1);
    lib.pair.push_back(t);
    if (t >= 0) lib.pair[t] = row;
    const int64_t ps = static_cast<int64_t>(lib.prot_ids.size());
    lib.prot_start.push_back(t >= 0 ? lib.prot_start[t] : ps);
    lib.prot_stop.push_back(t >= 0 ? lib.prot_stop[t] : ps);
    lib.frag_start.push_back(static_cast<int64_t>(lib.frag_mz.size()));
    for (int64_t f = dec.frag_start[j]; f < dec.frag_stop[j]; ++f) {
      lib.frag_mz.push_back(dec.frag_mz[f]);
      lib.frag_int.push_back(dec.frag_int[f]);
      lib.frag_type.push_back(dec.frag_type[f]);
      lib.frag_num.push_back(dec.frag_num[f]);
      lib.frag_charge.push_back(dec.frag_charge[f]);
    }
    lib.frag_stop.push_back(static_cast<int64_t>(lib.frag_mz.size()));
  }
  return paired;
}

// ---------------------------------------------------------------- step 4
Library subset(const Library& lib, const std::vector<int64_t>& rows) {
  Library out;
  out.protein_names = lib.protein_names;
  out.gene_names = lib.gene_names;
  out.info = lib.info;  // provenance survives flatten (it used to be lost, so predicted decoys were stamped "mutation")
  std::vector<int64_t> new_row(lib.size(), -1);
  for (size_t k = 0; k < rows.size(); ++k) new_row[rows[k]] = static_cast<int64_t>(k);
  for (int64_t r : rows) {
    out.sequence.push_back(lib.sequence[r]);
    out.charge.push_back(lib.charge[r]);
    out.mz.push_back(lib.mz[r]);
    out.rt.push_back(lib.rt[r]);
    out.decoy.push_back(lib.decoy[r]);
    out.pair.push_back(lib.pair[r] >= 0 ? new_row[lib.pair[r]] : -1);
    out.prot_start.push_back(static_cast<int64_t>(out.prot_ids.size()));
    out.prot_ids.insert(out.prot_ids.end(), lib.prot_ids.begin() + lib.prot_start[r],
                        lib.prot_ids.begin() + lib.prot_stop[r]);
    out.prot_stop.push_back(static_cast<int64_t>(out.prot_ids.size()));
    out.frag_start.push_back(static_cast<int64_t>(out.frag_mz.size()));
    for (int64_t f = lib.frag_start[r]; f < lib.frag_stop[r]; ++f) {
      out.frag_mz.push_back(lib.frag_mz[f]);
      out.frag_int.push_back(lib.frag_int[f]);
      out.frag_type.push_back(lib.frag_type[f]);
      out.frag_num.push_back(lib.frag_num[f]);
      out.frag_charge.push_back(lib.frag_charge[f]);
    }
    out.frag_stop.push_back(static_cast<int64_t>(out.frag_mz.size()));
  }
  return out;
}

void flatten(Library& lib, const FlattenParams& p) {
  const int64_t n = lib.size();
  // 1. fragments: sort by intensity, keep top k above threshold, normalise
  Library tmp;
  tmp.frag_start.resize(n);
  tmp.frag_stop.resize(n);
  std::vector<int64_t> idx;
  for (int64_t i = 0; i < n; ++i) {
    idx.resize(lib.frag_stop[i] - lib.frag_start[i]);
    std::iota(idx.begin(), idx.end(), lib.frag_start[i]);
    std::stable_sort(idx.begin(), idx.end(),
                     [&](int64_t a, int64_t b) { return lib.frag_int[a] > lib.frag_int[b]; });
    const float top = idx.empty() ? 1.f : std::max(1e-12f, lib.frag_int[idx[0]]);
    tmp.frag_start[i] = static_cast<int64_t>(tmp.frag_mz.size());
    for (size_t k = 0; k < idx.size() && static_cast<int>(k) < p.top_k; ++k) {
      const float v = lib.frag_int[idx[k]] / top;
      if (v < p.min_rel_intensity) break;
      tmp.frag_mz.push_back(lib.frag_mz[idx[k]]);
      tmp.frag_int.push_back(v);
      tmp.frag_type.push_back(lib.frag_type[idx[k]]);
      tmp.frag_num.push_back(lib.frag_num[idx[k]]);
      tmp.frag_charge.push_back(lib.frag_charge[idx[k]]);
    }
    tmp.frag_stop[i] = static_cast<int64_t>(tmp.frag_mz.size());
  }
  lib.frag_start.swap(tmp.frag_start); lib.frag_stop.swap(tmp.frag_stop);
  lib.frag_mz.swap(tmp.frag_mz); lib.frag_int.swap(tmp.frag_int);
  lib.frag_type.swap(tmp.frag_type); lib.frag_num.swap(tmp.frag_num);
  lib.frag_charge.swap(tmp.frag_charge);
  // 2. precursors sorted by m/z (keeps rows of one isolation window together)
  std::vector<int64_t> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int64_t a, int64_t b) { return lib.mz[a] < lib.mz[b]; });
  lib = subset(lib, order);
}

std::string Library::info_value(const std::string& key) const {
  const std::string k = key + "=";
  for (const auto& line : info)
    if (line.compare(0, k.size(), k) == 0) return line.substr(k.size());
  return "";
}

void Library::set_info(const std::string& key, const std::string& value) {
  const std::string k = key + "=";
  for (auto& line : info)
    if (line.compare(0, k.size(), k) == 0) { line = k + value; return; }
  info.push_back(k + value);
}

}  // namespace fastdia
