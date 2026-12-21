#include "fastdia/library_io.hpp"

#include "fastdia/mods.hpp"
#include "fastdia/pipeline.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace fastdia {

namespace {

std::string lower(std::string s) {
  for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return s;
}

bool site_fits(const ModDef& d, int kind, char aa) {  // kind 0 residue, 1 N-term, 2 C-term
  if (kind == 0) return d.pos == ModPos::Residue && d.aa == aa;
  if (kind == 1) return (d.pos == ModPos::PeptideN || d.pos == ModPos::ProteinN) && (!d.aa || d.aa == aa);
  return (d.pos == ModPos::PeptideC || d.pos == ModPos::ProteinC) && (!d.aa || d.aa == aa);
}

// A modification written in a library ("UniMod:35", "+15.995", "Oxidation", "Oxidation (M)",
// "Acetyl (Protein N-term)") on residue aa: index into mod_table(), or -1.
int resolve_mod(const std::string& text, int kind, char aa) {
  static std::unordered_map<std::string, int> cache;
  const std::string ck = text + '\x01' + char('0' + kind) + aa;
  const auto hit = cache.find(ck);
  if (hit != cache.end()) return hit->second;
  const auto& t = mod_table();
  int found = -1;
  const int direct = find_mod(text);
  if (direct >= 0 && site_fits(t[direct], kind, aa)) found = direct;
  const std::string low = lower(text);
  int unimod = -1;
  if (low.rfind("unimod:", 0) == 0) unimod = std::atoi(low.c_str() + 7);
  double mass = 0;
  bool is_mass = false;
  if (!low.empty() && (low[0] == '+' || low[0] == '-' || std::isdigit(static_cast<unsigned char>(low[0])))) {
    char* end = nullptr;
    mass = std::strtod(low.c_str(), &end);
    is_mass = end && *end == 0;
  }
  // "Oxidation (M)" whose site does not fit exactly: take the name part
  std::string name = low;
  const size_t paren = name.rfind(" (");
  if (paren != std::string::npos) name = name.substr(0, paren);
  for (int k = 0; found < 0 && k < static_cast<int>(t.size()); ++k) {
    if (!site_fits(t[k], kind, aa)) continue;
    if ((unimod >= 0 && t[k].unimod == unimod) || (is_mass && std::abs(t[k].mass - mass) < 0.01) ||
        (unimod < 0 && !is_mass && lower(t[k].name) == name))
      found = k;
  }
  cache.emplace(ck, found);
  return found;
}

}  // namespace

bool parse_modified_sequence(const std::string& in, std::string& out) {
  out.clear();
  std::vector<Residue> res;
  std::string pending_n;                 // N-terminal modification written before the first residue
  std::vector<std::string> after_last;   // modifications after a residue that are not residue mods
  for (size_t i = 0; i < in.size(); ++i) {
    const char c = in[i];
    if (c == '_' || c == '.') continue;
    if (c == '(' || c == '[') {
      const char close = c == '(' ? ')' : ']';
      // brackets may nest, e.g. [Label:13C(6) (K)]
      size_t e = i + 1;
      for (int depth = 1; e < in.size(); ++e) {
        if (in[e] == c) ++depth;
        if (in[e] == close && --depth == 0) break;
      }
      if (e >= in.size()) return false;
      const std::string mod = in.substr(i + 1, e - i - 1);
      i = e;
      if (res.empty()) {
        if (!pending_n.empty()) return false;
        pending_n = mod;
        continue;
      }
      Residue& r = res.back();
      if (r.aa == 'C' && r.rmod < 0 &&
          (mod == "UniMod:4" || mod == "+57.021" || mod == "+57.0215" || mod == "Carbamidomethyl" ||
           mod == "Carbamidomethyl (C)")) {
        r.rmod = resolve_mod("UniMod:4", 0, 'C');
        continue;
      }
      const int k = r.rmod < 0 ? resolve_mod(mod, 0, r.aa) : -1;
      if (k >= 0) { r.rmod = k; continue; }
      after_last.push_back(mod);  // only valid as a C-terminal modification of the last residue
      after_last.push_back(std::to_string(res.size()));
      continue;
    }
    if (residue_mass(c) < 0 || c < 'A' || c > 'Z') return false;
    Residue r;
    r.aa = c;
    res.push_back(r);
  }
  if (res.empty()) return false;
  if (!pending_n.empty()) {
    const int k = resolve_mod(pending_n, 1, res.front().aa);
    if (k < 0) return false;
    res.front().nmod = k;
  }
  for (size_t j = 0; j < after_last.size(); j += 2) {
    if (std::stoul(after_last[j + 1]) != res.size() || res.back().cmod >= 0) return false;
    const int k = resolve_mod(after_last[j], 2, res.back().aa);
    if (k < 0) return false;
    res.back().cmod = k;
  }
  for (const Residue& r : res) out.push_back(residue_code(r));
  return true;
}

namespace {

std::vector<std::string> split(const std::string& line, char sep) {
  std::vector<std::string> f;
  size_t a = 0;
  while (true) {
    const size_t b = line.find(sep, a);
    std::string v = line.substr(a, b == std::string::npos ? std::string::npos : b - a);
    if (v.size() >= 2 && v.front() == '"' && v.back() == '"') v = v.substr(1, v.size() - 2);
    f.push_back(std::move(v));
    if (b == std::string::npos) break;
    a = b + 1;
  }
  return f;
}

int find_col(const std::vector<std::string>& header, std::initializer_list<const char*> names) {
  for (const char* n : names)
    for (size_t i = 0; i < header.size(); ++i)
      if (header[i] == n) return static_cast<int>(i);
  return -1;
}

}  // namespace

Library read_library_table(const std::string& path, const ImportParams& p, ImportStats* stats) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot open library " + path);
  std::string line;
  if (!std::getline(f, line)) throw std::runtime_error("empty library " + path);
  if (!line.empty() && line.back() == '\r') line.pop_back();
  const char sep = line.find('\t') != std::string::npos ? '\t' : ',';
  const auto header = split(line, sep);
  const int c_mod = find_col(header, {"Modified.Sequence", "ModifiedPeptide", "FullUniModPeptideName", "ModifiedPeptideSequence", "modified_sequence"});
  const int c_z = find_col(header, {"Precursor.Charge", "PrecursorCharge", "charge"});
  const int c_rt = find_col(header, {"RT", "Tr_recalibrated", "iRT", "NormalizedRetentionTime", "RetentionTime", "rt"});
  const int c_prot = find_col(header, {"Protein.Ids", "ProteinId", "Protein.Group", "ProteinGroup", "ProteinName", "UniprotID", "proteins"});
  const int c_fmz = find_col(header, {"Product.Mz", "ProductMz", "FragmentMz", "fragment_mz"});
  const int c_fint = find_col(header, {"Relative.Intensity", "LibraryIntensity", "RelativeIntensity", "fragment_intensity"});
  const int c_ftype = find_col(header, {"Fragment.Type", "FragmentType", "fragment_type"});
  const int c_fnum = find_col(header, {"Fragment.Series.Number", "FragmentSeriesNumber", "FragmentNumber", "fragment_number"});
  const int c_fz = find_col(header, {"Fragment.Charge", "FragmentCharge", "fragment_charge"});
  const int c_loss = find_col(header, {"Fragment.Loss.Type", "FragmentLossType"});
  const int c_decoy = find_col(header, {"Decoy", "decoy"});
  const int c_genes = find_col(header, {"Genes", "GeneName", "genes"});
  std::string missing;
  auto need = [&](int c, const char* what) { if (c < 0) missing += std::string(missing.empty() ? "" : ", ") + what; };
  need(c_mod, "modified sequence"); need(c_z, "precursor charge"); need(c_rt, "RT"); need(c_prot, "proteins");
  need(c_fmz, "fragment m/z"); need(c_fint, "fragment intensity"); need(c_ftype, "fragment type");
  need(c_fnum, "fragment number"); need(c_fz, "fragment charge");
  if (!missing.empty()) {
    std::string cols;
    for (const auto& h : header) cols += (cols.empty() ? "" : ", ") + h;
    throw std::runtime_error("library " + path + " lacks columns for: " + missing + ". Columns found: " + cols);
  }
  ImportStats st;
  for (int c : {c_mod, c_z, c_rt, c_prot, c_fmz, c_fint, c_ftype, c_fnum, c_fz, c_loss, c_decoy})
    if (c >= 0) st.columns += (st.columns.empty() ? "" : ", ") + header[c];

  Library lib;
  std::unordered_map<std::string, uint32_t> prot_index;
  std::unordered_map<std::string, int64_t> row_of;  // modified sequence + charge -> row
  std::vector<double> rt_raw;
  std::string seq;
  int64_t current = -1;
  std::string current_key;
  while (std::getline(f, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    ++st.rows;
    const auto v = split(line, sep);
    if (static_cast<int>(v.size()) < static_cast<int>(header.size())) continue;
    if (c_decoy >= 0 && (v[c_decoy] == "1" || v[c_decoy] == "True" || v[c_decoy] == "true")) { ++st.library_decoys; continue; }
    const std::string key = v[c_mod] + "/" + v[c_z];
    if (key != current_key) {
      current_key = key;
      current = -1;
      const auto it = row_of.find(key);
      if (it != row_of.end()) {
        current = it->second;
        if (current >= 0 && lib.frag_stop[current] != static_cast<int64_t>(lib.frag_mz.size()))
          throw std::runtime_error("library rows of one precursor are not contiguous: " + key);
      } else {
        const int z = std::atoi(v[c_z].c_str());
        if (!parse_modified_sequence(v[c_mod], seq)) { ++st.skipped_mods; row_of[key] = -1; continue; }
        const double mz = precursor_mz(seq, z);
        int n_ox = 0;  // variable modifications
        for (char c : seq) n_ox += mod_count(c);
        if (z < p.min_charge || z > p.max_charge || mz < p.min_mz || mz > p.max_mz || n_ox > p.max_var_mods) {
          ++st.skipped_filters; row_of[key] = -1; continue;
        }
        current = lib.size();
        row_of[key] = current;
        lib.sequence.push_back(seq);
        lib.charge.push_back(static_cast<int8_t>(z));
        lib.mz.push_back(mz);
        lib.rt.push_back(0.f);
        rt_raw.push_back(std::atof(v[c_rt].c_str()));
        lib.decoy.push_back(0);
        lib.pair.push_back(-1);
        lib.prot_start.push_back(static_cast<int64_t>(lib.prot_ids.size()));
        const auto accs = split(v[c_prot], ';');
        // Genes in the table are used only when they pair up one-to-one with the proteins.
        const auto genes = c_genes >= 0 ? split(v[c_genes], ';') : std::vector<std::string>{};
        for (size_t a = 0; a < accs.size(); ++a) {
          const auto& acc = accs[a];
          if (acc.empty()) continue;
          const auto pi = prot_index.emplace(acc, static_cast<uint32_t>(lib.protein_names.size()));
          if (pi.second) { lib.protein_names.push_back(acc); lib.gene_names.push_back(""); }
          if (genes.size() == accs.size() && lib.gene_names[pi.first->second].empty())
            lib.gene_names[pi.first->second] = genes[a];
          lib.prot_ids.push_back(pi.first->second);
        }
        lib.prot_stop.push_back(static_cast<int64_t>(lib.prot_ids.size()));
        lib.frag_start.push_back(static_cast<int64_t>(lib.frag_mz.size()));
        lib.frag_stop.push_back(static_cast<int64_t>(lib.frag_mz.size()));
      }
    }
    if (current < 0) continue;
    if (c_loss >= 0 && !v[c_loss].empty() && v[c_loss] != "noloss") continue;
    const std::string& t = v[c_ftype];
    if (t.empty() || (t[0] != 'b' && t[0] != 'y')) continue;
    const int num = std::atoi(v[c_fnum].c_str()), fz = std::atoi(v[c_fz].c_str());
    const double fmz = std::atof(v[c_fmz].c_str());
    if (num < p.fragments.min_ion_number || fz > p.fragments.max_fragment_charge || fz < 1 ||
        fmz < p.fragments.min_mz || fmz > p.fragments.max_mz)
      continue;
    const float inten = static_cast<float>(std::atof(v[c_fint].c_str()));
    if (!(inten > 0)) continue;
    lib.frag_mz.push_back(static_cast<float>(fmz));
    lib.frag_int.push_back(inten);
    lib.frag_type.push_back(static_cast<uint8_t>(t[0]));
    lib.frag_num.push_back(static_cast<uint8_t>(num));
    lib.frag_charge.push_back(static_cast<uint8_t>(fz));
    lib.frag_stop[current] = static_cast<int64_t>(lib.frag_mz.size());
  }
  if (lib.size() == 0) throw std::runtime_error("no usable precursors in library " + path);
  const auto [lo, hi] = std::minmax_element(rt_raw.begin(), rt_raw.end());
  const double span = std::max(1e-9, *hi - *lo);
  for (int64_t i = 0; i < lib.size(); ++i) lib.rt[i] = static_cast<float>((rt_raw[i] - *lo) / span);
  st.precursors = lib.size();
  if (stats) *stats = st;
  lib.check();
  return lib;
}



void write_library_table(const std::string& path, const Library& lib) {
  std::ofstream o(path);
  if (!o) throw std::runtime_error("cannot write " + path);
  o.precision(9);
  o << "Precursor.Id\tModified.Sequence\tStripped.Sequence\tPrecursor.Charge\tPrecursor.Mz\tRT\tProtein.Ids\t"
       "Product.Mz\tRelative.Intensity\tFragment.Type\tFragment.Series.Number\tFragment.Charge\tFragment.Loss.Type\tDecoy\n";
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (lib.decoy[i]) continue;
    const std::string mod = diann_style(lib.sequence[i]);
    std::string stripped = unmodified_sequence(lib.sequence[i]), prots;
    for (int64_t k = lib.prot_start[i]; k < lib.prot_stop[i]; ++k)
      prots += (k > lib.prot_start[i] ? ";" : "") + lib.protein_names[lib.prot_ids[k]];
    for (int64_t f = lib.frag_start[i]; f < lib.frag_stop[i]; ++f)
      o << mod << int(lib.charge[i]) << '\t' << mod << '\t' << stripped << '\t' << int(lib.charge[i]) << '\t' << lib.mz[i]
        << '\t' << lib.rt[i] * 100.0 << '\t' << prots << '\t' << lib.frag_mz[f] << '\t' << lib.frag_int[f] << '\t'
        << char(lib.frag_type[f]) << '\t' << int(lib.frag_num[f]) << '\t' << int(lib.frag_charge[f]) << "\tnoloss\t0\n";
  }
}

void write_precursor_table(const std::string& path, const Library& lib) {
  std::ofstream o(path);
  if (!o) throw std::runtime_error("cannot write " + path);
  o.precision(9);
  o << "Modified.Sequence\tStripped.Sequence\tPrecursor.Charge\tPrecursor.Mz\tProtein.Ids\n";
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (lib.decoy[i]) continue;
    std::string stripped = unmodified_sequence(lib.sequence[i]), prots;
    for (int64_t k = lib.prot_start[i]; k < lib.prot_stop[i]; ++k)
      prots += (k > lib.prot_start[i] ? ";" : "") + lib.protein_names[lib.prot_ids[k]];
    o << diann_style(lib.sequence[i]) << '\t' << stripped << '\t' << int(lib.charge[i]) << '\t' << lib.mz[i] << '\t'
      << prots << '\n';
  }
}

// ---------------------------------------------------------------- binary cache
namespace {

// Version 2 adds the provenance lines (Library::info) after the magic; version 1 files still load.
constexpr char kMagic[8] = {'F', 'D', 'L', 'I', 'B', '0', '0', '3'};  // 3: + gene_names
constexpr char kMagicV2[8] = {'F', 'D', 'L', 'I', 'B', '0', '0', '2'};
constexpr char kMagicV1[8] = {'F', 'D', 'L', 'I', 'B', '0', '0', '1'};

template <class T>
void put(std::ofstream& o, const std::vector<T>& v) {
  const uint64_t n = v.size();
  o.write(reinterpret_cast<const char*>(&n), sizeof n);
  if (n) o.write(reinterpret_cast<const char*>(v.data()), static_cast<std::streamsize>(n * sizeof(T)));
}
void put(std::ofstream& o, const std::vector<std::string>& v) {
  const uint64_t n = v.size();
  o.write(reinterpret_cast<const char*>(&n), sizeof n);
  for (const auto& s : v) {
    const uint32_t m = static_cast<uint32_t>(s.size());
    o.write(reinterpret_cast<const char*>(&m), sizeof m);
    o.write(s.data(), m);
  }
}
template <class T>
void get(std::ifstream& in, std::vector<T>& v) {
  uint64_t n = 0;
  in.read(reinterpret_cast<char*>(&n), sizeof n);
  if (!in || n > (uint64_t(1) << 40)) throw std::runtime_error("corrupt .fdlib");
  v.resize(n);
  if (n) in.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(n * sizeof(T)));
}
void get(std::ifstream& in, std::vector<std::string>& v) {
  uint64_t n = 0;
  in.read(reinterpret_cast<char*>(&n), sizeof n);
  if (!in || n > (uint64_t(1) << 34)) throw std::runtime_error("corrupt .fdlib");
  v.resize(n);
  for (auto& s : v) {
    uint32_t m = 0;
    in.read(reinterpret_cast<char*>(&m), sizeof m);
    s.resize(m);
    in.read(&s[0], m);
  }
}

}  // namespace

void save_library(const std::string& path, const Library& lib) {
  lib.check();
  std::ofstream o(path, std::ios::binary);
  if (!o) throw std::runtime_error("cannot write " + path);
  o.write(kMagic, sizeof kMagic);
  std::vector<std::string> info;  // + the meaning of the residue codes it uses (mods.hpp)
  for (const auto& line : lib.info)
    if (line.rfind("residue-code-", 0) != 0) info.push_back(line);
  for (const auto& kv : residue_code_info(lib.sequence)) info.push_back(kv.first + "=" + kv.second);
  put(o, info);
  put(o, lib.sequence); put(o, lib.charge); put(o, lib.mz); put(o, lib.rt); put(o, lib.decoy); put(o, lib.pair);
  put(o, lib.prot_start); put(o, lib.prot_stop); put(o, lib.prot_ids); put(o, lib.protein_names);
  put(o, lib.frag_start); put(o, lib.frag_stop); put(o, lib.frag_mz); put(o, lib.frag_int);
  put(o, lib.frag_type); put(o, lib.frag_num); put(o, lib.frag_charge);
  put(o, lib.gene_names);
  if (!o) throw std::runtime_error("error writing " + path);
}

Library load_library(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot open " + path);
  char magic[8];
  in.read(magic, sizeof magic);
  const bool v3 = in && std::memcmp(magic, kMagic, sizeof magic) == 0;
  const bool v2 = v3 || (in && std::memcmp(magic, kMagicV2, sizeof magic) == 0);
  const bool v1 = in && std::memcmp(magic, kMagicV1, sizeof magic) == 0;
  if (!v1 && !v2) throw std::runtime_error(path + " is not a fastdia .fdlib file (or a newer version)");
  Library lib;
  if (v2) get(in, lib.info);
  get(in, lib.sequence); get(in, lib.charge); get(in, lib.mz); get(in, lib.rt); get(in, lib.decoy); get(in, lib.pair);
  get(in, lib.prot_start); get(in, lib.prot_stop); get(in, lib.prot_ids); get(in, lib.protein_names);
  get(in, lib.frag_start); get(in, lib.frag_stop); get(in, lib.frag_mz); get(in, lib.frag_int);
  get(in, lib.frag_type); get(in, lib.frag_num); get(in, lib.frag_charge);
  if (v3) get(in, lib.gene_names);
  if (!in) throw std::runtime_error("truncated .fdlib " + path);
  remap_residue_codes(lib.sequence, lib.info);
  lib.check();
  return lib;
}

}  // namespace fastdia
