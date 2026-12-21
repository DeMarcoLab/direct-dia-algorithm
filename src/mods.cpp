#include "fastdia/mods.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdio>
#include <map>
#include <mutex>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

namespace fastdia {

namespace {

struct RawMod {
  const char* name;
  const char* site;
  int unimod;
  double mass;
  const char* composition;
  bool common;
};

const RawMod kRawMods[] = {
#include "mod_table.inc"
};

// Monoisotopic residue masses (same values as residue_mass in library.cpp).
double plain_mass(char aa) {
  switch (aa) {
    case 'G': return 57.02146372; case 'A': return 71.03711379; case 'S': return 87.03202841;
    case 'P': return 97.05276385; case 'V': return 99.06841391; case 'T': return 101.0476785;
    case 'C': return 103.0091845; case 'L': return 113.0840640; case 'I': return 113.0840640;
    case 'N': return 114.0429275; case 'D': return 115.0269431; case 'Q': return 128.0585775;
    case 'K': return 128.0949630; case 'E': return 129.0425931; case 'M': return 131.0404846;
    case 'H': return 137.0589119; case 'F': return 147.0684139; case 'R': return 156.1011110;
    case 'Y': return 163.0633285; case 'W': return 186.0793130;
    default: return -1.0;
  }
}

void parse_site(const std::string& site, ModPos& pos, char& aa) {
  aa = 0;
  std::string where = site;
  const size_t caret = site.find('^');
  if (caret != std::string::npos) {
    aa = site[0];
    where = site.substr(caret + 1);
  }
  if (where == "Any_N-term") pos = ModPos::PeptideN;
  else if (where == "Protein_N-term") pos = ModPos::ProteinN;
  else if (where == "Any_C-term") pos = ModPos::PeptideC;
  else if (where == "Protein_C-term") pos = ModPos::ProteinC;
  else if (where.size() == 1) { pos = ModPos::Residue; aa = where[0]; }
  else throw std::logic_error("modification table: unknown site " + site);
}

std::vector<ModDef> build_table() {
  std::vector<ModDef> t;
  t.reserve(sizeof(kRawMods) / sizeof(kRawMods[0]));
  for (const RawMod& r : kRawMods) {
    ModDef d;
    d.name = r.name; d.site = r.site; d.unimod = r.unimod; d.mass = r.mass; d.composition = r.composition;
    d.common = r.common;
    parse_site(d.site, d.pos, d.aa);
    t.push_back(std::move(d));
  }
  return t;
}

std::string lower_compact(const std::string& s) {
  std::string o;
  for (char c : s)
    if (c != ' ' && c != '-' && c != '_') o += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return o;
}

std::string trim(const std::string& s) {
  size_t a = 0, b = s.size();
  while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
  while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
  return s.substr(a, b - a);
}

struct Lookup {
  std::unordered_map<std::string, int> by_key, by_label;
  explicit Lookup(const std::vector<ModDef>& t) {
    for (int i = 0; i < static_cast<int>(t.size()); ++i) {
      by_key.emplace(t[i].key(), i);
      by_label.emplace(lower_compact(t[i].label()), i);
    }
  }
};

const Lookup& lookup() {
  static const Lookup l(mod_table());
  return l;
}

// ---- residue codes
struct Registry {
  std::array<Residue, 256> res{};
  std::array<double, 256> mass{};
  std::map<Residue, char> code_of;
  std::vector<unsigned char> pool;
  size_t next = 0;
  std::mutex mu;
  int cam = -1, ox = -1;

  Registry() {
    const auto& t = mod_table();
    for (int i = 0; i < static_cast<int>(t.size()); ++i) {
      if (t[i].key() == "Carbamidomethyl@C") cam = i;
      if (t[i].key() == "Oxidation@M") ox = i;
    }
    mass.fill(-1.0);
    for (const char* p = "ACDEFGHIKLMNPQRSTVWY"; *p; ++p) {
      Residue r;
      r.aa = *p;
      if (*p == 'C') continue;  // 'C' is carbamidomethylated; plain C gets a code when needed
      put(static_cast<unsigned char>(*p), r);
    }
    Residue c; c.aa = 'C'; c.rmod = cam;
    put('C', c);
    Residue m; m.aa = 'M'; m.rmod = ox;
    put('m', m);
    for (int b = 0x80; b <= 0xFE; ++b) pool.push_back(static_cast<unsigned char>(b));
    for (char l = 'a'; l <= 'z'; ++l)
      if (l != 'm') pool.push_back(static_cast<unsigned char>(l));
  }

  void put(unsigned char code, const Residue& r) {
    res[code] = r;
    const auto& t = mod_table();
    double m = plain_mass(r.aa);
    for (int k : {r.rmod, r.nmod, r.cmod})
      if (k >= 0) m += (code == 'C' || code == 'm') ? (k == cam ? 57.02146372 : 15.99491462) : t[k].mass;
    mass[code] = m;
    code_of[r] = static_cast<char>(code);
  }

  char get(const Residue& r) {
    std::lock_guard<std::mutex> lock(mu);
    const auto it = code_of.find(r);
    if (it != code_of.end()) return it->second;
    if (plain_mass(r.aa) < 0) throw std::runtime_error(std::string("unknown residue ") + r.aa);
    while (next < pool.size() && res[pool[next]].aa) ++next;
    if (next >= pool.size())
      throw std::runtime_error("too many different modified residues (more than " + std::to_string(pool.size()) +
                               "): choose fewer modifications");
    const unsigned char code = pool[next++];
    put(code, r);
    return static_cast<char>(code);
  }
};

Registry& reg() {
  static Registry r;
  return r;
}

}  // namespace

std::string ModDef::label() const {
  std::string where;
  const std::string term_aa = aa ? std::string(" ") + aa : "";
  switch (pos) {
    case ModPos::Residue: where = std::string(1, aa); break;
    case ModPos::PeptideN: where = "Peptide N-term" + term_aa; break;
    case ModPos::ProteinN: where = "Protein N-term" + term_aa; break;
    case ModPos::PeptideC: where = "Peptide C-term" + term_aa; break;
    case ModPos::ProteinC: where = "Protein C-term" + term_aa; break;
  }
  return name + " (" + where + ")";
}

const std::vector<ModDef>& mod_table() {
  static const std::vector<ModDef> t = build_table();
  return t;
}

int find_mod(const std::string& s) {
  const auto& l = lookup();
  const auto k = l.by_key.find(trim(s));
  if (k != l.by_key.end()) return k->second;
  const auto b = l.by_label.find(lower_compact(s));
  if (b != l.by_label.end()) return b->second;
  // "N-term" alone means the peptide N-terminus (as in "Gln->pyro-Glu (N-term Q)")
  const std::string c = lower_compact(s);
  for (const char* from : {"(nterm", "(cterm", "(anynterm", "(anycterm"}) {
    const size_t p = c.rfind(from);
    if (p == std::string::npos) continue;
    std::string alt = c.substr(0, p) + (from[1] == 'n' || from[4] == 'n' ? "(peptidenterm" : "(peptidecterm") +
                      c.substr(p + std::string(from).size());
    const auto a = l.by_label.find(alt);
    if (a != l.by_label.end()) return a->second;
  }
  return -1;
}

std::vector<int> parse_mod_list(const std::string& list) {
  std::vector<int> out;
  std::string cur;
  int depth = 0;
  std::vector<std::string> items;
  for (char ch : list) {  // split on , or ; outside parentheses
    if (ch == '(') ++depth;
    if (ch == ')') --depth;
    if ((ch == ',' || ch == ';') && depth == 0) { items.push_back(cur); cur.clear(); }
    else cur += ch;
  }
  items.push_back(cur);
  for (std::string it : items) {
    it = trim(it);
    if (it.empty() || lower_compact(it) == "none") continue;
    int k = find_mod(it);
    if (k >= 0) {
      if (std::find(out.begin(), out.end(), k) == out.end()) out.push_back(k);
      continue;
    }
    // "Phospho (STY)": one entry per residue
    const size_t open = it.rfind(" (");
    bool ok = false;
    if (open != std::string::npos && it.back() == ')') {
      const std::string name = it.substr(0, open), res = trim(it.substr(open + 2, it.size() - open - 3));
      ok = !res.empty() && std::all_of(res.begin(), res.end(), [](char c) { return c >= 'A' && c <= 'Z'; });
      for (char r : res) {
        if (!ok) break;
        k = find_mod(name + "@" + std::string(1, r));
        if (k < 0) ok = false;
        else if (std::find(out.begin(), out.end(), k) == out.end()) out.push_back(k);
      }
    }
    if (!ok) throw std::runtime_error("unknown modification \"" + it + "\" (see: fastdia mods)");
  }
  return out;
}

std::string mod_list_label(const std::vector<int>& mods) {
  std::string s;
  for (int k : mods) s += (s.empty() ? "" : "; ") + mod_table()[k].label();
  return s.empty() ? "none" : s;
}

bool Residue::operator<(const Residue& o) const {
  return std::tie(aa, rmod, nmod, cmod) < std::tie(o.aa, o.rmod, o.nmod, o.cmod);
}

char residue_code(const Residue& r) { return reg().get(r); }

Residue residue_of(char code) { return reg().res[static_cast<unsigned char>(code)]; }

char base_aa(char code) { return reg().res[static_cast<unsigned char>(code)].aa; }

int mod_count(char code) {
  const Residue& r = reg().res[static_cast<unsigned char>(code)];
  return (r.rmod >= 0 && r.rmod != reg().cam) + (r.nmod >= 0) + (r.cmod >= 0);
}

double code_mass(char code) { return reg().mass[static_cast<unsigned char>(code)]; }

std::string unmodified_sequence(const std::string& seq) {
  std::string s = seq;
  for (char& c : s) {
    const char b = base_aa(c);
    if (b) c = b;
  }
  return s;
}

std::string unimod_sequence(const std::string& seq) {
  const auto& t = mod_table();
  auto tag = [&](int k) { return "(UniMod:" + std::to_string(t[k].unimod) + ")"; };
  std::string o;
  for (size_t i = 0; i < seq.size(); ++i) {
    const char c = seq[i];
    if (c == 'm') { o += "M(UniMod:35)"; continue; }
    if (c == 'C') { o += "C(UniMod:4)"; continue; }
    const Residue r = residue_of(c);
    if (!r.aa) { o += c; continue; }
    if (r.nmod >= 0) o += tag(r.nmod);
    o += r.aa;
    if (r.rmod >= 0) o += tag(r.rmod);
    if (r.cmod >= 0) o += tag(r.cmod);
  }
  return o;
}

std::string composition_key(const std::string& seq) {
  std::string res;
  std::vector<int> term;
  bool plain = true;
  for (char c : seq) {
    const Residue r = residue_of(c);
    if (r.nmod < 0 && r.cmod < 0) { res += c; continue; }
    plain = false;
    Residue b = r;
    b.nmod = b.cmod = -1;
    res += residue_code(b);
    if (r.nmod >= 0) term.push_back(r.nmod);
    if (r.cmod >= 0) term.push_back(-2 - r.cmod);
  }
  std::sort(res.begin(), res.end());
  if (plain) return res;
  std::sort(term.begin(), term.end());
  res += '|';
  for (int k : term) res += std::to_string(k) + ",";
  return res;
}

std::vector<std::pair<std::string, std::string>> residue_code_info(const std::vector<std::string>& seqs) {
  std::array<bool, 256> used{};
  for (const auto& s : seqs)
    for (char c : s) used[static_cast<unsigned char>(c)] = true;
  std::vector<std::pair<std::string, std::string>> out;
  const auto& t = mod_table();
  auto key = [&](int k) { return k >= 0 ? t[k].key() : std::string(); };
  for (int c = 0; c < 256; ++c) {
    if (!used[c]) continue;
    if ((c >= 'A' && c <= 'Z') || c == 'm') continue;  // fixed meaning
    const Residue r = residue_of(static_cast<char>(c));
    if (!r.aa) continue;
    char hex[8];
    std::snprintf(hex, sizeof hex, "%02x", c);
    out.emplace_back(std::string("residue-code-") + hex,
                     std::string(1, r.aa) + "|" + key(r.rmod) + "|" + key(r.nmod) + "|" + key(r.cmod));
  }
  return out;
}

void remap_residue_codes(std::vector<std::string>& seqs, const std::vector<std::string>& info) {
  std::array<char, 256> map;
  for (int c = 0; c < 256; ++c) map[c] = static_cast<char>(c);
  bool any = false;
  for (const auto& line : info) {
    if (line.rfind("residue-code-", 0) != 0) continue;
    const size_t eq = line.find('=');
    if (eq == std::string::npos || eq < 15) continue;
    const int code = std::stoi(line.substr(13, eq - 13), nullptr, 16);
    std::vector<std::string> f;
    size_t a = eq + 1;
    while (true) {
      const size_t b = line.find('|', a);
      f.push_back(line.substr(a, b == std::string::npos ? std::string::npos : b - a));
      if (b == std::string::npos) break;
      a = b + 1;
    }
    if (f.size() != 4 || f[0].size() != 1) throw std::runtime_error("bad library line: " + line);
    Residue r;
    r.aa = f[0][0];
    int* slots[3] = {&r.rmod, &r.nmod, &r.cmod};
    for (int k = 0; k < 3; ++k) {
      if (f[k + 1].empty()) continue;
      *slots[k] = find_mod(f[k + 1]);
      if (*slots[k] < 0) throw std::runtime_error("library uses an unknown modification: " + f[k + 1]);
    }
    map[code & 0xFF] = residue_code(r);
    any = any || map[code & 0xFF] != static_cast<char>(code);
  }
  if (!any) return;
  for (auto& s : seqs)
    for (char& c : s) c = map[static_cast<unsigned char>(c)];
}

std::vector<float> mod_element_counts(int mod, const std::vector<std::string>& elements) {
  std::vector<float> v(elements.size(), 0.f);
  const std::string& comp = mod_table()[mod].composition;
  for (size_t i = 0; i < comp.size();) {
    const size_t open = comp.find('(', i);
    if (open == std::string::npos) break;
    const size_t close = comp.find(')', open);
    const std::string el = comp.substr(i, open - i);
    const float n = std::stof(comp.substr(open + 1, close - open - 1));
    const auto it = std::find(elements.begin(), elements.end(), el);
    if (it != elements.end()) v[it - elements.begin()] += n;
    else if (!v.empty()) v.back() += n;
    i = close + 1;
  }
  return v;
}

}  // namespace fastdia
