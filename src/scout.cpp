#include "fastdia/scout.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <unordered_map>

namespace fastdia {

std::string unmodified(const std::string& seq) {
  std::string s = seq;
  for (char& c : s)
    if (c == 'm') c = 'M';
  return s;
}

namespace {

double kyte_doolittle(char aa) {
  switch (aa) {
    case 'A': return 1.8; case 'R': return -4.5; case 'N': return -3.5; case 'D': return -3.5;
    case 'C': return 2.5; case 'Q': return -3.5; case 'E': return -3.5; case 'G': return -0.4;
    case 'H': return -3.2; case 'I': return 4.5; case 'L': return 3.8; case 'K': return -3.9;
    case 'M': return 1.9; case 'F': return 2.8; case 'P': return -1.6; case 'S': return -0.8;
    case 'T': return -0.7; case 'W': return -0.9; case 'Y': return -1.3; case 'V': return 4.2;
    default: return 0.0;
  }
}

}  // namespace

double detectability(const std::string& pep) {
  const size_t n = pep.size();
  int mc = 0;
  for (size_t i = 0; i + 1 < n; ++i)
    if ((pep[i] == 'K' || pep[i] == 'R') && pep[i + 1] != 'P') ++mc;
  const bool has_m = pep.find('M') != std::string::npos;
  const bool n_q = n > 0 && pep[0] == 'Q';
  const bool dp = pep.find("DP") != std::string::npos, ng = pep.find("NG") != std::string::npos;
  double kd = 0;
  for (char c : pep) kd += kyte_doolittle(c);
  kd = n ? kd / n : 0;
  const double mz2 = precursor_mz(pep, 2);
  double s = 0;
  s -= 2.0 * mc;
  s -= 1.5 * has_m;
  s -= 1.0 * n_q;
  s -= 0.5 * (dp + ng);
  s -= 0.15 * std::abs(static_cast<double>(n) - 13.0);
  s -= 1.0 * (mz2 < 400 || mz2 > 1000);
  s += 0.5 * std::clamp(kd, -2.0, 1.0);
  // Rounded so that ties do not depend on the compiler (FMA contraction changes the last bits)
  // and tools/diann_scout.py, which ports this function, picks the same peptides.
  return std::round(s * 1e9) / 1e9;
}

std::vector<int64_t> scout_rows(const Library& lib, int top_n) {
  const int64_t n = lib.size();
  // unmodified target peptide -> score; protein -> its proteotypic peptides
  std::unordered_map<std::string, double> score;
  std::vector<std::vector<std::string>> peps(lib.protein_names.size());
  for (int64_t i = 0; i < n; ++i) {
    if (lib.decoy[i]) continue;
    const std::string u = unmodified(lib.sequence[i]);
    if (score.count(u)) continue;
    score[u] = detectability(u);
    if (lib.prot_stop[i] - lib.prot_start[i] == 1) peps[lib.prot_ids[lib.prot_start[i]]].push_back(u);
  }
  std::unordered_map<std::string, uint8_t> chosen;
  for (auto& v : peps) {
    std::stable_sort(v.begin(), v.end(), [&](const std::string& a, const std::string& b) { return score[a] > score[b]; });
    for (size_t k = 0; k < v.size() && static_cast<int>(k) < top_n; ++k) chosen[v[k]] = 1;
  }
  std::vector<int64_t> rows;
  for (int64_t i = 0; i < n; ++i) {
    const int64_t t = lib.decoy[i] ? lib.pair[i] : i;
    if (t >= 0 && chosen.count(unmodified(lib.sequence[t]))) rows.push_back(i);
  }
  return rows;
}

std::vector<int64_t> expand_rows(const Library& lib, const std::vector<uint8_t>& seen) {
  std::vector<int64_t> rows;
  for (int64_t i = 0; i < lib.size(); ++i)
    for (int64_t k = lib.prot_start[i]; k < lib.prot_stop[i]; ++k)
      if (seen[lib.prot_ids[k]]) { rows.push_back(i); break; }
  return rows;
}

int64_t mark_seen(const Library& sl, const RunResult& r, double protein_q, std::vector<uint8_t>& seen) {
  std::vector<uint8_t> by_target(seen.size(), 0), by_decoy(seen.size(), 0);
  for (int64_t i = 0; i < sl.size(); ++i) {
    if (r.qvalue[i] > protein_q || sl.prot_stop[i] - sl.prot_start[i] != 1) continue;  // proteotypic only
    (sl.decoy[i] ? by_decoy : by_target)[sl.prot_ids[sl.prot_start[i]]] = 1;
  }
  int64_t decoy_only = 0;
  for (size_t k = 0; k < seen.size(); ++k) {
    if (by_decoy[k] && !by_target[k] && !seen[k]) ++decoy_only;
    seen[k] |= by_target[k] | by_decoy[k];
  }
  return decoy_only;
}

ScoutStage scout_stage(const Library& lib, const std::vector<int64_t>& rows, const DiaRun& run, const SearchParams& p) {
  ScoutStage s;
  s.scout_lib = subset(lib, rows);
  s.result = search_run(s.scout_lib, run, p, &s.calibration);
  return s;
}

ScoutResult scout_search(const Library& lib, const DiaRun& run, const SearchParams& p, const ScoutParams& sp) {
  using Clock = std::chrono::steady_clock;
  ScoutResult r;
  auto t0 = Clock::now();
  ScoutStage st = scout_stage(lib, scout_rows(lib, std::max(1, sp.top_n)), run, p);
  r.scout_lib = std::move(st.scout_lib);
  r.scout = std::move(st.result);
  r.calibration = st.calibration;
  r.t_scout = std::chrono::duration<double>(Clock::now() - t0).count();

  std::vector<uint8_t> seen(lib.protein_names.size(), 0);
  r.n_seen_by_decoy = mark_seen(r.scout_lib, r.scout, sp.protein_q, seen);
  std::vector<uint8_t> has_peptide(lib.protein_names.size(), 0);
  for (uint32_t id : lib.prot_ids) has_peptide[id] = 1;
  for (size_t k = 0; k < seen.size(); ++k) { r.n_seen += seen[k]; r.n_proteins += has_peptide[k]; }

  t0 = Clock::now();
  r.expand_lib = subset(lib, expand_rows(lib, seen));
  r.expand = search(r.expand_lib, run, r.calibration, p);
  r.t_expand = std::chrono::duration<double>(Clock::now() - t0).count();
  return r;
}

}  // namespace fastdia
