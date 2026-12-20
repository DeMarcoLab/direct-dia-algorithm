// Protein-group and gene-level FDR, see include/fastdia/protein_fdr.hpp.
#include "fastdia/protein_fdr.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <unordered_map>

#include "fastdia/fdr.hpp"

namespace fastdia {

int64_t GroupFdr::n_at(double fdr) const {
  return std::count_if(qvalue.begin(), qvalue.end(), [&](float q) { return q <= fdr; });
}

int64_t n_reported(const GroupFdr& g, const Library& lib, const std::vector<float>& precursor_q, double fdr) {
  std::vector<uint8_t> ok(g.name.size(), 0);
  for (int64_t i = 0; i < lib.size(); ++i) {
    const int32_t gi = g.of_row[i];
    if (gi >= 0 && !lib.decoy[i] && i < static_cast<int64_t>(precursor_q.size()) && precursor_q[i] <= fdr &&
        g.qvalue[gi] <= fdr)
      ok[gi] = 1;
  }
  return std::count(ok.begin(), ok.end(), uint8_t{1});
}

GroupFdr group_fdr(const Library& lib, const std::vector<float>& score, bool genes,
                   const std::vector<float>* precursor_q, double strat_q) {
  GroupFdr g;
  g.of_row.assign(lib.size(), -1);
  std::unordered_map<std::string, int32_t> index;
  const float ninf = -std::numeric_limits<float>::infinity();
  std::vector<float> best_t, best_d;
  std::vector<int32_t> n_t, n_d;  // precursors at q <= strat_q per side
  std::set<std::string> parts;
  // A decoy takes its target's proteins: predicted decoys of a shuffled FASTA can carry no protein of
  // their own (11% of them on the HeLa library), and those used to drop out of the group FDR, which then
  // counted too few decoy groups (real protein FDR 1.0-1.7% at nominal 1%, 2026-12-20). Unpaired decoys
  // borrow a target chosen by a hash of their row, as for the protein-evidence score.
  std::vector<int64_t> trows;
  for (int64_t i = 0; i < lib.size(); ++i) if (!lib.decoy[i]) trows.push_back(i);
  auto source = [&](int64_t i) -> int64_t {
    if (!lib.decoy[i]) return i;
    if (lib.pair[i] >= 0) return lib.pair[i];
    if (trows.empty()) return i;
    return trows[((static_cast<uint64_t>(i) * 0x9E3779B97F4A7C15ull) >> 17) % trows.size()];
  };
  for (int64_t i = 0; i < lib.size(); ++i) {
    parts.clear();
    const int64_t src = source(i);
    for (int64_t k = lib.prot_start[src]; k < lib.prot_stop[src]; ++k) {
      const uint32_t p = lib.prot_ids[k];
      const bool has_gene = genes && p < lib.gene_names.size() && !lib.gene_names[p].empty();
      parts.insert(has_gene ? lib.gene_names[p] : lib.protein_names[p]);
    }
    if (parts.empty()) continue;
    std::string key;
    for (const auto& s : parts) key += (key.empty() ? "" : ";") + s;
    auto it = index.emplace(key, static_cast<int32_t>(g.name.size()));
    if (it.second) { g.name.push_back(key); best_t.push_back(ninf); best_d.push_back(ninf); n_t.push_back(0); n_d.push_back(0); }
    const int32_t gi = it.first->second;
    g.of_row[i] = gi;
    const float s = i < static_cast<int64_t>(score.size()) ? score[i] : ninf;
    if (!std::isfinite(s)) continue;
    float& b = lib.decoy[i] ? best_d[gi] : best_t[gi];
    b = std::max(b, s);
    if (precursor_q && i < static_cast<int64_t>(precursor_q->size()) && (*precursor_q)[i] <= strat_q)
      ++(lib.decoy[i] ? n_d[gi] : n_t[gi]);
  }
  // Picked: one entry per group, the better of its target and decoy (ties go to the decoy), in one
  // stratum (no precursor_q) or two (one vs several precursors at q <= strat_q on the winning side).
  g.qvalue.assign(g.name.size(), 1.f);
  for (int stratum = 0; stratum < (precursor_q ? 2 : 1); ++stratum) {
    std::vector<float> s;
    std::vector<uint8_t> d;
    std::vector<int32_t> who;
    for (size_t gi = 0; gi < g.name.size(); ++gi) {
      if (!std::isfinite(best_t[gi]) && !std::isfinite(best_d[gi])) continue;
      const bool decoy = best_d[gi] >= best_t[gi];
      if (precursor_q && ((decoy ? n_d[gi] : n_t[gi]) >= 2) != (stratum == 1)) continue;
      s.push_back(decoy ? best_d[gi] : best_t[gi]);
      d.push_back(decoy ? 1 : 0);
      who.push_back(static_cast<int32_t>(gi));
    }
    const auto q = qvalues(s, d);
    for (size_t k = 0; k < who.size(); ++k)
      if (!d[k]) g.qvalue[who[k]] = q[k];
  }
  return g;
}

}  // namespace fastdia
