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

GroupFdr group_fdr(const Library& lib, const std::vector<float>& score, bool genes) {
  GroupFdr g;
  g.of_row.assign(lib.size(), -1);
  std::unordered_map<std::string, int32_t> index;
  const float ninf = -std::numeric_limits<float>::infinity();
  std::vector<float> best_t, best_d;
  std::set<std::string> parts;
  for (int64_t i = 0; i < lib.size(); ++i) {
    parts.clear();
    for (int64_t k = lib.prot_start[i]; k < lib.prot_stop[i]; ++k) {
      const uint32_t p = lib.prot_ids[k];
      const bool has_gene = genes && p < lib.gene_names.size() && !lib.gene_names[p].empty();
      parts.insert(has_gene ? lib.gene_names[p] : lib.protein_names[p]);
    }
    if (parts.empty()) continue;
    std::string key;
    for (const auto& s : parts) key += (key.empty() ? "" : ";") + s;
    auto it = index.emplace(key, static_cast<int32_t>(g.name.size()));
    if (it.second) { g.name.push_back(key); best_t.push_back(ninf); best_d.push_back(ninf); }
    const int32_t gi = it.first->second;
    g.of_row[i] = gi;
    const float s = i < static_cast<int64_t>(score.size()) ? score[i] : ninf;
    if (!std::isfinite(s)) continue;
    float& b = lib.decoy[i] ? best_d[gi] : best_t[gi];
    b = std::max(b, s);
  }
  // Picked: one entry per group, the better of its target and decoy (ties go to the decoy).
  std::vector<float> s;
  std::vector<uint8_t> d;
  std::vector<int32_t> who;
  for (size_t gi = 0; gi < g.name.size(); ++gi) {
    if (!std::isfinite(best_t[gi]) && !std::isfinite(best_d[gi])) continue;
    const bool decoy = best_d[gi] >= best_t[gi];
    s.push_back(decoy ? best_d[gi] : best_t[gi]);
    d.push_back(decoy ? 1 : 0);
    who.push_back(static_cast<int32_t>(gi));
  }
  const auto q = qvalues(s, d);
  g.qvalue.assign(g.name.size(), 1.f);
  for (size_t k = 0; k < who.size(); ++k)
    if (!d[k]) g.qvalue[who[k]] = q[k];
  return g;
}

}  // namespace fastdia
