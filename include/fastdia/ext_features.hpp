// Extended per-peak features after DIA-NN 1.7.12's score set (see src/ext_features.cpp).
#pragma once
#include <string>
#include <vector>

#include "fastdia/queries.hpp"
#include "fastdia/run_index.hpp"
#include "fastdia/scoring.hpp"
#include "fastdia/selection.hpp"

namespace fastdia {

int ext_feature_count();

// Developer aid: raw 12 x 11 fragment XIC around the apex + 12 library intensities per candidate.
int raw_matrix_width();
void raw_matrix(const RunIndex& ms2, const Queries& q, const Candidates& c, const ScoringParams& p,
                const std::vector<int64_t>& cands, std::vector<float>& out);
std::string ext_feature_name(int f);
// Fills out (cands.size() x ext_feature_count(), row-major) for the candidates `cands`.
// `sequence` is the library's modified sequence per query row.
void ext_features(const RunIndex& ms2, const RunIndex* ms1, const Queries& q, const Candidates& c,
                  const ScoringParams& p, const std::vector<std::string>& sequence,
                  const std::vector<int64_t>& cands, std::vector<float>& out);

}  // namespace fastdia
