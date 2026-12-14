// Step 9: target-decoy classification and q-values. Written fresh for fastdia.
// First version: iterative linear discriminant (semi-supervised, in the spirit of
// Percolator and of DIA-NN's linear-classifier iterations). An MLP ensemble as in the
// DIA-NN paper is the planned second classifier (docs/architecture.md).
#pragma once
#include <cstdint>
#include <vector>

#include "fastdia/scoring.hpp"
#include "fastdia/selection.hpp"

namespace fastdia {

struct FdrParams {
  double train_q = 0.05;  // targets below this q-value are positives in the next round
  int iterations = 3;
  double ridge = 1e-3;
};

struct FdrResult {
  std::vector<float> cand_score;  // discriminant per candidate
  std::vector<int64_t> best;      // per query: best candidate index, -1 if none
  std::vector<float> qvalue;      // per query: q-value of its best candidate (1 if none)
  std::vector<float> weights;     // per feature, on standardised features
};

// q-values for scores where higher is better; FDR = decoys / targets above threshold.
std::vector<float> qvalues(const std::vector<float>& score, const std::vector<uint8_t>& is_decoy);

FdrResult classify(const Scores& s, const Candidates& c, int64_t n_queries, const uint8_t* query_is_decoy,
                   const FdrParams& p);

}  // namespace fastdia
