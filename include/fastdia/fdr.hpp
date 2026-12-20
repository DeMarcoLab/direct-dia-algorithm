// Step 9: target-decoy classification and q-values. Written fresh for fastdia.
// Two stages, both semi-supervised (in the spirit of Percolator and of DIA-NN, whose paper
// describes linear-classifier iterations followed by a neural-network ensemble):
//  1. iterative linear discriminant on the "linear" feature set (also used alone during
//     calibration, where few IDs are available);
//  2. a small multilayer perceptron on all classifier features, trained with 3-fold cross-
//     validation: each candidate is scored by the network that did not see its precursor (or that
//     precursor's target/decoy partner) during training. Written fresh; no library.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "fastdia/scoring.hpp"
#include "fastdia/selection.hpp"

namespace fastdia {

struct FdrParams {
  double train_q = 0.05;  // targets below this q-value are positives in the next round
  int iterations = 3;
  double ridge = 1e-3;
  // Stage 1 features; empty = linear_feature_default().
  std::vector<int> linear_features;
  // Stage 2 (MLP).
  bool nonlinear = true;
  int nn_rounds = 2;          // semi-supervised rounds
  int nn_ensemble = 2;        // networks per fold; their logits are averaged
  int nn_epochs = 12;
  int nn_hidden1 = 32, nn_hidden2 = 16;
  double nn_train_q = 0.05;   // positives for the network (0.05 also teaches it weak IDs with clean MS1: +4%, docs/reports/scores.md)
  double nn_lr = 3e-3;
  int nn_batch = 128;
  int64_t nn_neg_extra = 20000;  // negatives = 5 x positives + this (subsampled decoys)
  uint64_t seed = 7;
  // Feature names (prefixes) the network does not see. 2026-12-16 to 12-19 these were the absolute-
  // intensity scores (Alex: many weak fragments should beat 2 strong ones). Since 2026-12-20 the
  // intensity scores are back in and the matched-fragment counts and cross-candidate deltas are out:
  // with today's feature set that gave +2.5% at a real 1% FDR on runs 01-03 together with stage 2 on
  // the top-3 peaks (docs/reports/scores.md, Alex chose it as default).
  std::vector<std::string> nn_exclude = {"matched", "frac_lib", "x_"};
};

// The features of stage 1 (all classifier features: the MS2 and MS1 scores).
std::vector<int> linear_feature_default();

struct FdrResult {
  std::vector<float> cand_score;  // discriminant per candidate
  std::vector<int64_t> best;      // per query: best candidate index, -1 if none
  std::vector<float> qvalue;      // per query: q-value of its best candidate (1 if none)
  std::vector<float> weights;     // per feature, on standardised features
};

// q-values for scores where higher is better; FDR = decoys / targets above threshold.
std::vector<float> qvalues(const std::vector<float>& score, const std::vector<uint8_t>& is_decoy);

// pair (may be null): target/decoy partner of each query, -1 if none; partners share a CV fold.
FdrResult classify(const Scores& s, const Candidates& c, int64_t n_queries, const uint8_t* query_is_decoy,
                   const FdrParams& p, const int64_t* pair = nullptr);

}  // namespace fastdia
