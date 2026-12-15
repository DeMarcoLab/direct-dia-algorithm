// Step 8: candidate scoring (HOTSPOT 2), plus the per-fragment areas used by step 10.
// Written fresh for fastdia; the feature ideas follow the published DIA-NN score groups
// (co-elution, library agreement, mass accuracy, RT, signal) and AlphaDIA's Core block.
#pragma once
#include <cstdint>
#include <vector>

#include "fastdia/queries.hpp"
#include "fastdia/run_index.hpp"
#include "fastdia/selection.hpp"

namespace fastdia {

enum Feature : int {
  kSelectionScore = 0,
  kCorrMean,         // mean Pearson r of the top-6 fragments vs the summed profile
  kCorrCount,        // fragments with r > 0.6
  kSpectralAngle,    // 1 - 2/pi * angle(library, observed areas), sqrt-transformed
  kLogArea,          // log1p(sum of fragment areas)
  kMassErrAbs,       // intensity-weighted mean |ppm| (after offset correction)
  kMassErrSigned,    // intensity-weighted mean ppm (raw, for calibration)
  kRtErr,            // |apex - expected| in cycles
  kMatched,          // fragments with any signal at the apex +- 1
  kFracLibMatched,   // library intensity fraction of matched fragments
  kApexRatio,        // log(apex / mean edge) of the summed profile
  kHyperscore,       // log(n_matched!) + log1p(apex intensity)
  kNumFeatures
};

const char* feature_name(int f);

struct ScoringParams {
  int top_f = 12;
  double ppm = 15.0;
  double ppm_offset = 0.0;
  int half_width = 3;   // cycles each side of the apex
};

struct Scores {
  int64_t n = 0;
  std::vector<float> features;     // n x kNumFeatures, row-major
  std::vector<float> frag_area;    // n x top_f areas (0 for missing fragments), for step 10
  float at(int64_t i, int f) const { return features[i * kNumFeatures + f]; }
};

Scores score_candidates(const RunIndex& run, const Queries& q, const Candidates& c,
                        const ScoringParams& p);

}  // namespace fastdia
