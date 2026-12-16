// Step 8: candidate scoring (HOTSPOT 2), plus the per-fragment areas used by step 10.
// Written for fastdia. Sources of the feature ideas (none of the code is copied):
//  - DIA-NN paper (Demichev et al. 2020): co-elution with a best-fragment elution profile, library
//    agreement, mass accuracy, MS1 scores.
//  - DIA-NN 1.7.12 src/diann.cpp (CC BY 4.0, vdemichev/DiaNN cff04086), function score(): per-fragment
//    correlations with the smoothed best-fragment profile, correlation of XICs re-extracted at a
//    tighter mass tolerance, the M-1 "shadow" of each fragment, MS1 isotope agreement.
//  - AlphaDIA (Apache-2.0): fragment correlation statistics vs a reference profile, apex coincidence
//    (how often a fragment shows signal by chance, from flank cycles), fragment M+1 isotope.
// docs/peak-matching-comparison.md explains the choices; docs/scores.md lists every feature.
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
  kMassErrSigned,    // intensity-weighted mean ppm (raw, for calibration; not a classifier input)
  kRtErr,            // |apex - expected| in cycles
  kMatched,          // fragments with any signal at the apex +- 1
  kFracLibMatched,   // library intensity fraction of matched fragments
  kApexRatio,        // log(apex / mean edge) of the summed profile
  kHyperscore,       // log(n_matched!) + log1p(apex intensity)
  // --- reference elution profile (smoothed best fragment) ---
  kRefCorrMean,      // mean r of the top-6 fragments (reference excluded) vs the profile
  kRefCorr1,         // the 6 best per-fragment r vs the profile, sorted (all fragments but the reference)
  kRefCorr2,
  kRefCorr3,
  kRefCorr4,
  kRefCorr5,
  kRefCorr6,
  kRefCorrMin3,      // mean r of the top-6 fragments on min-of-3-cycles traces (spike-robust)
  kRefCorrRest,      // mean r of fragments 7..12 vs the profile
  kRefGood,          // fragments with r > 0.8 vs the profile
  kRefLibCos,        // cosine of library and observed intensities at the profile apex
  // --- interference ---
  kTightCorr,        // mean r of the top-6 fragments re-extracted at tight_factor x tolerance
  kTightRatio,       // log(tight area / full area), top-6 fragments
  kApexSurprise,     // sum over fragments at the apex of -log(chance of signal), from flank cycles
  // --- fragment isotopes ---
  kShadowRatio,      // mean log((M-1 area + 1) / (area + 1)), top-6 fragments; real fragments have no M-1
  kShadowCorr,       // mean r of the M-1 traces vs the profile
  kIso1Corr,         // mean r of the M+1 traces vs the profile
  // --- MS1 (all 0 when the run has no MS1 scans) ---
  kMs1LogInt,        // log1p(M0 intensity at the apex +- 1)
  kMs1PpmAbs,        // |ppm| of M0 at the apex (after offset correction; tolerance if absent)
  kMs1PpmSigned,     // raw ppm of M0 at the apex (for calibration; not a classifier input)
  kMs1IsoDev,        // |log(observed M1/M0 / expected)| at the apex (averagine-like expectation)
  kMs1Corr01,        // r of the M0 and M1 traces
  kMs1RefCorr,       // r of the M0 trace vs the fragment profile
  kMs1Shape,         // log(apex / mean edge) of M0
  kNumFeatures
};

const char* feature_name(int f);
// False for features that only carry calibration data (signed mass errors).
bool is_classifier_feature(int f);

struct ScoringParams {
  int top_f = 12;
  double ppm = 15.0;
  double ppm_offset = 0.0;
  double ms1_ppm = 10.0;
  double ms1_ppm_offset = 0.0;
  int half_width = 3;          // cycles each side of the apex
  int flank = 12;              // extra cycles each side, for the apex-coincidence background
  double tight_factor = 0.4;   // tolerance factor of the tight re-extraction
};

struct Scores {
  int64_t n = 0;
  std::vector<float> features;     // n x kNumFeatures, row-major
  std::vector<float> frag_area;    // n x top_f areas (0 for missing fragments), for step 10
  float at(int64_t i, int f) const { return features[i * kNumFeatures + f]; }
};

// ms1 may be null or empty (then the MS1 features are 0).
Scores score_candidates(const RunIndex& run, const RunIndex* ms1, const Queries& q, const Candidates& c,
                        const ScoringParams& p);

}  // namespace fastdia
