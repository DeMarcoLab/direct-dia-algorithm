// Step 8: candidate scoring (HOTSPOT 2), plus the per-fragment areas used by step 10.
// Written for fastdia (no code copied). MS2 scores follow the published DIA-NN score groups
// (co-elution, library agreement, mass accuracy, RT, signal) and AlphaDIA's Core block; MS1 scores
// (precursor intensity, mass error, isotope agreement, co-elution with the fragments) follow the
// DIA-NN paper, Spectronaut's documentation and AlphaDIA's MS1 block.
// Tried and dropped on 2026-12-16 (no gain on HeLa entrapment, see docs/scores.md): per-fragment
// correlations vs a best-fragment profile, tight-tolerance re-extraction, apex coincidence,
// fragment M-1/M+1. They are in git history (commit f4faf94).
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
  // --- MS1 (all 0 when the run has no MS1 scans) ---
  kMs1LogInt,        // log1p(M0 intensity at the apex +- 1)
  kMs1PpmAbs,        // |ppm| of M0 at the apex (after offset correction; tolerance if absent)
  kMs1PpmSigned,     // raw ppm of M0 at the apex (for calibration; not a classifier input)
  kMs1IsoDev,        // |log(observed M1/M0 / expected)| at the apex (averagine-like expectation)
  kMs1Corr01,        // r of the M0 and M1 traces
  kMs1RefCorr,       // r of the M0 trace vs the summed fragment profile
  kMs1Shape,         // log(apex / mean edge) of M0
  // --- peak shape and apex alignment (Alex's list, 2026-12-16) ---
  kMs1Corr02,        // r of the M0 and M2 traces
  kMs1ApexLag,       // |apex of M0 - apex of the summed fragment profile|, cycles
  kFragApexLag,      // mean |apex of fragment - candidate apex| over the top-3 fragments, cycles
  kSharpness,        // -(second difference at the apex) / (2 x the largest of the 3 points), in [-1, 1]
  kFwhm,             // cycles above half the apex height, contiguous around the apex
  kApexSurprise,     // sum over fragments with signal at the apex +- 1 of -log(chance of signal there), the chance
                     // estimated from flank cycles (AlphaDIA's apex-coincidence idea); suits sparse, narrow peaks
  kApexSurpriseW,    // same, weighted by library intensity
  // --- cross-candidate (DIA-NN paper / 1.7.12 pBestCorrDelta; AlphaDIA cross-candidate block): this
  // peak minus the best of the precursor's other candidate peaks (0 if it has none)
  kXCorrDelta,       // corr_mean
  kXMatchedDelta,    // matched
  kXAngleDelta,      // spectral_angle
  kXSurpriseDelta,   // apex_surprise
  kXRank,            // rank by selection score among the precursor's candidates (0 = best)
  // --- local deconvolution (2026-12-16; idea from CHIMERYS, Frejno et al. 2025, done only where
  // candidates overlap): the candidate and up to 4 neighbouring best candidates of other precursors in
  // the same window (apex within 2 cycles, >= 2 shared fragment m/z) are fitted together to the summed
  // signal of the apex +- 1 cycles with non-negative least squares on their library spectra.
  kDecNeigh,         // number of neighbours in the fit
  kDecShare,         // fitted contribution of this candidate / observed signal in its own fragment channels
  kDecCos,           // cosine of library vs this candidate's channels after subtracting the neighbours' fit
  kDecResid,         // |residual| / |observed| over all channels of the fit
  kProtEvidence,     // log(1 + other confident target precursors of the same protein); set by search(), see docs/scores.md
  kDcCorr,           // after per-scan deconvolution (stage-2 peaks only, else = raw): mean top-6 fragment correlation
  kDcCount,          //   fragments correlating > 0.6 with the cleaned profile
  kDcMatched,        //   fragments with signal left near the apex
  kDcAngle,          //   spectral angle of the cleaned fragment areas
  // --- evidence for one-scan peaks (2026-12-17; ideas from alphadia-search-rs 51627d7, Apache-2.0:
  // detection/faint.rs, scan_context, window_share; reimplemented, see src/detection.cpp) ---
  kDetFaintHits,     // hit terms of the seen/missed fragment likelihood ratio at the apex scan, best abundance
  kDetFaintMiss,     // miss terms of the same (<= 0): strong predicted fragments that are absent cost
  kClaimRarity,      // sum over the apex peaks the fragments match of 1 / candidates matching that peak
  kScanLogCands,     // log10 of candidates with the same window and apex cycle
  kWinShare,         // share of the window's MS2 signal at the apex carried by the fragments
  kWinShareRank,     // rank of that share among candidates of the window within 2 apex cycles (0.5 if alone)
  kWinShareZ,        // leave-one-out z-score of that share among the same candidates
  // --- expected protein evidence (Alex, 2026-12-18; experiment, FASTDIA_PROT_EXPECT=1): set by search() ---
  kProtAbundDev,     // log_area minus the area expected from the protein's confident precursors (+ peptide terms)
  kProtGraded,       // log(1 + other target precursors of the protein at q <= 5%, weighted 1 - q/0.05)
  // --- claimed signal (Alex, 2026-12-18; experiment, FASTDIA_CLAIMED=1): set by search() ---
  kClaimedSig,       // share (library-weighted) of the fragments with signal that are top fragments of a confident
                     // target of another precursor pair in the same window, apex within 2 cycles
  // --- MS1 + MS2 matched filter (Alex, 2026-12-18; experiment, FASTDIA_MATCHED=1): matched_filter_features() ---
  kMfMs2,            // signed sqrt of the matched-filter statistic of the fragment channels (one Gaussian profile)
  kMfMs1,            // same for the three MS1 isotope channels (averagine ratios)
  kMfTotal,          // sqrt of both together (each group has its own amplitude)
  kMfCoherence,      // share of the fragment channels' weighted energy the profile explains
  kMfRatio,          // log of fitted MS1 amplitude / fitted MS2 amplitude
  // --- b/y ladder continuity (Alex, 2026-12-19; experiment, FASTDIA_LADDER=1): set by search() ---
  kLadderPairs,      // fragments with signal whose next ion of the same series and charge also has signal
  kLadderFrac,       // the same / the number of such adjacent pairs among the library fragments scored
  kLadderRun,        // longest run of consecutive ions with signal in one series
  // --- core window and robust mass (Alex, 2026-12-19; experiment, FASTDIA_CORE=1): core_features() ---
  kCoreCorrMean,     // mean r of the top-6 fragments vs the best fragment's trace over apex +-2 cycles
  kCoreCorrCount,    // fragments with r > 0.6 vs that reference trace (apex +-2)
  kMassErrMed,       // median |ppm| over fragments with signal at apex +-1
  kMassErrLib,       // library-intensity-weighted mean |ppm| over the same fragments
  kJointCount,       // fragments with r > 0.6 vs the reference AND |ppm| <= tolerance / 3
  kNumFeatures
};

const char* feature_name(int f);
// False for features that only carry calibration data (signed mass errors).
bool is_classifier_feature(int f);

struct Scores;
// Fills kDetFaint*, kClaimRarity, kScanLogCands, kWinShare* for every candidate (needs all candidates).
void detection_features(const RunIndex& run, const Queries& q, const Candidates& c, const struct ScoringParams& p,
                        struct Scores& out);

struct ScoringParams {
  int top_f = 12;
  double ppm = 15.0;
  double ppm_offset = 0.0;
  double ms1_ppm = 10.0;
  double ms1_ppm_offset = 0.0;
  int half_width = 3;          // cycles each side of the apex
  int flank = 15;              // cycles each side beyond the window, for the background rate
  bool deconvolve = true;      // local deconvolution scores (kDec*)
  bool detection = true;       // kDetFaint*, kClaimRarity, kScanLogCands, kWinShare* (--no-detection-features)
};

struct Scores {
  int64_t n = 0;
  std::vector<float> features;     // n x kNumFeatures, row-major
  std::vector<float> frag_area;    // n x top_f areas (0 for missing fragments), for step 10
  std::vector<float> apex3;        // n x top_f signal at the apex +- 1 (scratch for the deconvolution)
  int64_t n_deconvolved = 0;       // peaks deconvolve_profiles fitted (had neighbours)
  float at(int64_t i, int f) const { return features[i * kNumFeatures + f]; }
};

// ms1 may be null or empty (then the MS1 features are 0).
// FASTDIA_MATCHED experiment: fills kMf* (needs the candidates; ms1 may be null).
void matched_filter_features(const RunIndex& run, const RunIndex* ms1, const Queries& q, const Candidates& c,
                             const ScoringParams& p, Scores& out);

Scores score_candidates(const RunIndex& run, const RunIndex* ms1, const Queries& q, const Candidates& c,
                        const ScoringParams& p);
// FASTDIA_CORE experiment: fills kCoreCorrMean..kJointCount.
void core_features(const RunIndex& run, const Queries& q, const Candidates& c, const ScoringParams& p, Scores& out);

// Per-scan local deconvolution of the given candidates (stage-2 peaks): each scan of the scoring window
// is fitted as a non-negative mix of the candidate's and its neighbours' library spectra, the neighbours'
// share is subtracted from the candidate's fragment traces, and kDc* are computed on what is left.
void deconvolve_profiles(const RunIndex& run, const Queries& q, const Candidates& c, const ScoringParams& p,
                         const std::vector<int64_t>& cands, Scores& out);

// Fills the kDec* features of `out` (called by score_candidates when p.deconvolve).
void deconvolve_candidates(const RunIndex& run, const Queries& q, const Candidates& c, const ScoringParams& p,
                           Scores& out);

}  // namespace fastdia
