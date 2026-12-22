// Steps 6-10 for one run, and the glue that turns a Library + DiaRun into Queries.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "fastdia/fdr.hpp"
#include "fastdia/library.hpp"
#include "fastdia/run.hpp"
#include "fastdia/scoring.hpp"
#include "fastdia/selection.hpp"

namespace fastdia {

// ---- Step 6: calibration ---------------------------------------------------------
// Piecewise-linear map from library RT (0..1) to observed RT (minutes).
struct RtModel {
  std::vector<double> x, y;  // knots, x strictly increasing
  double predict(double lib_rt) const;
};

// Per-run RT correction from sequence composition (20 residue counts, length, Met-ox, D/E/K/R/H/P
// near each terminus): a ridge fit of the residuals of the RT curve on the run's IDs. DIA-NN also
// refines library RTs on each run (its report's Predicted.iRT differs from the library iRT).
constexpr int kRtCorrFeatures = 35;
void rt_corr_features(const std::string& seq, double* out);  // kRtCorrFeatures values, last = 1

struct Calibration {
  RtModel rt;
  std::vector<double> rt_corr;  // kRtCorrFeatures ridge weights; empty = no correction
  double predict_rt(double lib_rt, const std::string& seq) const;
  double rt_tol = 1e9;      // minutes; huge = search the whole gradient
  double ppm_offset = 0.0;  // observed - theoretical, MS2
  double ppm_tol = 20.0;
  double ms1_ppm_offset = 0.0;  // observed - theoretical, MS1
  double ms1_ppm_tol = 20.0;
  int64_t n_ids = 0;        // IDs the last fit used
  int rounds = 0;
  static Calibration initial(const DiaRun& run, double ppm);
};

struct CalibrationParams {
  int64_t start_size = 2000;   // targets in the first subset (decoys added)
  int64_t max_size = 64000;
  int64_t min_ids = 200;       // IDs at 1 % FDR needed to fit
  double initial_ppm = 20.0;
  double fdr = 0.01;
  int max_rounds = 6;
  double tol_quantile = 0.95;
  double tol_factor = 1.5;
  double min_rt_tol = 0.2;     // minutes
  double min_ppm_tol = 4.0;
  int max_knots = 20;          // RT model knots
  double final_fraction = 0.1; // > 0: final fit on this random fraction of the library, scored like the main search
  int final_knots = 50;
  bool rt_correction = false;  // per-run composition correction of library RTs (RT error 0.28 -> 0.22 min, no ID gain; docs/reports/scores.md)
  int64_t rt_corr_min_ids = 300;
  uint64_t seed = 1;
};

// Step 9b: shared-signal competition. When two precursors in the same isolation window
// claim peak groups within max_apex_dist cycles that share >= min_shared fragment m/z,
// only the higher-scoring one keeps its peak group (DIA-NN reports only the best
// precursor for shared signal; AlphaDIA calls this fragment competition).
struct CompetitionParams {
  bool enabled = true;
  int max_apex_dist = 6;  // TODO: express in units of the calibrated peak width
  int min_shared = 3;
  double ppm = 10.0;
  double max_q = 0.5;  // only candidates below this q-value take part
};

struct QcModel;

struct SearchParams {
  SelectionParams selection;
  ScoringParams scoring;
  FdrParams fdr;
  CompetitionParams competition;
  CalibrationParams calibration;
  double report_fdr = 0.01;
  int stage2_top = 3;            // stage 2 scores each precursor's top-N stage-1 peaks and picks one
                                 // (since 2026-12-20; 1 = only the stage-1 winner)
  double stage2_q = 0.8;         // boosted-tree rescoring of best peaks to this q (0 = off); 0.8 since
                                 // 2026-12-20 with stage2_top 3;
                                 // 0.3 until 2026-12-19, 0.5 is part of the joint +11% (docs/reports/scores.md)
  FeatureSwitches features;      // optional score groups (--no-protein-expectation, --no-matched-filter,
                                 // --no-ladder, --no-ratio-dev); FASTDIA_* env vars override
  bool ext_features = true;      // DIA-NN 1.7.12-style extended scalar features in stage 2 (--no-ext-features)
  bool protein_evidence = true;   // second classification with kProtEvidence (--no-protein-evidence);
                                 // +6% at a real 1% FDR on in-protein entrapment (docs/reports/scores.md)
  bool second_pass = false;     // refit RT/mass on all first-pass IDs and search again (--second-pass)
  int second_pass_knots = 50;
  // HeLa QC mode: a frozen network scores the candidates; the per-run classifiers,
  // protein evidence and stage 2 are skipped. Calibration still uses the linear discriminant.
  const QcModel* qc_model = nullptr;
  std::string dump_features;  // non-empty: write every candidate's features here (training data for tools/qc/)
};

// ---- Queries for a library on a run, given a calibration ------------------------
struct QueryArrays {
  std::vector<int32_t> window, c0, c1;
  std::vector<float> center;
  Queries view(const Library& lib) const;
};
QueryArrays make_queries(const Library& lib, const DiaRun& run, const Calibration& cal);

// ---- Steps 7-10 -------------------------------------------------------------------
struct StepTimes {
  double calibration = 0, selection = 0, scoring = 0, fdr = 0, total = 0;
};

struct RunResult {
  // per library row
  std::vector<int64_t> best;      // candidate index, -1 if none
  std::vector<float> qvalue;
  std::vector<float> score;
  std::vector<double> rt_obs;     // minutes, NaN if no candidate
  std::vector<float> quantity;    // step 10: sum of the 3 largest fragment areas
  Candidates candidates;
  Scores scores;
  int64_t n_competed = 0;         // precursors that lost their peak group in step 9b
  int64_t n_ids(double fdr, const Library& lib) const;
};

// Steps 9-9b for scores made outside fastdia (tools/match/): each precursor's best candidate, target-decoy q-values,
// shared-signal competition, and q-values again. window[i] = isolation window of library row i.
FdrResult rank_scored_candidates(const Library& lib, const std::vector<int32_t>& window, const Candidates& c,
                                 const std::vector<float>& cand_score, const CompetitionParams& comp, int top_f,
                                 int64_t* n_competed = nullptr);

RunResult search(const Library& lib, const DiaRun& run, const Calibration& cal, const SearchParams& p,
                 StepTimes* times = nullptr);

Calibration calibrate(const Library& lib, const DiaRun& run, const SearchParams& p,
                      StepTimes* times = nullptr);

// Calibrate, then search the whole library.
RunResult search_run(const Library& lib, const DiaRun& run, const SearchParams& p, Calibration* cal_out = nullptr,
                     StepTimes* times = nullptr);

// DIA-NN-style modified sequence: oxidised M -> M(UniMod:35), C -> C(UniMod:4).
std::string diann_style(const std::string& seq);

// Precursor report (TSV) of targets and decoys passing report_fdr. precursor_id is
// modified_sequence + charge, the same convention as DIA-NN's Precursor.Id.
void write_report(const std::string& path, const Library& lib, const DiaRun& run, const RunResult& r,
                  double fdr);

// ---- Steps 11-13 (planned, see docs/architecture.md) ----------------------------
// 11 MBR: build an empirical Library from RunResults of all runs and search again.
// 12 Protein inference: parsimony over prot_ids of identified precursors + protein FDR.
// 13 Cross-run normalisation and LFQ.

}  // namespace fastdia
