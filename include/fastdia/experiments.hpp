// Opt-in experiments and developer dumps used by search() (FASTDIA_* environment variables, see
// docs/reports/scores.md). Kept out of the pipeline so the default search reads straight through. None of
// them runs unless its variable is set.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "fastdia/library.hpp"
#include "fastdia/queries.hpp"
#include "fastdia/run.hpp"
#include "fastdia/scoring.hpp"
#include "fastdia/selection.hpp"

namespace fastdia {

struct Calibration;
struct FdrResult;

// True if the variable is set to a non-zero number.
bool env_flag(const char* name);

// FASTDIA_SCORE_CACHE=<prefix>: candidates and scores saved per library size, so classifier
// experiments skip selection and scoring. Reused only if library size, feature count and top_f match.
bool load_score_cache(const std::string& path, int64_t lib_size, int top_f, Candidates& c, Scores& s);
void save_score_cache(const std::string& path, int64_t lib_size, int top_f, const Candidates& c, const Scores& s);

// FASTDIA_LADDER (Alex, 2026-12-19): b/y ladder continuity, fills kLadder*.
void ladder_features(const Library& lib, const Queries& q, const Candidates& c, int top_f, Scores& s);

// FASTDIA_PROT_EXPECT (Alex, 2026-12-18): expected protein evidence, fills kProtAbundDev, kProtGraded.
// target[i]: the target whose proteins row i uses (itself for a target), -1 if none.
void expected_protein_features(const Library& lib, const FdrResult& f, const std::vector<int64_t>& target,
                               const Candidates& c, Scores& s);

// FASTDIA_RATIO_DEV (Alex, 2026-12-19): MS2/MS1 ratio against the ratio expected for the peptide,
// fitted on the confident targets of the first classification. Fills kRatioDev, kRatioAbsDev; decoys
// use their own peptide terms.
void ratio_dev_features(const Library& lib, const Queries& q, const FdrResult& f, const Candidates& c, Scores& s);

// FASTDIA_WIDTH (Alex, 2026-12-19): kWidthDev, the elution width against the width expected for the
// peptide (charge, length, m/z, library RT), fitted on the confident targets of the first classification.
void width_dev_features(const Library& lib, const FdrResult& f, const Candidates& c, Scores& s);

// FASTDIA_DUMP_TRACE (2026-12-19): where IDs drop out between stage 1, competition and stage 2.
struct SearchTrace {
  std::vector<int64_t> best_pre;   // stage-1 winner before competition (after protein evidence)
  std::vector<float> q_pre, score_pre;
  std::vector<int64_t> best_post;  // after competition
  std::vector<float> q_post;
  std::vector<uint8_t> stage2;     // entered stage 2
};
void dump_trace(const std::string& path, const Library& lib, const DiaRun& run, const Candidates& c,
                const Scores& s, const SearchTrace& t, const FdrResult& f);

// FASTDIA_DUMP_FEATURES: every candidate with all features.
void dump_features(const std::string& path, const Library& lib, const DiaRun& run, const Calibration& cal,
                   const Candidates& c, const Scores& s, const FdrResult& f);

// FASTDIA_DUMP_EXT: best peaks (targets + 1/7 of decoys) with base and extended features.
void dump_ext(const std::string& path, const Library& lib, const DiaRun& run, const Queries& q,
              const Candidates& c, const Scores& s, const ScoringParams& sc, const FdrResult& f);

}  // namespace fastdia
