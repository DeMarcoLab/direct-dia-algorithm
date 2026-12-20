// Scout-then-expand search (docs/reports/proposal-protein-guided-search.md).
//   1. scout: search only the top-N "most likely detectable" peptides of every protein,
//      and calibrate on them;
//   2. expand: search every peptide of the proteins the scout found, reusing the scout's
//      calibration.
// The ranking is the hand-made heuristic from feasibility/scout_recall.py (no data needed).
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "fastdia/library.hpp"
#include "fastdia/pipeline.hpp"

namespace fastdia {

struct ScoutParams {
  int top_n = 3;             // peptides per protein in the scout (2, 3, 4, 5 or any n >= 1)
  double protein_q = 0.05;   // lenient gate: scout precursor q-value that marks a protein as seen
                             // (docs/goals.md R11; final q-values come from the expand search only)
};

// Heuristic detectability of an unmodified peptide, higher = more likely seen.
// Same rules and weights as heuristic_score in feasibility/scout_recall.py.
double detectability(const std::string& peptide);

std::string unmodified(const std::string& seq);  // 'm' -> 'M'

// Library rows (targets and their decoys) of the top-N proteotypic peptides of each protein,
// all charge states and modification forms included.
std::vector<int64_t> scout_rows(const Library& lib, int top_n);

// Symmetric gate (docs/goals.md R10): a protein is seen if any of its proteotypic scout
// precursors passes protein_q, target OR decoy. Decoy proteins thus pass the gate at the rate
// false target proteins do, and the expand search keeps both for every protein that passed.
// Marks seen[] (size = number of proteins); returns how many proteins were marked only by a decoy.
int64_t mark_seen(const Library& scout_lib, const RunResult& scout, double protein_q, std::vector<uint8_t>& seen);

// Rows (targets and decoys) that map to at least one seen protein.
std::vector<int64_t> expand_rows(const Library& lib, const std::vector<uint8_t>& protein_seen);

struct ScoutResult {
  Library scout_lib, expand_lib;
  RunResult scout, expand;    // expand is the final result, rows of expand_lib
  Calibration calibration;
  int64_t n_proteins = 0, n_seen = 0, n_seen_by_decoy = 0;
  double t_scout = 0, t_expand = 0;
};

// One run: scout, gate, expand. For several runs use scout_stage on each run, mark_seen
// into one shared seen[] (union across runs, R11), then search the expand library per run.
ScoutResult scout_search(const Library& lib, const DiaRun& run, const SearchParams& p, const ScoutParams& sp);

struct ScoutStage {
  Library scout_lib;
  RunResult result;
  Calibration calibration;
};
ScoutStage scout_stage(const Library& lib, const std::vector<int64_t>& scout_rows, const DiaRun& run, const SearchParams& p);

}  // namespace fastdia
