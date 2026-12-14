// Scout-then-expand search (docs/proposal-protein-guided-search.md).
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
  double protein_q = 0.01;   // precursor q-value that marks a protein as seen
};

// Heuristic detectability of an unmodified peptide, higher = more likely seen.
// Same rules and weights as heuristic_score in feasibility/scout_recall.py.
double detectability(const std::string& peptide);

std::string unmodified(const std::string& seq);  // 'm' -> 'M'

// Library rows (targets and their decoys) of the top-N proteotypic peptides of each protein,
// all charge states and modification forms included.
std::vector<int64_t> scout_rows(const Library& lib, int top_n);

// Rows (targets and decoys) that map to at least one seen protein.
std::vector<int64_t> expand_rows(const Library& lib, const std::vector<uint8_t>& protein_seen);

struct ScoutResult {
  Library scout_lib, expand_lib;
  RunResult scout, expand;    // expand is the final result, rows of expand_lib
  Calibration calibration;
  int64_t n_proteins = 0, n_seen = 0;
  double t_scout = 0, t_expand = 0;
};

ScoutResult scout_search(const Library& lib, const DiaRun& run, const SearchParams& p, const ScoutParams& sp);

}  // namespace fastdia
