// Step 7: candidate peak-group selection (HOTSPOT 1). Written fresh for fastdia.
#pragma once
#include <cstdint>
#include <vector>

#include "fastdia/queries.hpp"
#include "fastdia/run_index.hpp"

namespace fastdia {

struct SelectionParams {
  int top_f = 12;              // fragments per precursor
  double ppm = 15.0;           // MS2 tolerance (after mass calibration)
  double sigma_cycles = 1.5;   // Gaussian smoothing, in cycles
  int n_candidates = 3;        // peak groups kept per precursor
  int min_separation = 4;      // cycles between kept apexes
  double rt_prior_weight = 0.0;// score -= w * ((t - center) / half_window)^2
  double ppm_offset = 0.0;     // systematic MS2 error to correct (observed - theoretical)
};

struct Candidates {
  std::vector<int64_t> query;  // row in the Queries arrays
  std::vector<int32_t> apex;   // absolute cycle
  std::vector<float> score;
  std::vector<int8_t> rank;    // 0 = best for this query
};

Candidates select_candidates(const RunIndex& run, const Queries& q, const SelectionParams& p);

}  // namespace fastdia
