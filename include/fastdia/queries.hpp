// Precursor queries as flat arrays (structure of arrays), shared by all kernels.
#pragma once
#include <cstdint>

namespace fastdia {

struct Queries {
  int64_t n = 0;
  const int32_t* window = nullptr;     // isolation window of each precursor (< 0: skip)
  const int32_t* c0 = nullptr;         // first cycle of the RT search window (inclusive)
  const int32_t* c1 = nullptr;         // last cycle (exclusive)
  const float* rt_center = nullptr;    // expected apex, in (fractional) cycles
  const int64_t* frag_start = nullptr; // fragments of precursor i are [frag_start[i], frag_stop[i])
  const int64_t* frag_stop = nullptr;  //   sorted by library intensity, highest first
  const float* frag_mz = nullptr;
  const float* frag_int = nullptr;
  const uint8_t* frag_charge = nullptr; // may be null (then 1)
  const double* prec_mz = nullptr;      // may be null (then no MS1 features)
  const int8_t* charge = nullptr;
};

}  // namespace fastdia
