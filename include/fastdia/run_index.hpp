// fastdia: m/z-bucketed, cycle-sorted index of one DIA run.
//
// Design (written fresh for fastdia): for each isolation window, every centroided
// peak goes into a log-spaced m/z bucket (default 10 ppm wide). Inside a bucket the
// peaks are sorted by cycle. An XIC query for [mz_lo, mz_hi] x [c0, c1) touches only
// the 2-4 buckets that overlap the tolerance, binary-searches c0 in each, and walks
// forward, so its cost is the number of peaks actually returned, not the run size.
// (AlphaDIA's Rust backend uses a dense 1-ppm grid; this is a different layout.)
#pragma once
#include <cstdint>
#include <vector>

namespace fastdia {

struct RunIndex {
  int n_windows = 0;
  int n_cycles = 0;
  double bin_ppm = 10.0;
  double inv_log_step = 0.0;  // 1 / ln(1 + bin_ppm * 1e-6)
  int64_t min_bin = 0;
  int64_t n_bins = 0;

  // Per window: bucket_start has n_bins + 1 entries into mz / intensity / cycle.
  std::vector<std::vector<uint32_t>> bucket_start;
  std::vector<std::vector<float>> mz;
  std::vector<std::vector<float>> intensity;
  std::vector<std::vector<uint32_t>> cycle;

  // spec_window[s] in [0, n_windows) or < 0 to skip; spec_cycle[s] in [0, n_cycles).
  static RunIndex build(int n_windows, int n_cycles, int64_t n_spec, const int32_t* spec_window,
                        const int32_t* spec_cycle, const int64_t* peak_offsets,
                        const float* peak_mz, const float* peak_intensity, double bin_ppm,
                        double mz_min, double mz_max);

  int64_t bin_of(double mz_value) const;

  // Adds intensities of peaks with mz in [mz_lo, mz_hi] and cycle in [c0, c1) into
  // out[cycle - c0]. If mz_acc is not null, also adds intensity * (mz - mz_ref) / mz_ref * 1e6
  // into mz_acc[cycle - c0] (for an intensity-weighted ppm error).
  void xic(int window, double mz_lo, double mz_hi, int c0, int c1, float* out,
           float* mz_acc = nullptr, double mz_ref = 0.0) const;

  // Index (into this window's arrays) of the peak in [mz_lo, mz_hi] at `cyc` closest to mz_ref, or -1.
  int64_t closest_peak(int window, double mz_lo, double mz_hi, int cyc, double mz_ref) const;
  int64_t n_peaks() const;
};

}  // namespace fastdia
