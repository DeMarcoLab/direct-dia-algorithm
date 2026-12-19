// Step 5: raw data. A RawRun is what a file reader produces (centroided spectra);
// a DiaRun is the same run reorganised for fast XIC queries.
#pragma once
#include <cstdlib>
#include <cstdint>
#include <string>
#include <vector>

#include "fastdia/run_index.hpp"

namespace fastdia {

struct RawRun {
  std::string name;
  // one entry per spectrum
  std::vector<int8_t> ms_level;
  std::vector<double> rt;          // minutes
  std::vector<double> iso_lo;      // isolation window (MS2), 0 for MS1
  std::vector<double> iso_hi;
  std::vector<int64_t> peak_offsets{0};  // spectrum s: peaks [peak_offsets[s], peak_offsets[s+1])
  // peaks
  std::vector<float> mz;
  std::vector<float> intensity;

  int64_t n_spectra() const { return static_cast<int64_t>(rt.size()); }
  void add_spectrum(int level, double rt_min, double lo, double hi, const std::vector<float>& mzs,
                    const std::vector<float>& ints);
};

struct DiaRun {
  std::string name;
  std::vector<double> win_lo, win_hi;  // isolation windows, sorted by lower edge
  std::vector<double> cycle_rt;        // RT (minutes) of each cycle
  RunIndex ms2;                        // n_windows = number of isolation windows
  RunIndex ms1;                        // one window; MS1 scan -> first cycle at or after its RT
  bool has_ms1() const {
    static const bool off = std::getenv("FASTDIA_NO_MS1") != nullptr;  // developer aid: ablate MS1
    return !off && ms1.n_cycles > 0 && ms1.n_peaks() > 0;
  }

  int n_cycles() const { return static_cast<int>(cycle_rt.size()); }
  int n_windows() const { return static_cast<int>(win_lo.size()); }
  // Window whose centre is closest to mz among windows that contain it, or -1.
  int window_of(double mz) const;
  // First cycle whose RT is >= rt (clamped to [0, n_cycles]).
  int cycle_at(double rt) const;
  double rt_of_cycle(double cycle) const;  // linear interpolation
};

struct IndexParams {
  double bin_ppm = 10.0;
  double min_mz = 100.0;
  double max_mz = 2500.0;
};

// Detects the DIA isolation scheme (distinct MS2 windows), assigns each MS2 spectrum
// to a cycle (n-th occurrence of its window), and builds the XIC index.
DiaRun index_run(const RawRun& raw, const IndexParams& p);

// Reads a run by file extension: .mzML (see mzml.hpp). Thermo .raw must be converted to
// mzML first (docs/usage.md); Bruker .d is not supported yet.
RawRun read_run(const std::string& path);

}  // namespace fastdia
