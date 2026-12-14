// Synthetic DIA data for tests and benchmarks: a random proteome and a simulated run
// with known truth (which precursors are present, RT distortion, mass error, noise).
// Uses its own RNG transforms so results are identical on every compiler/platform.
#pragma once
#include <cstdint>
#include <vector>

#include "fastdia/library.hpp"
#include "fastdia/run.hpp"

namespace fastdia {

class Rng {
 public:
  explicit Rng(uint64_t seed) : s_(seed ? seed : 0x9E3779B97F4A7C15ull) {}
  uint64_t next();             // splitmix64
  double uniform();            // [0, 1)
  double normal();             // Box-Muller
  uint64_t below(uint64_t n) { return next() % n; }
 private:
  uint64_t s_;
};

std::vector<Protein> random_proteome(int n_proteins, int mean_length, uint64_t seed);

struct SimParams {
  double gradient_min = 30.0;
  double cycle_s = 1.2;
  double win_lo = 400.0, win_hi = 1200.0, win_width = 25.0;  // isolation scheme
  double peak_sigma_s = 4.0;          // elution peak sigma
  double present_fraction = 0.3;      // of targets (of present proteins)
  double protein_fraction = 1.0;      // proteins in the sample; < 1 makes presence protein-driven
  double rt_noise = 0.01;             // fraction of gradient (sd)
  double ppm_offset = 4.0;            // systematic MS2 error
  double ppm_sd = 2.0;
  double frag_noise = 0.3;            // lognormal sd on fragment intensities vs library
  double log_abundance_mean = 10.0, log_abundance_sd = 1.2;
  int noise_peaks = 150;              // random peaks per MS2 spectrum
  double noise_log_mean = 6.0;
  double detection_limit = 30.0;
  uint64_t seed = 7;
};

// lib must hold predicted targets (decoys are ignored). present[i] = 1 for simulated rows.
RawRun simulate_run(const Library& lib, const SimParams& p, std::vector<uint8_t>* present);

}  // namespace fastdia
