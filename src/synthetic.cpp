#include "fastdia/synthetic.hpp"

#include <cmath>
#include <string>

namespace fastdia {

uint64_t Rng::next() {
  uint64_t z = (s_ += 0x9E3779B97F4A7C15ull);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  return z ^ (z >> 31);
}

double Rng::uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }

double Rng::normal() {
  double u1 = uniform();
  while (u1 <= 1e-300) u1 = uniform();
  const double u2 = uniform();
  return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
}

std::vector<Protein> random_proteome(int n_proteins, int mean_length, uint64_t seed) {
  // Approximate human amino-acid frequencies (%).
  static const char aa[] = "ACDEFGHIKLMNPQRSTVWY";
  static const double freq[] = {7.0, 2.3, 4.7, 7.1, 3.7, 6.6, 2.6, 4.3, 5.7, 10.0,
                                2.1, 3.6, 6.3, 4.8, 5.6, 8.3, 5.4, 6.0, 1.2, 2.7};
  double cum[20], s = 0;
  for (int k = 0; k < 20; ++k) cum[k] = (s += freq[k]);
  Rng rng(seed);
  std::vector<Protein> out(n_proteins);
  for (int i = 0; i < n_proteins; ++i) {
    out[i].accession = "SYN" + std::to_string(i + 1);
    const int len = std::max(50, static_cast<int>(mean_length * (0.5 + rng.uniform())));
    out[i].sequence = "M";
    for (int k = 1; k < len; ++k) {
      const double u = rng.uniform() * s;
      int a = 0;
      while (a < 19 && u > cum[a]) ++a;
      out[i].sequence.push_back(aa[a]);
    }
  }
  return out;
}

RawRun simulate_run(const Library& lib, const SimParams& p, std::vector<uint8_t>* present) {
  Rng rng(p.seed);
  const double cycle_min = p.cycle_s / 60.0;
  const int n_cycles = static_cast<int>(p.gradient_min / cycle_min);
  std::vector<double> lo, hi;
  for (double a = p.win_lo; a < p.win_hi - 1e-9; a += p.win_width) { lo.push_back(a); hi.push_back(a + p.win_width); }
  const int n_win = static_cast<int>(lo.size());
  // peaks per (cycle, window)
  std::vector<std::vector<float>> pmz(static_cast<size_t>(n_cycles) * n_win), pin(pmz.size());
  if (present) present->assign(lib.size(), 0);
  const double sigma_c = p.peak_sigma_s / p.cycle_s;
  const int reach = static_cast<int>(std::ceil(4 * sigma_c));
  // Proteins in the sample (separate RNG stream so protein_fraction = 1 leaves runs unchanged).
  std::vector<uint8_t> protein_in(lib.protein_names.size(), 1);
  if (p.protein_fraction < 1.0) {
    Rng prng(p.seed ^ 0x5EEDull);
    for (auto& v : protein_in) v = prng.uniform() < p.protein_fraction;
  }
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (lib.decoy[i] || rng.uniform() >= p.present_fraction) continue;
    bool in_sample = false;
    for (int64_t k = lib.prot_start[i]; k < lib.prot_stop[i]; ++k) in_sample |= protein_in[lib.prot_ids[k]] != 0;
    if (!in_sample) continue;
    int w = -1;
    double best = 1e300;
    for (int k = 0; k < n_win; ++k)
      if (lib.mz[i] >= lo[k] && lib.mz[i] < hi[k] && std::abs(lib.mz[i] - 0.5 * (lo[k] + hi[k])) < best) {
        best = std::abs(lib.mz[i] - 0.5 * (lo[k] + hi[k])); w = k;
      }
    if (w < 0) continue;
    // nonlinear RT distortion + noise, gradient uses 5-95 %
    const double x = lib.rt[i];
    const double g = 0.05 + 0.9 * (x + 0.12 * std::sin(3.14159265358979 * x)) / 1.0 + p.rt_noise * rng.normal();
    if (g < 0.02 || g > 0.98) continue;
    const double apex = g * n_cycles;
    if (present) (*present)[i] = 1;
    const double abundance = std::exp(p.log_abundance_mean + p.log_abundance_sd * rng.normal());
    for (int64_t f = lib.frag_start[i]; f < lib.frag_stop[i]; ++f) {
      const double fi = abundance * lib.frag_int[f] * std::exp(p.frag_noise * rng.normal());
      for (int c = static_cast<int>(apex) - reach; c <= static_cast<int>(apex) + reach; ++c) {
        if (c < 0 || c >= n_cycles) continue;
        const double d = (c - apex) / sigma_c;
        const double v = fi * std::exp(-0.5 * d * d) * (1.0 + 0.1 * rng.normal());
        if (v < p.detection_limit) continue;
        const double mz = lib.frag_mz[f] * (1.0 + 1e-6 * (p.ppm_offset + p.ppm_sd * rng.normal()));
        pmz[static_cast<size_t>(c) * n_win + w].push_back(static_cast<float>(mz));
        pin[static_cast<size_t>(c) * n_win + w].push_back(static_cast<float>(v));
      }
    }
  }
  RawRun raw;
  raw.name = "synthetic";
  const std::vector<float> empty;
  for (int c = 0; c < n_cycles; ++c) {
    const double t0 = c * cycle_min;
    raw.add_spectrum(1, t0, 0, 0, empty, empty);
    for (int w = 0; w < n_win; ++w) {
      auto& m = pmz[static_cast<size_t>(c) * n_win + w];
      auto& in = pin[static_cast<size_t>(c) * n_win + w];
      for (int k = 0; k < p.noise_peaks; ++k) {
        m.push_back(static_cast<float>(150.0 + rng.uniform() * 1650.0));
        in.push_back(static_cast<float>(std::exp(p.noise_log_mean + rng.normal())));
      }
      raw.add_spectrum(2, t0 + cycle_min * (w + 1) / (n_win + 1), lo[w], hi[w], m, in);
      std::vector<float>().swap(m);
      std::vector<float>().swap(in);
    }
  }
  return raw;
}

}  // namespace fastdia
