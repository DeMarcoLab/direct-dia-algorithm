#include "fastdia/run.hpp"

#include "fastdia/mzml.hpp"

#include <algorithm>
#include <cctype>
#include <cstring>
#include <cmath>
#include <map>
#include <stdexcept>

namespace fastdia {

void RawRun::add_spectrum(int level, double rt_min, double lo, double hi,
                          const std::vector<float>& mzs, const std::vector<float>& ints) {
  if (mzs.size() != ints.size()) throw std::invalid_argument("mz/intensity size mismatch");
  ms_level.push_back(static_cast<int8_t>(level));
  rt.push_back(rt_min);
  iso_lo.push_back(lo);
  iso_hi.push_back(hi);
  mz.insert(mz.end(), mzs.begin(), mzs.end());
  intensity.insert(intensity.end(), ints.begin(), ints.end());
  peak_offsets.push_back(static_cast<int64_t>(mz.size()));
}

int DiaRun::window_of(double m) const {
  int best = -1;
  double best_d = 1e300;
  for (int w = 0; w < n_windows(); ++w) {
    if (m < win_lo[w] || m >= win_hi[w]) continue;
    const double d = std::abs(m - 0.5 * (win_lo[w] + win_hi[w]));
    if (d < best_d) { best_d = d; best = w; }
  }
  return best;
}

int DiaRun::cycle_at(double r) const {
  return static_cast<int>(std::lower_bound(cycle_rt.begin(), cycle_rt.end(), r) - cycle_rt.begin());
}

double DiaRun::rt_of_cycle(double c) const {
  if (cycle_rt.empty()) return 0.0;
  if (c <= 0) return cycle_rt.front();
  const int n = n_cycles();
  if (c >= n - 1) return cycle_rt.back();
  const int i = static_cast<int>(c);
  const double f = c - i;
  return cycle_rt[i] * (1 - f) + cycle_rt[i + 1] * f;
}

DiaRun index_run(const RawRun& raw, const IndexParams& p) {
  DiaRun run;
  run.name = raw.name;
  // Distinct windows, keyed on edges rounded to 0.01 Th.
  auto key = [](double lo, double hi) {
    return std::make_pair(std::llround(lo * 100), std::llround(hi * 100));
  };
  std::map<std::pair<long long, long long>, int> win_id;
  for (int64_t s = 0; s < raw.n_spectra(); ++s)
    if (raw.ms_level[s] == 2) win_id.emplace(key(raw.iso_lo[s], raw.iso_hi[s]), 0);
  if (win_id.empty()) throw std::runtime_error("no MS2 spectra in run " + raw.name);
  int w = 0;
  for (auto& kv : win_id) {
    kv.second = w++;
    run.win_lo.push_back(kv.first.first / 100.0);
    run.win_hi.push_back(kv.first.second / 100.0);
  }
  // Cycle of a spectrum = how many times its window was seen before.
  std::vector<int32_t> spec_window(raw.n_spectra(), -1), spec_cycle(raw.n_spectra(), 0);
  std::vector<int> seen(win_id.size(), 0);
  for (int64_t s = 0; s < raw.n_spectra(); ++s) {
    if (raw.ms_level[s] != 2) continue;
    const int id = win_id[key(raw.iso_lo[s], raw.iso_hi[s])];
    spec_window[s] = id;
    spec_cycle[s] = seen[id]++;
  }
  const int n_cycles = *std::max_element(seen.begin(), seen.end());
  // Cycle RT = mean RT of its spectra.
  std::vector<double> rt_sum(n_cycles, 0.0);
  std::vector<int> rt_n(n_cycles, 0);
  for (int64_t s = 0; s < raw.n_spectra(); ++s)
    if (spec_window[s] >= 0) { rt_sum[spec_cycle[s]] += raw.rt[s]; rt_n[spec_cycle[s]]++; }
  run.cycle_rt.resize(n_cycles);
  for (int c = 0; c < n_cycles; ++c) run.cycle_rt[c] = rt_sum[c] / std::max(1, rt_n[c]);
  for (int c = 1; c < n_cycles; ++c) run.cycle_rt[c] = std::max(run.cycle_rt[c], run.cycle_rt[c - 1]);

  run.ms2 = RunIndex::build(run.n_windows(), n_cycles, raw.n_spectra(), spec_window.data(),
                            spec_cycle.data(), raw.peak_offsets.data(), raw.mz.data(),
                            raw.intensity.data(), p.bin_ppm, p.min_mz, p.max_mz);
  // MS1 (precursor features): each MS1 scan belongs to the first cycle whose RT is at or after it.
  std::vector<int32_t> ms1_window(raw.n_spectra(), -1), ms1_cycle(raw.n_spectra(), 0);
  bool any_ms1 = false;
  for (int64_t s = 0; s < raw.n_spectra(); ++s) {
    if (raw.ms_level[s] != 1) continue;
    ms1_window[s] = 0;
    ms1_cycle[s] = std::min(run.cycle_at(raw.rt[s]), n_cycles - 1);
    any_ms1 = true;
  }
  if (any_ms1)
    run.ms1 = RunIndex::build(1, n_cycles, raw.n_spectra(), ms1_window.data(), ms1_cycle.data(),
                              raw.peak_offsets.data(), raw.mz.data(), raw.intensity.data(), p.bin_ppm,
                              p.min_mz, p.max_mz);
  return run;
}

RawRun read_run(const std::string& path) {
  auto ends_with = [&](const char* ext) {
    const size_t n = std::strlen(ext);
    if (path.size() < n) return false;
    for (size_t i = 0; i < n; ++i)
      if (std::tolower(static_cast<unsigned char>(path[path.size() - n + i])) != ext[i]) return false;
    return true;
  };
  if (ends_with(".mzml")) return read_mzml(path);
  if (ends_with(".raw"))
    throw std::runtime_error("Thermo .raw is not read directly yet; convert to mzML first (see docs/usage.md): " + path);
  if (ends_with(".d"))
    throw std::runtime_error("Bruker .d (timsTOF) is not supported yet: " + path);
  throw std::runtime_error("unknown raw file type (expected .mzML): " + path);
}

}  // namespace fastdia
