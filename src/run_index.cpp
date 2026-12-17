#include "fastdia/run_index.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace fastdia {

int64_t RunIndex::bin_of(double mz_value) const {
  return static_cast<int64_t>(std::floor(std::log(mz_value) * inv_log_step)) - min_bin;
}

RunIndex RunIndex::build(int n_windows, int n_cycles, int64_t n_spec, const int32_t* spec_window,
                         const int32_t* spec_cycle, const int64_t* peak_offsets,
                         const float* peak_mz, const float* peak_intensity, double bin_ppm,
                         double mz_min, double mz_max) {
  if (n_windows <= 0 || n_cycles <= 0) throw std::invalid_argument("empty run");
  if (!(mz_min > 0 && mz_max > mz_min)) throw std::invalid_argument("bad m/z range");
  RunIndex r;
  r.n_windows = n_windows;
  r.n_cycles = n_cycles;
  r.bin_ppm = bin_ppm;
  r.inv_log_step = 1.0 / std::log1p(bin_ppm * 1e-6);
  r.min_bin = static_cast<int64_t>(std::floor(std::log(mz_min) * r.inv_log_step));
  r.n_bins = static_cast<int64_t>(std::floor(std::log(mz_max) * r.inv_log_step)) - r.min_bin + 1;

  // Spectra of each window, in input (time) order.
  std::vector<std::vector<int64_t>> specs(n_windows);
  for (int64_t s = 0; s < n_spec; ++s) {
    const int w = spec_window[s];
    if (w < 0 || w >= n_windows) continue;
    if (spec_cycle[s] < 0 || spec_cycle[s] >= n_cycles) throw std::out_of_range("cycle");
    specs[w].push_back(s);
  }
  r.bucket_start.resize(n_windows);
  r.mz.resize(n_windows);
  r.intensity.resize(n_windows);
  r.cycle.resize(n_windows);

  // Windows are independent: build them in parallel.
#pragma omp parallel for schedule(dynamic, 1)
  for (int w = 0; w < n_windows; ++w) {
    auto& st = r.bucket_start[w];
    std::vector<uint32_t> counts(r.n_bins + 1, 0);
    for (int64_t s : specs[w])
      for (int64_t p = peak_offsets[s]; p < peak_offsets[s + 1]; ++p) {
        const double m = peak_mz[p];
        if (m < mz_min || m > mz_max || !(peak_intensity[p] > 0)) continue;
        counts[r.bin_of(m) + 1]++;
      }
    st.resize(r.n_bins + 1);
    std::partial_sum(counts.begin(), counts.end(), st.begin());
    const uint32_t n = st.back();
    auto& mzw = r.mz[w];
    auto& inw = r.intensity[w];
    auto& cyw = r.cycle[w];
    mzw.resize(n); inw.resize(n); cyw.resize(n);
    std::vector<uint32_t> fill(st.begin(), st.end() - 1);
    for (int64_t s : specs[w])
      for (int64_t p = peak_offsets[s]; p < peak_offsets[s + 1]; ++p) {
        const double m = peak_mz[p];
        if (m < mz_min || m > mz_max || !(peak_intensity[p] > 0)) continue;
        const uint32_t i = fill[r.bin_of(m)]++;
        mzw[i] = peak_mz[p];
        inw[i] = peak_intensity[p];
        cyw[i] = static_cast<uint32_t>(spec_cycle[s]);
      }
    // Sort each bucket by cycle; spectra usually arrive in cycle order, so this is rare.
    std::vector<uint32_t> perm, tcy;
    std::vector<float> tmz, tin;
    for (int64_t b = 0; b < r.n_bins; ++b) {
      const uint32_t a = st[b], e = st[b + 1];
      if (e - a < 2 || std::is_sorted(cyw.begin() + a, cyw.begin() + e)) continue;
      perm.resize(e - a);
      std::iota(perm.begin(), perm.end(), a);
      std::stable_sort(perm.begin(), perm.end(), [&](uint32_t x, uint32_t y) { return cyw[x] < cyw[y]; });
      tmz.resize(e - a); tin.resize(e - a); tcy.resize(e - a);
      for (uint32_t k = 0; k < e - a; ++k) { tmz[k] = mzw[perm[k]]; tin[k] = inw[perm[k]]; tcy[k] = cyw[perm[k]]; }
      std::copy(tmz.begin(), tmz.end(), mzw.begin() + a);
      std::copy(tin.begin(), tin.end(), inw.begin() + a);
      std::copy(tcy.begin(), tcy.end(), cyw.begin() + a);
    }
  }
  return r;
}

void RunIndex::xic(int window, double mz_lo, double mz_hi, int c0, int c1, float* out,
                   float* mz_acc, double mz_ref) const {
  if (window < 0 || window >= n_windows || c1 <= c0 || c1 <= 0) return;  // c0 may be < 0 (run start)
  int64_t b0 = bin_of(mz_lo), b1 = bin_of(mz_hi);
  if (b1 < 0 || b0 >= n_bins) return;
  b0 = std::max<int64_t>(b0, 0);
  b1 = std::min<int64_t>(b1, n_bins - 1);
  const auto& st = bucket_start[window];
  const auto& cy = cycle[window];
  const auto& mzs = mz[window];
  const auto& its = intensity[window];
  const double inv_ref = mz_ref > 0 ? 1e6 / mz_ref : 0.0;
  for (int64_t b = b0; b <= b1; ++b) {
    const uint32_t a = st[b], e = st[b + 1];
    if (a == e) continue;
    uint32_t i = static_cast<uint32_t>(
        std::lower_bound(cy.begin() + a, cy.begin() + e, static_cast<uint32_t>(std::max(c0, 0))) - cy.begin());
    for (; i < e && cy[i] < static_cast<uint32_t>(c1); ++i) {
      const double m = mzs[i];
      if (m < mz_lo || m > mz_hi) continue;
      const int t = static_cast<int>(cy[i]) - c0;
      out[t] += its[i];
      if (mz_acc) mz_acc[t] += static_cast<float>(its[i] * (m - mz_ref) * inv_ref);
    }
  }
}

int64_t RunIndex::closest_peak(int window, double mz_lo, double mz_hi, int cyc, double mz_ref) const {
  if (window < 0 || window >= n_windows || cyc < 0 || cyc >= n_cycles) return -1;
  int64_t b0 = bin_of(mz_lo), b1 = bin_of(mz_hi);
  if (b1 < 0 || b0 >= n_bins) return -1;
  b0 = std::max<int64_t>(b0, 0);
  b1 = std::min<int64_t>(b1, n_bins - 1);
  const auto& st = bucket_start[window];
  const auto& cy = cycle[window];
  const auto& mzs = mz[window];
  int64_t best = -1;
  double bd = 1e300;
  for (int64_t b = b0; b <= b1; ++b) {
    const uint32_t a = st[b], e = st[b + 1];
    if (a == e) continue;
    uint32_t i = static_cast<uint32_t>(
        std::lower_bound(cy.begin() + a, cy.begin() + e, static_cast<uint32_t>(cyc)) - cy.begin());
    for (; i < e && cy[i] == static_cast<uint32_t>(cyc); ++i) {
      const double m = mzs[i];
      if (m < mz_lo || m > mz_hi) continue;
      if (std::abs(m - mz_ref) < bd) { bd = std::abs(m - mz_ref); best = i; }
    }
  }
  return best;
}

int64_t RunIndex::n_peaks() const {
  int64_t n = 0;
  for (const auto& v : mz) n += static_cast<int64_t>(v.size());
  return n;
}

}  // namespace fastdia
