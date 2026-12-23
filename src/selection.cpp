#include "fastdia/selection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace fastdia {

namespace {

std::vector<float> gaussian_kernel(double sigma) {
  const int h = std::max(1, static_cast<int>(std::ceil(3.0 * sigma)));
  std::vector<float> k(2 * h + 1);
  double s = 0;
  for (int i = -h; i <= h; ++i) s += (k[i + h] = static_cast<float>(std::exp(-0.5 * i * i / (sigma * sigma))));
  for (auto& v : k) v = static_cast<float>(v / s);
  return k;
}

// out[t] = sum_j k[j] * in[t + j - h], zero padded.
void convolve(const float* in, int n, const std::vector<float>& k, float* out) {
  const int h = static_cast<int>(k.size() / 2);
  for (int t = 0; t < n; ++t) {
    float acc = 0.f;
    const int j0 = std::max(0, h - t), j1 = std::min(static_cast<int>(k.size()), n - t + h);
    for (int j = j0; j < j1; ++j) acc += k[j] * in[t + j - h];
    out[t] = acc;
  }
}

}  // namespace

Candidates select_candidates(const RunIndex& run, const Queries& q, const SelectionParams& p) {
  const int C = std::max(1, p.n_candidates);
  std::vector<int32_t> apex(q.n * C, -1);
  std::vector<float> score(q.n * C, -std::numeric_limits<float>::infinity());
  const auto kernel = gaussian_kernel(p.sigma_cycles);
  const double tol = p.ppm * 1e-6;
  const double off = p.ppm_offset * 1e-6;

#pragma omp parallel
  {
    std::vector<float> raw, smooth, s;
    std::vector<int> peaks;
#pragma omp for schedule(dynamic, 256)
    for (int64_t i = 0; i < q.n; ++i) {
      const int w = q.window[i];
      const int c0 = std::max(0, q.c0[i]);
      const int c1 = std::min(run.n_cycles, q.c1[i]);
      const int W = c1 - c0;
      if (w < 0 || W <= 0) continue;
      const int64_t fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(p.top_f, q.frag_stop[i] - fs));
      if (F <= 0) continue;

      raw.assign(static_cast<size_t>(W), 0.f);
      smooth.assign(static_cast<size_t>(W), 0.f);
      s.assign(static_cast<size_t>(W), 0.f);
      std::vector<int> n_present(W, 0);  // fragments with raw signal within 1 cycle of t (co-elution count)
      double wsum = 0;
      for (int f = 0; f < F; ++f) wsum += q.frag_int[fs + f];
      if (!(wsum > 0)) continue;

      for (int f = 0; f < F; ++f) {
        const double mz = q.frag_mz[fs + f] * (1.0 + off);
        std::fill(raw.begin(), raw.end(), 0.f);
        run.xic(w, mz * (1 - tol), mz * (1 + tol), c0, c1, raw.data());
        convolve(raw.data(), W, kernel, smooth.data());
        const float wf = static_cast<float>(q.frag_int[fs + f] / wsum);
        for (int t = 0; t < W; ++t) {
          if (smooth[t] > 0.f) {
            s[t] += wf * std::log1p(smooth[t]);
            // Smoothing spreads one raw point over 11 cycles, so presence is read from the raw trace, +-1 cycle.
            n_present[t] += raw[t] > 0.f || (t > 0 && raw[t - 1] > 0.f) || (t + 1 < W && raw[t + 1] > 0.f);
          }
        }
      }
      // Reward co-elution of many fragments: a single strong interfering fragment scores low.
      const float half = std::max(1.f, 0.5f * W);
      for (int t = 0; t < W; ++t) {
        s[t] *= static_cast<float>(n_present[t]) / F;
        if (p.rt_prior_weight > 0) {
          const float d = (c0 + t - q.rt_center[i]) / half;
          s[t] -= static_cast<float>(p.rt_prior_weight) * d * d;
        }
      }
      // Local maxima, then greedy pick with minimum separation.
      peaks.clear();
      for (int t = 0; t < W; ++t) {
        const bool left = t == 0 || s[t] >= s[t - 1];
        const bool right = t == W - 1 || s[t] > s[t + 1];
        if (left && right && s[t] > 0.f) peaks.push_back(t);
      }
      std::sort(peaks.begin(), peaks.end(), [&](int a, int b) { return s[a] > s[b]; });
      int kept = 0;
      for (int t : peaks) {
        bool ok = true;
        for (int k = 0; k < kept; ++k)
          if (std::abs(apex[i * C + k] - (c0 + t)) < p.min_separation) { ok = false; break; }
        if (!ok) continue;
        apex[i * C + kept] = c0 + t;
        score[i * C + kept] = s[t];
        if (++kept == C) break;
      }
    }
  }

  Candidates out;
  for (int64_t i = 0; i < q.n; ++i)
    for (int k = 0; k < C; ++k)
      if (apex[i * C + k] >= 0) {
        out.query.push_back(i);
        out.apex.push_back(apex[i * C + k]);
        out.score.push_back(score[i * C + k]);
        out.rank.push_back(static_cast<int8_t>(k));
      }
  return out;
}

}  // namespace fastdia
