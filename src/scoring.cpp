#include "fastdia/scoring.hpp"

#include <algorithm>
#include <cmath>

namespace fastdia {

const char* feature_name(int f) {
  static const char* names[kNumFeatures] = {
      "selection_score", "corr_mean", "corr_count", "spectral_angle", "log_area", "mass_err_abs",
      "mass_err_signed", "rt_err", "matched", "frac_lib_matched", "apex_ratio", "hyperscore"};
  return (f >= 0 && f < kNumFeatures) ? names[f] : "?";
}

namespace {

double pearson(const float* a, const float* b, int n) {
  double ma = 0, mb = 0;
  for (int i = 0; i < n; ++i) { ma += a[i]; mb += b[i]; }
  ma /= n; mb /= n;
  double sab = 0, saa = 0, sbb = 0;
  for (int i = 0; i < n; ++i) {
    const double x = a[i] - ma, y = b[i] - mb;
    sab += x * y; saa += x * x; sbb += y * y;
  }
  return (saa > 0 && sbb > 0) ? sab / std::sqrt(saa * sbb) : 0.0;
}

}  // namespace

Scores score_candidates(const RunIndex& run, const Queries& q, const Candidates& c,
                        const ScoringParams& p) {
  Scores out;
  out.n = static_cast<int64_t>(c.query.size());
  out.features.assign(out.n * kNumFeatures, 0.f);
  out.frag_area.assign(out.n * p.top_f, 0.f);
  const double tol = p.ppm * 1e-6, off = p.ppm_offset * 1e-6;
  const int H = p.half_width, W = 2 * H + 1;

#pragma omp parallel
  {
    std::vector<float> xic, macc, total(W);
    std::vector<double> area;
#pragma omp for schedule(dynamic, 256)
    for (int64_t k = 0; k < out.n; ++k) {
      const int64_t i = c.query[k];
      float* feat = &out.features[k * kNumFeatures];
      feat[kSelectionScore] = c.score[k];
      const int64_t fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(p.top_f, q.frag_stop[i] - fs));
      if (F <= 0) continue;
      const int c0 = c.apex[k] - H;
      xic.assign(static_cast<size_t>(F) * W, 0.f);
      macc.assign(static_cast<size_t>(F) * W, 0.f);
      for (int f = 0; f < F; ++f) {
        const double mz = q.frag_mz[fs + f];
        const double mzc = mz * (1.0 + off);
        // ppm accumulated against the theoretical m/z, so kMassErrSigned is the raw error
        run.xic(q.window[i], mzc * (1 - tol), mzc * (1 + tol), c0, c0 + W, &xic[f * W], &macc[f * W], mz);
      }
      std::fill(total.begin(), total.end(), 0.f);
      area.assign(F, 0.0);
      double lib_sum = 0, lib_matched = 0, i_sum = 0, ppm_sum = 0, ppm_abs = 0, apex_int = 0;
      int matched = 0;
      for (int f = 0; f < F; ++f) {
        const float* x = &xic[f * W];
        for (int t = 0; t < W; ++t) {
          area[f] += x[t];
          total[t] += x[t];
          if (x[t] > 0) {
            const double e = macc[f * W + t] / x[t];
            ppm_sum += macc[f * W + t];
            ppm_abs += x[t] * std::abs(e - p.ppm_offset);
            i_sum += x[t];
          }
        }
        lib_sum += q.frag_int[fs + f];
        const float near_apex = x[H] + (H > 0 ? x[H - 1] + x[H + 1] : 0.f);
        if (near_apex > 0) {
          ++matched;
          lib_matched += q.frag_int[fs + f];
          apex_int += x[H];
        }
        out.frag_area[k * p.top_f + f] = static_cast<float>(area[f]);
      }
      // co-elution of the top fragments
      double rsum = 0;
      int rn = 0, rgood = 0;
      for (int f = 0; f < std::min(F, 6); ++f) {
        const double r = pearson(&xic[f * W], total.data(), W);
        rsum += r; ++rn;
        if (r > 0.6) ++rgood;
      }
      for (int f = 6; f < F; ++f)
        if (pearson(&xic[f * W], total.data(), W) > 0.6) ++rgood;
      // spectral angle on sqrt intensities
      double dot = 0, nl = 0, no = 0;
      for (int f = 0; f < F; ++f) {
        const double a = std::sqrt(static_cast<double>(q.frag_int[fs + f])), b = std::sqrt(area[f]);
        dot += a * b; nl += a * a; no += b * b;
      }
      const double cosv = (nl > 0 && no > 0) ? std::min(1.0, dot / std::sqrt(nl * no)) : 0.0;
      double tot_area = 0;
      for (int t = 0; t < W; ++t) tot_area += total[t];
      const double edge = 0.5 * (total[0] + total[W - 1]) + 1.0;

      feat[kCorrMean] = static_cast<float>(rn ? rsum / rn : 0.0);
      feat[kCorrCount] = static_cast<float>(rgood);
      feat[kSpectralAngle] = static_cast<float>(1.0 - 2.0 * std::acos(cosv) / 3.14159265358979);
      feat[kLogArea] = static_cast<float>(std::log1p(tot_area));
      feat[kMassErrAbs] = static_cast<float>(i_sum > 0 ? ppm_abs / i_sum : p.ppm);
      feat[kMassErrSigned] = static_cast<float>(i_sum > 0 ? ppm_sum / i_sum : 0.0);
      feat[kRtErr] = std::abs(static_cast<float>(c.apex[k]) - q.rt_center[i]);
      feat[kMatched] = static_cast<float>(matched);
      feat[kFracLibMatched] = static_cast<float>(lib_sum > 0 ? lib_matched / lib_sum : 0.0);
      feat[kApexRatio] = static_cast<float>(std::log((total[H] + 1.0) / edge));
      feat[kHyperscore] = static_cast<float>(std::lgamma(matched + 1.0) + std::log1p(apex_int));
    }
  }
  return out;
}

}  // namespace fastdia
