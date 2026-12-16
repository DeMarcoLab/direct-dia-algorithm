#include "fastdia/scoring.hpp"

#include <algorithm>
#include <cmath>

namespace fastdia {

const char* feature_name(int f) {
  static const char* names[kNumFeatures] = {
      "selection_score", "corr_mean", "corr_count", "spectral_angle", "log_area", "mass_err_abs",
      "mass_err_signed", "rt_err", "matched", "frac_lib_matched", "apex_ratio", "hyperscore",
      "ms1_log_int", "ms1_ppm_abs", "ms1_ppm_signed", "ms1_iso_dev", "ms1_corr01", "ms1_ref_corr", "ms1_shape",
      "ms1_corr02", "ms1_apex_lag", "frag_apex_lag", "sharpness", "fwhm",
      "apex_surprise", "apex_surprise_w", "x_corr_delta", "x_matched_delta", "x_angle_delta",
      "x_surprise_delta", "x_rank"};
  return (f >= 0 && f < kNumFeatures) ? names[f] : "?";
}

bool is_classifier_feature(int f) { return f != kMassErrSigned && f != kMs1PpmSigned; }

namespace {

constexpr double kC13 = 1.0033548;  // 13C - 12C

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

Scores score_candidates(const RunIndex& run, const RunIndex* ms1, const Queries& q, const Candidates& c,
                        const ScoringParams& p) {
  Scores out;
  out.n = static_cast<int64_t>(c.query.size());
  out.features.assign(out.n * kNumFeatures, 0.f);
  out.frag_area.assign(out.n * p.top_f, 0.f);
  const double tol = p.ppm * 1e-6, off = p.ppm_offset * 1e-6;
  const double tol1 = p.ms1_ppm * 1e-6, off1 = p.ms1_ppm_offset * 1e-6;
  const bool use_ms1 = ms1 && ms1->n_cycles > 0 && q.prec_mz && q.charge;
  const int H = p.half_width, W = 2 * H + 1;

#pragma omp parallel
  {
    std::vector<float> xic, macc, total(W), m0(W), m1(W), m2(W), a0(W);
    std::vector<double> area;
    std::vector<float> flank(W + 2 * std::max(0, p.flank));
#pragma omp for schedule(dynamic, 256)
    for (int64_t k = 0; k < out.n; ++k) {
      const int64_t i = c.query[k];
      float* feat = &out.features[k * kNumFeatures];
      feat[kSelectionScore] = c.score[k];
      feat[kMs1PpmAbs] = static_cast<float>(p.ms1_ppm);
      feat[kMs1IsoDev] = 5.f;
      feat[kMs1ApexLag] = static_cast<float>(W);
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
      auto X = [&](int f) { return &xic[f * W]; };
      auto M = [&](int f) { return &macc[f * W]; };

      std::fill(total.begin(), total.end(), 0.f);
      area.assign(F, 0.0);
      double lib_sum = 0, lib_matched = 0, i_sum = 0, ppm_sum = 0, ppm_abs = 0, apex_int = 0;
      int matched = 0;
      for (int f = 0; f < F; ++f) {
        const float* x = X(f);
        const float* ma = M(f);
        for (int t = 0; t < W; ++t) {
          area[f] += x[t];
          total[t] += x[t];
          if (x[t] > 0) {
            const double e = ma[t] / x[t];
            ppm_sum += ma[t];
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
      double rsum = 0;
      int rn = 0, rgood = 0;
      for (int f = 0; f < std::min(F, 6); ++f) {
        const double r = pearson(X(f), total.data(), W);
        rsum += r; ++rn;
        if (r > 0.6) ++rgood;
      }
      for (int f = 6; f < F; ++f)
        if (pearson(X(f), total.data(), W) > 0.6) ++rgood;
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
      auto argmax = [&](const float* x) { int a = 0; for (int t = 1; t < W; ++t) if (x[t] > x[a]) a = t; return a; };
      {
        double lag = 0;
        const int n3 = std::min(F, 3);
        for (int f = 0; f < n3; ++f) lag += std::abs(argmax(X(f)) - H);
        feat[kFragApexLag] = static_cast<float>(n3 ? lag / n3 : H);
        const double l = H > 0 ? total[H - 1] : total[H], r = H + 1 < W ? total[H + 1] : total[H];
        feat[kSharpness] = static_cast<float>((2.0 * total[H] - l - r) / (2.0 * std::max({static_cast<double>(total[H]), l, r}) + 1.0));
        int lo = H, hi = H;
        const double half = 0.5 * total[H];
        while (lo > 0 && total[lo - 1] >= half && total[H] > 0) --lo;
        while (hi < W - 1 && total[hi + 1] >= half && total[H] > 0) ++hi;
        feat[kFwhm] = static_cast<float>(hi - lo + 1);
      }
      if (p.flank > 0) {
        const int E = p.flank, WF = W + 2 * E;
        double sur = 0, surw = 0, lw = 0;
        for (int f = 0; f < F; ++f) {
          lw += q.frag_int[fs + f];
          const float* x = X(f);
          if (x[H] <= 0 && (H == 0 || (x[H - 1] <= 0 && x[H + 1] <= 0))) continue;
          std::fill(flank.begin(), flank.end(), 0.f);
          const double mzc = q.frag_mz[fs + f] * (1.0 + off);
          run.xic(q.window[i], mzc * (1 - tol), mzc * (1 + tol), c0 - E, c0 - E + WF, flank.data());
          int hits = 0;
          for (int t = 0; t < E; ++t) hits += (flank[t] > 0) + (flank[E + W + t] > 0);
          // chance that at least one of 3 cycles has signal, from the per-cycle background rate
          const double rate = (hits + 0.5) / (2.0 * E + 1.0);
          const double chance = 1.0 - std::pow(1.0 - rate, 3);
          sur += -std::log(chance);
          surw += -std::log(chance) * q.frag_int[fs + f];
        }
        feat[kApexSurprise] = static_cast<float>(sur);
        feat[kApexSurpriseW] = static_cast<float>(lw > 0 ? surw / lw : 0.0);
      }

      // ---------------- MS1 (DIA-NN paper, Spectronaut, AlphaDIA all score the precursor signal)
      if (use_ms1) {
        const int z = std::max<int>(1, q.charge[i]);
        const double mz0 = q.prec_mz[i], mzc = mz0 * (1.0 + off1), mz1 = mzc + kC13 / z;
        std::fill(m0.begin(), m0.end(), 0.f);
        std::fill(m1.begin(), m1.end(), 0.f);
        std::fill(a0.begin(), a0.end(), 0.f);
        std::fill(m2.begin(), m2.end(), 0.f);
        const double mz2 = mzc + 2 * kC13 / z;
        ms1->xic(0, mz2 * (1 - tol1), mz2 * (1 + tol1), c0, c0 + W, m2.data());
        ms1->xic(0, mzc * (1 - tol1), mzc * (1 + tol1), c0, c0 + W, m0.data(), a0.data(), mz0);
        ms1->xic(0, mz1 * (1 - tol1), mz1 * (1 + tol1), c0, c0 + W, m1.data());
        float top = m0[H];
        int tt = H;
        for (int t = std::max(0, H - 1); t <= std::min(W - 1, H + 1); ++t)
          if (m0[t] > top) { top = m0[t]; tt = t; }
        feat[kMs1LogInt] = static_cast<float>(std::log1p(top));
        if (top > 0) {
          const double e = a0[tt] / m0[tt];
          feat[kMs1PpmSigned] = static_cast<float>(e);
          feat[kMs1PpmAbs] = static_cast<float>(std::abs(e - p.ms1_ppm_offset));
          // M1/M0 of an averagine-like peptide grows ~0.000555 per Da of mass.
          const double expect = mz0 * z * 0.000555;
          const double obs = m1[tt] / top;
          feat[kMs1IsoDev] = static_cast<float>(std::min(5.0, std::abs(std::log((obs + 1e-3) / expect))));
        }
        feat[kMs1Corr01] = static_cast<float>(pearson(m0.data(), m1.data(), W));
        feat[kMs1RefCorr] = static_cast<float>(pearson(m0.data(), total.data(), W));
        feat[kMs1Corr02] = static_cast<float>(pearson(m0.data(), m2.data(), W));
        feat[kMs1ApexLag] = static_cast<float>(top > 0 ? std::abs(argmax(m0.data()) - argmax(total.data())) : W);
        feat[kMs1Shape] = static_cast<float>(std::log((m0[H] + 1.0) / (0.5 * (m0[0] + m0[W - 1]) + 1.0)));
      }
    }
  }
  // cross-candidate scores
  std::vector<int64_t> order(out.n);
  for (int64_t k = 0; k < out.n; ++k) order[k] = k;
  std::stable_sort(order.begin(), order.end(), [&](int64_t a, int64_t b) { return c.query[a] < c.query[b]; });
  const int src[4] = {kCorrMean, kMatched, kSpectralAngle, kApexSurprise};
  const int dst[4] = {kXCorrDelta, kXMatchedDelta, kXAngleDelta, kXSurpriseDelta};
  for (int64_t a = 0; a < out.n;) {
    int64_t e = a;
    while (e < out.n && c.query[order[e]] == c.query[order[a]]) ++e;
    for (int64_t u = a; u < e; ++u) {
      float* fu = &out.features[order[u] * kNumFeatures];
      int rank = 0;
      for (int j = 0; j < 4; ++j) {
        float best = -1e30f;
        for (int64_t v = a; v < e; ++v)
          if (v != u) best = std::max(best, out.features[order[v] * kNumFeatures + src[j]]);
        fu[dst[j]] = e - a > 1 ? fu[src[j]] - best : 0.f;
      }
      for (int64_t v = a; v < e; ++v)
        if (v != u && c.score[order[v]] > c.score[order[u]]) ++rank;
      fu[kXRank] = static_cast<float>(rank);
    }
    a = e;
  }
  return out;
}

}  // namespace fastdia
