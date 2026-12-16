#include "fastdia/scoring.hpp"

#include <algorithm>
#include <cmath>
#include <functional>

namespace fastdia {

const char* feature_name(int f) {
  static const char* names[kNumFeatures] = {
      "selection_score", "corr_mean", "corr_count", "spectral_angle", "log_area", "mass_err_abs",
      "mass_err_signed", "rt_err", "matched", "frac_lib_matched", "apex_ratio", "hyperscore",
      "ref_corr_mean", "ref_corr_1", "ref_corr_2", "ref_corr_3", "ref_corr_4", "ref_corr_5", "ref_corr_6",
      "ref_corr_min3", "ref_corr_rest", "ref_good", "ref_lib_cos",
      "tight_corr", "tight_ratio", "apex_surprise",
      "shadow_ratio", "shadow_corr", "iso1_corr",
      "ms1_log_int", "ms1_ppm_abs", "ms1_ppm_signed", "ms1_iso_dev", "ms1_corr01", "ms1_ref_corr", "ms1_shape"};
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
  const double ttol = tol * p.tight_factor;
  const double tol1 = p.ms1_ppm * 1e-6, off1 = p.ms1_ppm_offset * 1e-6;
  const bool use_ms1 = ms1 && ms1->n_cycles > 0 && q.prec_mz && q.charge;
  const int H = p.half_width, W = 2 * H + 1, E = std::max(0, p.flank), WW = W + 2 * E;

#pragma omp parallel
  {
    std::vector<float> wide, macc, total(W), prof(W), tmp(W), tmp2(W), mf(W), mp(W), m0(W), m1(W), a0(W);
    std::vector<double> area, R, rs;
#pragma omp for schedule(dynamic, 256)
    for (int64_t k = 0; k < out.n; ++k) {
      const int64_t i = c.query[k];
      float* feat = &out.features[k * kNumFeatures];
      feat[kSelectionScore] = c.score[k];
      feat[kMs1PpmAbs] = static_cast<float>(p.ms1_ppm);
      feat[kMs1IsoDev] = 5.f;
      const int64_t fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(p.top_f, q.frag_stop[i] - fs));
      if (F <= 0) continue;
      const int c0 = c.apex[k] - H, cw = c0 - E;
      wide.assign(static_cast<size_t>(F) * WW, 0.f);
      macc.assign(static_cast<size_t>(F) * WW, 0.f);
      for (int f = 0; f < F; ++f) {
        const double mz = q.frag_mz[fs + f];
        const double mzc = mz * (1.0 + off);
        // ppm accumulated against the theoretical m/z, so kMassErrSigned is the raw error
        run.xic(q.window[i], mzc * (1 - tol), mzc * (1 + tol), cw, cw + WW, &wide[f * WW], &macc[f * WW], mz);
      }
      auto X = [&](int f) { return &wide[f * WW + E]; };   // core trace of fragment f (W cycles)
      auto M = [&](int f) { return &macc[f * WW + E]; };

      // ---------------- original features (summed profile)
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

      // ---------------- reference elution profile: the fragment that co-elutes best with the
      // others (DIA-NN paper; best-fragment choice by summed correlation as in DIA-NN 1.7.12),
      // smoothed with a 1-2-1 kernel.
      R.assign(static_cast<size_t>(F) * F, 0.0);
      for (int a = 0; a < F; ++a)
        for (int b = a + 1; b < F; ++b) R[a * F + b] = R[b * F + a] = pearson(X(a), X(b), W);
      int ref = 0;
      double best = -1;
      for (int a = 0; a < F; ++a) {
        double s = 0;
        for (int b = 0; b < F; ++b)
          if (b != a) s += std::max(0.0, R[a * F + b]);
        if (s > best) { best = s; ref = a; }
      }
      {
        const float* x = X(ref);
        for (int t = 0; t < W; ++t) {
          const double l = t > 0 ? x[t - 1] : x[t], r = t + 1 < W ? x[t + 1] : x[t];
          prof[t] = static_cast<float>(0.25 * l + 0.5 * x[t] + 0.25 * r);
        }
      }
      auto min3 = [&](const float* x, float* o) {
        for (int t = 0; t < W; ++t) {
          float v = x[t];
          if (t > 0) v = std::min(v, x[t - 1]);
          if (t + 1 < W) v = std::min(v, x[t + 1]);
          o[t] = v;
        }
      };
      min3(prof.data(), mp.data());
      rs.clear();
      double top_sum = 0, rest_sum = 0, min_sum = 0;
      int top_n = 0, rest_n = 0, good = 0;
      for (int f = 0; f < F; ++f) {
        if (f == ref) continue;
        const double r = pearson(X(f), prof.data(), W);
        rs.push_back(r);
        if (r > 0.8) ++good;
        if (f < 6) {
          top_sum += r; ++top_n;
          min3(X(f), mf.data());
          min_sum += pearson(mf.data(), mp.data(), W);
        } else {
          rest_sum += r; ++rest_n;
        }
      }
      std::sort(rs.begin(), rs.end(), std::greater<double>());
      feat[kRefCorrMean] = static_cast<float>(top_n ? top_sum / top_n : 0.0);
      for (int j = 0; j < 6; ++j) feat[kRefCorr1 + j] = static_cast<float>(j < static_cast<int>(rs.size()) ? rs[j] : 0.0);
      feat[kRefCorrMin3] = static_cast<float>(top_n ? min_sum / top_n : 0.0);
      feat[kRefCorrRest] = static_cast<float>(rest_n ? rest_sum / rest_n : 0.0);
      feat[kRefGood] = static_cast<float>(good);
      int ta = 0;
      for (int t = 1; t < W; ++t)
        if (prof[t] > prof[ta]) ta = t;
      {
        double d2 = 0, l2 = 0, o2 = 0;
        for (int f = 0; f < F; ++f) {
          const double a = std::sqrt(static_cast<double>(q.frag_int[fs + f])), b = std::sqrt(static_cast<double>(X(f)[ta]));
          d2 += a * b; l2 += a * a; o2 += b * b;
        }
        feat[kRefLibCos] = static_cast<float>((l2 > 0 && o2 > 0) ? d2 / std::sqrt(l2 * o2) : 0.0);
      }

      // ---------------- interference: tight re-extraction (DIA-NN 1.7.12 idea), apex coincidence
      // (AlphaDIA idea): how surprising is signal at the apex given how often the fragment's
      // m/z shows signal in the flank cycles.
      const int F6 = std::min(F, 6);
      {
        double tc = 0, ta_sum = 0, fa_sum = 0;
        for (int f = 0; f < F6; ++f) {
          std::fill(tmp.begin(), tmp.end(), 0.f);
          const double mzc = q.frag_mz[fs + f] * (1.0 + off);
          run.xic(q.window[i], mzc * (1 - ttol), mzc * (1 + ttol), c0, c0 + W, tmp.data());
          tc += pearson(tmp.data(), prof.data(), W);
          for (int t = 0; t < W; ++t) { ta_sum += tmp[t]; fa_sum += X(f)[t]; }
        }
        feat[kTightCorr] = static_cast<float>(F6 ? tc / F6 : 0.0);
        feat[kTightRatio] = static_cast<float>(std::log((ta_sum + 1.0) / (fa_sum + 1.0)));
      }
      if (E > 0) {
        double surprise = 0;
        for (int f = 0; f < F; ++f) {
          const float* xw = &wide[f * WW];
          const float* x = X(f);
          if (x[H] <= 0 && (H == 0 || (x[H - 1] <= 0 && x[H + 1] <= 0))) continue;
          int hits = 0;
          for (int t = 0; t < E; ++t) hits += (xw[t] > 0) + (xw[E + W + t] > 0);
          surprise += -std::log((hits + 1.0) / (2.0 * E + 2.0));
        }
        feat[kApexSurprise] = static_cast<float>(surprise);
      }

      // ---------------- fragment isotopes: M-1 should be empty (DIA-NN 1.7.12 "shadow"),
      // M+1 should co-elute (AlphaDIA).
      {
        double sr = 0, sc = 0, ic = 0;
        for (int f = 0; f < F6; ++f) {
          const int z = q.frag_charge ? std::max<int>(1, q.frag_charge[fs + f]) : 1;
          const double mzc = q.frag_mz[fs + f] * (1.0 + off);
          const double ms = mzc - kC13 / z, mi = mzc + kC13 / z;
          std::fill(tmp.begin(), tmp.end(), 0.f);
          run.xic(q.window[i], ms * (1 - tol), ms * (1 + tol), c0, c0 + W, tmp.data());
          double sa = 0;
          for (int t = 0; t < W; ++t) sa += tmp[t];
          sr += std::log((sa + 1.0) / (area[f] + 1.0));
          sc += pearson(tmp.data(), prof.data(), W);
          std::fill(tmp2.begin(), tmp2.end(), 0.f);
          run.xic(q.window[i], mi * (1 - tol), mi * (1 + tol), c0, c0 + W, tmp2.data());
          ic += pearson(tmp2.data(), prof.data(), W);
        }
        if (F6) {
          feat[kShadowRatio] = static_cast<float>(sr / F6);
          feat[kShadowCorr] = static_cast<float>(sc / F6);
          feat[kIso1Corr] = static_cast<float>(ic / F6);
        }
      }

      // ---------------- MS1 (DIA-NN paper, Spectronaut, AlphaDIA all score the precursor signal)
      if (use_ms1) {
        const int z = std::max<int>(1, q.charge[i]);
        const double mz0 = q.prec_mz[i], mzc = mz0 * (1.0 + off1), mz1 = mzc + kC13 / z;
        std::fill(m0.begin(), m0.end(), 0.f);
        std::fill(m1.begin(), m1.end(), 0.f);
        std::fill(a0.begin(), a0.end(), 0.f);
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
        feat[kMs1RefCorr] = static_cast<float>(pearson(m0.data(), prof.data(), W));
        feat[kMs1Shape] = static_cast<float>(std::log((m0[H] + 1.0) / (0.5 * (m0[0] + m0[W - 1]) + 1.0)));
      }
    }
  }
  return out;
}

}  // namespace fastdia
