// Evidence for one-scan peaks: the seen/missed fragment likelihood, claim rarity and window share.
//
// At 250 pg a peptide's peak is 1-3 scans wide and most fragments have no signal, so the
// co-elution scores (correlations over the peak) collapse for real faint peptides as they do for
// decoys. These scores need only the apex scan. The ideas are from alphadia-search-rs (MannLabs,
// commit 51627d7, Apache-2.0): peak_group_scoring/detection/faint.rs, scan_context/mod.rs and
// window_share.rs. This is a fresh C++ implementation of those ideas for fastdia's data layout;
// constants follow alphadia-search-rs where noted.
//
// 1. Seen/missed likelihood ratio (alphadia `det_faint_hits`, `det_faint_miss`). For a candidate with
//    abundance a (log2 intensity of its strongest library fragment), fragment i is expected at
//    mu_i = a + log2(lib_i / lib_max). Peptide present: a seen fragment has log2 intensity
//    y ~ N(mu_i, scatter^2) and is seen with probability Phi((y - limit) / width); a missing one
//    costs ln Phi(-(mu_i - limit) / sqrt(scatter^2 + width^2)). Background only: channel i is hit
//    with its flank rate b_i at an intensity from the run's background density f_B. A hit adds
//    ln(1 + (1 - b_i) g_i(y) / (b_i f_B(y))). The sum is maximised over a. The curve (limit, width,
//    scatter) is fitted on the 5,000 candidates with the highest selection score.
// 2. Claim rarity (alphadia `claim_rarity`, `scan_log_candidates`): each fragment claims the closest
//    raw peak at the apex cycle; a peak matched by many candidates is weak evidence for each.
// 3. Window share (alphadia `apex_window_signal_frac` + rank + z-score): the fragments' share of the
//    window's MS2 signal at the apex, compared with the candidates of the same window within
//    2 apex cycles.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "fastdia/scoring.hpp"

namespace fastdia {
namespace {

constexpr int kFlankMin = 4, kFlankMax = 9;    // alphadia FLANK_MIN / FLANK_MAX (cycles from the apex)
constexpr double kPriorWeight = 2.0;           // pseudo-scans of the run-wide rate b0
constexpr double kMinP = 1e-6;
constexpr int kBackgroundSample = 20000;       // candidates sampled for b0 and f_B
constexpr int kFitCandidates = 5000;
constexpr int kMinFitHits = 500;
constexpr double kBinLog2 = 0.1;               // background density: 320 bins of 0.1 log2 from 0
constexpr int kNumBins = 320;
constexpr double kDensityFloor = 1e-4;
constexpr double kAbStep = 0.25, kAbBelow = 4.0, kAbAbove = 2.0;
constexpr int kCoarse = 4;
constexpr double kLnSqrt2Pi = 0.9189385332046727;
constexpr int kShareRadius = 2;

double ln_ndtr(double x) {  // ln Phi(x), stable for large negative x
  if (x > -5) return std::log(std::max(1e-300, 0.5 * std::erfc(-x / std::sqrt(2.0))));
  // asymptotic: Phi(x) ~ phi(x)/|x| (1 - 1/x^2 + 3/x^4)
  const double x2 = x * x;
  return -0.5 * x2 - kLnSqrt2Pi - std::log(-x) + std::log1p(-1.0 / x2 + 3.0 / (x2 * x2));
}

struct Curve { double limit, width, scatter; };

// Lookup tables for the per-candidate loop (12M candidates x ~18 abundances x 12 fragments):
// ln Phi(x) on [-12, 12] and softplus(e) = ln(1 + exp(e)) on [-30, 30], step 1/64, linear interpolation.
struct Tables {
  static constexpr double kStep = 1.0 / 64, kLnLo = -12, kLnHi = 12, kSpLo = -30, kSpHi = 30;
  std::vector<double> lnphi, sp;
  Tables() {
    for (double x = kLnLo; x <= kLnHi + kStep; x += kStep) lnphi.push_back(ln_ndtr(x));
    for (double x = kSpLo; x <= kSpHi + kStep; x += kStep) sp.push_back(std::log1p(std::exp(x)));
  }
  static double interp(const std::vector<double>& t, double lo, double x) {
    const double u = (x - lo) / kStep;
    const int i = static_cast<int>(u);
    const double f = u - i;
    return t[i] + f * (t[i + 1] - t[i]);
  }
  double ln_phi(double x) const {
    if (x <= kLnLo) return ln_ndtr(x);
    if (x >= kLnHi) return 0.0;
    return interp(lnphi, kLnLo, x);
  }
  double softplus(double e) const {
    if (e <= kSpLo) return std::exp(e);
    if (e >= kSpHi) return e;
    return interp(sp, kSpLo, e);
  }
};
const Tables& tables() { static const Tables t; return t; }

struct Frag { double rel; double y; bool seen; double b; };  // log2(lib/top), log2 apex int, hit, bg rate

struct Background {
  std::vector<double> dens;
  double median = 0;
  double at(double y) const {
    const int i = std::clamp(static_cast<int>(std::floor(y / kBinLog2)), 0, kNumBins - 1);
    return dens[i];
  }
};

Background make_background(const std::vector<float>& log2v) {
  Background bg;
  std::vector<double> cnt(kNumBins, 0.0);
  for (float v : log2v) cnt[std::clamp(static_cast<int>(std::floor(v / kBinLog2)), 0, kNumBins - 1)] += 1;
  const double total = std::max(1.0, static_cast<double>(log2v.size()));
  bg.dens.assign(kNumBins, 0.0);
  double ks = 0;
  for (int d = -6; d <= 6; ++d) ks += std::exp(-0.5 * (d / 2.0) * (d / 2.0));
  for (int i = 0; i < kNumBins; ++i) {
    double sm = 0;
    for (int d = -6; d <= 6; ++d) {
      const int j = i + d;
      if (j >= 0 && j < kNumBins) sm += std::exp(-0.5 * (d / 2.0) * (d / 2.0)) * cnt[j];
    }
    bg.dens[i] = std::max(kDensityFloor, sm / ks / total / kBinLog2);
  }
  if (!log2v.empty()) {
    std::vector<float> s = log2v;
    std::nth_element(s.begin(), s.begin() + s.size() / 2, s.end());
    bg.median = s[s.size() / 2];
  }
  return bg;
}

// Maximises terms(a) over the abundance grid: coarse pass every kCoarse steps, then the neighbourhood.
template <class Fn>
void profile_max(const std::vector<Frag>& fr, const Curve& cv, Fn&& terms, double& best, double& hits, double& miss) {
  const double lo = cv.limit - kAbBelow;
  double hi = cv.limit + kAbBelow;
  for (const auto& f : fr) if (f.seen) hi = std::max(hi, f.y - f.rel);
  hi += kAbAbove;
  const int n = static_cast<int>(std::ceil((hi - lo) / kAbStep)) + 1;
  best = -1e300; hits = 0; miss = 0;
  int bi = 0;
  for (int i = 0; i < n; i += kCoarse) {
    double h, m; const double t = terms(lo + i * kAbStep, h, m);
    if (t > best) { best = t; bi = i; hits = h; miss = m; }
  }
  for (int i = std::max(0, bi - kCoarse + 1); i < std::min(n, bi + kCoarse); ++i) {
    double h, m; const double t = terms(lo + i * kAbStep, h, m);
    if (t > best) { best = t; hits = h; miss = m; }
  }
}

double signal_loglik(const std::vector<Frag>& fr, const Curve& cv) {
  const double tot = std::hypot(cv.scatter, cv.width);
  auto terms = [&](double a, double& h, double& m) {
    double ll = 0;
    for (const auto& f : fr) {
      const double mu = a + f.rel;
      if (f.seen) {
        const double z = (f.y - mu) / cv.scatter;
        ll += -0.5 * z * z - std::log(cv.scatter) - kLnSqrt2Pi + ln_ndtr((f.y - cv.limit) / cv.width);
      } else {
        ll += ln_ndtr(-(mu - cv.limit) / tot);
      }
    }
    h = m = 0;
    return ll;
  };
  double best, h, m;
  profile_max(fr, cv, terms, best, h, m);
  return best;
}

Curve fit_curve(const std::vector<std::vector<Frag>>& set, const Background& bg) {
  Curve def{bg.median - 1.0, 1.5, 1.0};
  int64_t hits = 0;
  for (const auto& v : set) for (const auto& f : v) hits += f.seen;
  if (hits < kMinFitHits) return def;
  auto total = [&](const Curve& cv) {
    double s = 0;
#pragma omp parallel for reduction(+ : s) schedule(dynamic, 64)
    for (int64_t i = 0; i < static_cast<int64_t>(set.size()); ++i) s += signal_loglik(set[i], cv);
    return s;
  };
  Curve cv = def;
  const double widths[6] = {0.5, 1.0, 1.5, 2.0, 2.5, 3.0}, scatters[6] = {0.6, 0.8, 1.0, 1.25, 1.5, 2.0};
  for (int round = 0; round < 3; ++round) {
    double bs = -1e300; Curve bc = cv;
    for (int i = 0; i <= 24; ++i) { Curve t = cv; t.limit = def.limit - 3.0 + 0.25 * i; const double s = total(t); if (s > bs) { bs = s; bc = t; } }
    cv = bc; bs = -1e300;
    for (double w : widths) { Curve t = cv; t.width = w; const double s = total(t); if (s > bs) { bs = s; bc = t; } }
    cv = bc; bs = -1e300;
    for (double sc : scatters) { Curve t = cv; t.scatter = sc; const double s = total(t); if (s > bs) { bs = s; bc = t; } }
    cv = bc;
  }
  return cv;
}

}  // namespace

void detection_features(const RunIndex& run, const Queries& q, const Candidates& c, const ScoringParams& p,
                        Scores& out) {
  auto T0 = std::chrono::steady_clock::now();
  const int64_t n = out.n;
  const int TF = p.top_f;
  const double tol = p.ppm * 1e-6, off = p.ppm_offset * 1e-6;
  const int D = 2 * kFlankMax + 1;
  const int64_t stride = std::max<int64_t>(1, n / kBackgroundSample);
  // per candidate x fragment: apex intensity, flank hits; per candidate: number of flank scans
  std::vector<float> apex(static_cast<size_t>(n) * TF, 0.f);
  std::vector<uint8_t> fh(static_cast<size_t>(n) * TF, 0), nflank(n, 0);
  std::vector<uint64_t> peaks;  // (window << 32 | peak index) per claimed apex peak, all candidates
  std::vector<int64_t> peak_off(n + 1, 0);
  std::vector<float> bg_log2;
  // window MS2 signal per cycle
  std::vector<std::vector<double>> tic(run.n_windows, std::vector<double>(run.n_cycles, 0.0));
  for (int w = 0; w < run.n_windows; ++w)
    for (size_t i = 0; i < run.cycle[w].size(); ++i) tic[w][run.cycle[w][i]] += run.intensity[w][i];
  std::vector<float> share(n, 0.f);
  double b_hits = 0, b_scans = 0;
  {
    std::vector<std::vector<uint64_t>> pk_local(n);
#pragma omp parallel
    {
      std::vector<float> x(D);
      std::vector<float> loc_bg;
      double lh = 0, ls = 0;
#pragma omp for schedule(dynamic, 256) nowait
      for (int64_t k = 0; k < n; ++k) {
        const int64_t i = c.query[k];
        const int w = q.window[i];
        if (w < 0) continue;
        const int64_t fs = q.frag_start[i];
        const int F = static_cast<int>(std::min<int64_t>(TF, q.frag_stop[i] - fs));
        const int a0 = c.apex[k] - kFlankMax;
        int scans = 0;
        for (int t = 0; t < D; ++t) {
          const int cyc = a0 + t, d = std::abs(t - kFlankMax);
          if (cyc >= 0 && cyc < run.n_cycles && d >= kFlankMin) ++scans;
        }
        nflank[k] = static_cast<uint8_t>(scans);
        const bool sample = (k % stride) == 0;
        double apex_sum = 0;
        auto& pk = pk_local[k];
        for (int f = 0; f < F; ++f) {
          std::fill(x.begin(), x.end(), 0.f);
          const double mz = q.frag_mz[fs + f], mzc = mz * (1.0 + off);
          run.xic(w, mzc * (1 - tol), mzc * (1 + tol), a0, a0 + D, x.data());
          apex[k * TF + f] = x[kFlankMax];
          apex_sum += x[kFlankMax];
          int h = 0;
          for (int t = 0; t < D; ++t) {
            const int cyc = a0 + t, d = std::abs(t - kFlankMax);
            if (cyc < 0 || cyc >= run.n_cycles || d < kFlankMin) continue;
            if (x[t] > 0) {
              ++h;
              if (sample) loc_bg.push_back(static_cast<float>(std::log2(x[t])));
            }
          }
          fh[k * TF + f] = static_cast<uint8_t>(h);
          if (sample) { lh += h; ls += scans; }
          if (x[kFlankMax] > 0) {
            const int64_t pi = run.closest_peak(w, mzc * (1 - tol), mzc * (1 + tol), c.apex[k], mzc);
            if (pi >= 0) pk.push_back((static_cast<uint64_t>(w) << 32) | static_cast<uint64_t>(pi));
          }
        }
        std::sort(pk.begin(), pk.end());
        pk.erase(std::unique(pk.begin(), pk.end()), pk.end());
        const int ac = c.apex[k];
        const double tw = (ac >= 0 && ac < run.n_cycles) ? tic[w][ac] : 0.0;
        share[k] = tw > 0 ? static_cast<float>(std::min(1.0, apex_sum / tw)) : 0.f;
      }
#pragma omp critical
      {
        bg_log2.insert(bg_log2.end(), loc_bg.begin(), loc_bg.end());
        b_hits += lh; b_scans += ls;
      }
    }
    for (int64_t k = 0; k < n; ++k) peak_off[k + 1] = peak_off[k] + static_cast<int64_t>(pk_local[k].size());
    peaks.resize(peak_off[n]);
    for (int64_t k = 0; k < n; ++k) std::copy(pk_local[k].begin(), pk_local[k].end(), peaks.begin() + peak_off[k]);
  }
  const bool tim = std::getenv("FASTDIA_TIMING") != nullptr;
  auto lap = [&](const char* what) {
    if (!tim) return;
    const auto t = std::chrono::steady_clock::now();
    std::fprintf(stderr, "    det %s %.1f s\n", what, std::chrono::duration<double>(t - T0).count());
    T0 = t;
  };
  lap("extract");
  const double b0 = b_scans > 0 ? b_hits / b_scans : 0.05;
  const Background bg = make_background(bg_log2);

  auto frags_of = [&](int64_t k, std::vector<Frag>& fr) {
    fr.clear();
    const int64_t i = c.query[k];
    const int64_t fs = q.frag_start[i];
    const int F = static_cast<int>(std::min<int64_t>(TF, q.frag_stop[i] - fs));
    double top = 0;
    for (int f = 0; f < F; ++f) top = std::max(top, static_cast<double>(q.frag_int[fs + f]));
    if (top <= 0 || q.window[i] < 0) return;
    for (int f = 0; f < F; ++f) {
      if (q.frag_int[fs + f] <= 0) continue;
      const float v = apex[k * TF + f];
      const double b = std::clamp((fh[k * TF + f] + kPriorWeight * b0) / (nflank[k] + kPriorWeight), kMinP, 1 - kMinP);
      fr.push_back(Frag{std::log2(q.frag_int[fs + f] / top), v > 0 ? std::log2(static_cast<double>(v)) : 0.0, v > 0, b});
    }
  };

  // curve fitted on the candidates with the highest selection score
  std::vector<int64_t> ord(n);
  for (int64_t k = 0; k < n; ++k) ord[k] = k;
  const int64_t nfit = std::min<int64_t>(kFitCandidates, n);
  std::partial_sort(ord.begin(), ord.begin() + nfit, ord.end(), [&](int64_t a, int64_t b) { return c.score[a] > c.score[b]; });
  std::vector<std::vector<Frag>> fitset(nfit);
  for (int64_t j = 0; j < nfit; ++j) frags_of(ord[j], fitset[j]);
  const Curve cv = fit_curve(fitset, bg);
  lap("fit");
  if (std::getenv("FASTDIA_TIMING"))
    std::fprintf(stderr, "  detection curve: limit %.2f width %.2f scatter %.2f (bg median %.2f, b0 %.3f)\n", cv.limit,
                 cv.width, cv.scatter, bg.median, b0);

  // claim counts per peak
  std::vector<uint64_t> sorted_peaks = peaks;
  std::sort(sorted_peaks.begin(), sorted_peaks.end());
  auto claims = [&](uint64_t key) {
    auto r = std::equal_range(sorted_peaks.begin(), sorted_peaks.end(), key);
    return static_cast<double>(r.second - r.first);
  };
  // window share buckets: (window, apex cycle) -> sorted shares, sum, sum of squares
  const int NC = run.n_cycles;
  auto bucket = [&](int w, int cyc) { return static_cast<int64_t>(w) * NC + cyc; };
  const int64_t NBk = static_cast<int64_t>(run.n_windows) * NC;
  std::vector<int64_t> boff(NBk + 1, 0);
  for (int64_t k = 0; k < n; ++k) {
    const int w = q.window[c.query[k]], ac = c.apex[k];
    if (w >= 0 && ac >= 0 && ac < NC) ++boff[bucket(w, ac) + 1];
  }
  for (int64_t b = 0; b < NBk; ++b) boff[b + 1] += boff[b];
  std::vector<float> bshare(boff[NBk]);
  {
    std::vector<int64_t> fill(boff.begin(), boff.end() - 1);
    for (int64_t k = 0; k < n; ++k) {
      const int w = q.window[c.query[k]], ac = c.apex[k];
      if (w >= 0 && ac >= 0 && ac < NC) bshare[fill[bucket(w, ac)]++] = share[k];
    }
  }
  std::vector<double> bsum(NBk, 0.0), bsq(NBk, 0.0);
#pragma omp parallel for schedule(dynamic, 1024)
  for (int64_t b = 0; b < NBk; ++b) {
    std::sort(bshare.begin() + boff[b], bshare.begin() + boff[b + 1]);
    for (int64_t j = boff[b]; j < boff[b + 1]; ++j) { bsum[b] += bshare[j]; bsq[b] += static_cast<double>(bshare[j]) * bshare[j]; }
  }

  lap("buckets");
  const Tables& tb = tables();
  const double inv_sc = 1.0 / cv.scatter, inv_tot = 1.0 / std::hypot(cv.scatter, cv.width), ln_min_p = std::log(kMinP);
#pragma omp parallel
  {
    std::vector<Frag> fr;
    std::vector<double> hoff;
#pragma omp for schedule(dynamic, 256)
    for (int64_t k = 0; k < n; ++k) {
      float* feat = &out.features[k * kNumFeatures];
      feat[kWinShareRank] = 0.5f;
      const int w = q.window[c.query[k]], ac = c.apex[k];
      if (w < 0 || ac < 0 || ac >= NC) continue;
      // 1. seen/missed likelihood
      frags_of(k, fr);
      bool any_seen = false;
      for (const auto& f : fr) any_seen |= f.seen;
      if (!fr.empty() && !any_seen) {
        // no fragment at the apex: hits = 0, and the misses are cheapest at the lowest abundance
        double m = 0;
        for (const auto& f : fr) m += std::max(tb.ln_phi(-(cv.limit - kAbBelow + f.rel - cv.limit) * inv_tot), ln_min_p);
        feat[kDetFaintMiss] = static_cast<float>(m);
      } else if (!fr.empty()) {
        hoff.assign(fr.size(), 0.0);
        for (size_t a = 0; a < fr.size(); ++a)
          if (fr[a].seen)
            hoff[a] = std::log((1 - fr[a].b) / (fr[a].b * bg.at(fr[a].y))) + tb.ln_phi((fr[a].y - cv.limit) / cv.width) -
                      std::log(cv.scatter) - kLnSqrt2Pi;
        auto terms = [&](double ab, double& h, double& m) {
          h = 0; m = 0;
          for (size_t a = 0; a < fr.size(); ++a) {
            const double mu = ab + fr[a].rel;
            if (fr[a].seen) {
              const double z = (fr[a].y - mu) * inv_sc;
              h += tb.softplus(hoff[a] - 0.5 * z * z);
            } else {
              m += std::max(tb.ln_phi(-(mu - cv.limit) * inv_tot), ln_min_p);
            }
          }
          return h + m;
        };
        double best, h, m;
        profile_max(fr, cv, terms, best, h, m);
        feat[kDetFaintHits] = static_cast<float>(h);
        feat[kDetFaintMiss] = static_cast<float>(m);
      }
      // 2. claim rarity and scan crowding
      double cr = 0;
      for (int64_t j = peak_off[k]; j < peak_off[k + 1]; ++j) cr += 1.0 / claims(peaks[j]);
      feat[kClaimRarity] = static_cast<float>(cr);
      const int64_t b = bucket(w, ac);
      feat[kScanLogCands] = static_cast<float>(std::log10(static_cast<double>(std::max<int64_t>(1, boff[b + 1] - boff[b]))));
      // 3. window share vs candidates of the same window within kShareRadius apex cycles (leave one out)
      const float s = share[k];
      feat[kWinShare] = s;
      double below = 0, equal = 0, cnt = 0, sum = 0, sq = 0;
      for (int cc = std::max(0, ac - kShareRadius); cc <= std::min(NC - 1, ac + kShareRadius); ++cc) {
        const int64_t bb = bucket(w, cc);
        auto lo = std::lower_bound(bshare.begin() + boff[bb], bshare.begin() + boff[bb + 1], s);
        auto hi = std::upper_bound(lo, bshare.begin() + boff[bb + 1], s);
        below += lo - (bshare.begin() + boff[bb]);
        equal += hi - lo;
        cnt += boff[bb + 1] - boff[bb];
        sum += bsum[bb]; sq += bsq[bb];
      }
      equal -= 1; cnt -= 1; sum -= s; sq -= static_cast<double>(s) * s;  // leave this candidate out
      if (cnt > 0) feat[kWinShareRank] = static_cast<float>((below + 0.5 * equal) / cnt);
      if (cnt >= 2) {
        const double mean = sum / cnt, var = std::max(0.0, sq / cnt - mean * mean);
        const double sd = std::sqrt(var);
        feat[kWinShareZ] = sd > 1e-6 ? static_cast<float>((s - mean) / sd) : 0.f;
      }
    }
  }
  lap("score");
}

}  // namespace fastdia
