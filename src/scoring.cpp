#include "fastdia/scoring.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>

namespace fastdia {

const char* feature_name(int f) {
  static const char* names[kNumFeatures] = {
      "selection_score", "corr_mean", "corr_count", "spectral_angle", "log_area", "mass_err_abs",
      "mass_err_signed", "rt_err", "matched", "frac_lib_matched", "apex_ratio", "hyperscore",
      "ms1_log_int", "ms1_ppm_abs", "ms1_ppm_signed", "ms1_iso_dev", "ms1_corr01", "ms1_ref_corr", "ms1_shape",
      "ms1_corr02", "ms1_apex_lag", "frag_apex_lag", "sharpness", "fwhm",
      "apex_surprise", "apex_surprise_w", "x_corr_delta", "x_matched_delta", "x_angle_delta",
      "x_surprise_delta", "x_rank", "dec_neigh", "dec_share", "dec_cos", "dec_resid", "prot_evidence", "dc_corr", "dc_count", "dc_matched", "dc_angle",
      "det_faint_hits", "det_faint_miss", "claim_rarity", "scan_log_cands", "win_share", "win_share_rank", "win_share_z", "prot_abund_dev", "prot_graded", "claimed_sig", "mf_ms2", "mf_ms1", "mf_total", "mf_coherence", "mf_ratio", "ladder_pairs", "ladder_frac", "ladder_run", "core_corr_mean", "core_corr_count", "mass_err_med", "mass_err_lib", "joint_count"};
  return (f >= 0 && f < kNumFeatures) ? names[f] : "?";
}

bool is_classifier_feature(int f) {
  // kDc* exist only for the peaks stage 2 rescores; stage 2 adds them itself
  static const bool pexp = [] { const char* e = std::getenv("FASTDIA_PROT_EXPECT"); return e && std::atoi(e) != 0; }();
  if ((f == kProtAbundDev || f == kProtGraded) && !pexp) return false;
  static const bool clm = [] { const char* e = std::getenv("FASTDIA_CLAIMED"); return e && std::atoi(e) != 0; }();
  if (f == kClaimedSig && !clm) return false;
  static const bool mf = [] { const char* e = std::getenv("FASTDIA_MATCHED"); return e && std::atoi(e) != 0; }();
  if (f >= kMfMs2 && f <= kMfRatio && !mf) return false;
  static const bool lad = [] { const char* e = std::getenv("FASTDIA_LADDER"); return e && std::atoi(e) != 0; }();
  if (f >= kLadderPairs && f <= kLadderRun && !lad) return false;
  static const bool core = [] { const char* e = std::getenv("FASTDIA_CORE"); return e && std::atoi(e) != 0; }();
  if (f >= kCoreCorrMean && f <= kJointCount && !core) return false;
  return f != kMassErrSigned && f != kMs1PpmSigned && f != kDcCorr && f != kDcCount && f != kDcMatched &&
         f != kDcAngle;
}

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

namespace {

// Non-negative least squares by cyclic coordinate descent on the normal equations (few columns).
void nnls(const std::vector<double>& A, const std::vector<double>& y, int rows, int cols, std::vector<double>& beta) {
  double G[8 * 8] = {}, h[8] = {};  // cols <= 8 (1 + at most 4 neighbours)
  for (int a = 0; a < cols; ++a) {
    for (int r = 0; r < rows; ++r) h[a] += A[r * cols + a] * y[r];
    for (int b = 0; b <= a; ++b) {
      double v = 0;
      for (int r = 0; r < rows; ++r) v += A[r * cols + a] * A[r * cols + b];
      G[a * cols + b] = G[b * cols + a] = v;
    }
  }
  beta.assign(cols, 0.0);
  double yy = 0;
  for (int r = 0; r < rows; ++r) yy += y[r] * y[r];
  const double stop = 1e-4 * std::sqrt(yy);  // relative: intensities span orders of magnitude
  if (cols == 1) { if (G[0] > 0) beta[0] = std::max(0.0, h[0] / G[0]); return; }
  for (int it = 0; it < 100; ++it) {
    double change = 0;
    for (int a = 0; a < cols; ++a) {
      if (G[a * cols + a] <= 0) continue;
      double g = h[a];
      for (int b = 0; b < cols; ++b)
        if (b != a) g -= G[a * cols + b] * beta[b];
      const double nb = std::max(0.0, g / G[a * cols + a]);
      change = std::max(change, std::abs(nb - beta[a]) * std::sqrt(G[a * cols + a]));
      beta[a] = nb;
    }
    if (change <= stop) break;
  }
}

}  // namespace

// Local deconvolution of overlapping precursors. Idea from CHIMERYS (Frejno et al., Nat Methods 2025:
// chimeric spectra as a non-negative sum of predicted spectra), applied only to each candidate and the
// few co-eluting best candidates that share its fragments. See docs/scores.md.
void deconvolve_candidates(const RunIndex& run, const Queries& q, const Candidates& c, const ScoringParams& p,
                           Scores& out) {
  const int64_t n = out.n;
  const double tol = p.ppm * 1e-6, off = p.ppm_offset * 1e-6;
  const int TF = 6;  // fragments indexed per candidate
  // Index of the best candidate of every precursor by (window, fragment bin), each list sorted by
  // apex: CSR offsets, so a lookup is one offset read plus a short scan over nearby apexes.
  struct Entry { int32_t apex; int32_t cand; int32_t query; };
  const int64_t NB = run.n_bins, NW = run.n_windows;
  auto slot = [&](int w, int64_t b) { return static_cast<size_t>(w * NB + b); };
  const auto ti = std::chrono::steady_clock::now();
  std::vector<uint32_t> off_idx(static_cast<size_t>(NW * NB + 1), 0);
  auto for_each_entry = [&](auto&& fn) {
    for (int64_t k = 0; k < n; ++k) {
      if (c.rank[k] != 0) continue;
      const int64_t i = c.query[k];
      if (q.window[i] < 0) continue;
      const int64_t fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(TF, q.frag_stop[i] - fs));
      for (int f = 0; f < F; ++f) {
        const int64_t bb = run.bin_of(q.frag_mz[fs + f]);
        if (bb >= 0 && bb < NB) fn(slot(q.window[i], bb), k);
      }
    }
  };
  for_each_entry([&](size_t sl, int64_t) { ++off_idx[sl + 1]; });
  for (size_t z = 1; z < off_idx.size(); ++z) off_idx[z] += off_idx[z - 1];
  std::vector<Entry> idx(off_idx.back());
  {
    std::vector<uint32_t> fill(off_idx.begin(), off_idx.end() - 1);
    for_each_entry([&](size_t sl, int64_t k) { idx[fill[sl]++] = Entry{c.apex[k], static_cast<int32_t>(k), static_cast<int32_t>(c.query[k])}; });
  }
#pragma omp parallel for schedule(dynamic, 4096)
  for (int64_t z = 0; z < static_cast<int64_t>(off_idx.size()) - 1; ++z)
    if (off_idx[z + 1] - off_idx[z] > 1)
      std::sort(idx.begin() + off_idx[z], idx.begin() + off_idx[z + 1],
                [](const Entry& x, const Entry& y) { return x.apex < y.apex || (x.apex == y.apex && x.cand < y.cand); });
  if (std::getenv("FASTDIA_TIMING")) std::fprintf(stderr, "  deconvolution index %.1f s, %zu entries\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - ti).count(), idx.size());
  const int nb_frags = TF;  // neighbours enter the fit with their top fragments only (top 12: more IDs, gene FDP 1.2%)
  long long st_hits = 0, st_neigh = 0, st_rows = 0, st_xic = 0;
#pragma omp parallel reduction(+ : st_hits, st_neigh, st_rows, st_xic)
  {
    std::vector<std::pair<int32_t, int>> cnt;
    std::vector<int32_t> hitv, tab_key, tab_cnt;
    std::vector<std::vector<std::pair<int, double>>> cols;
    std::vector<int64_t> neigh;
    std::vector<double> ch_mz, y, A, beta;
    std::vector<int> own;   // channel of each of this candidate's fragments
    std::vector<float> buf(3);
#pragma omp for schedule(dynamic, 256)
    for (int64_t k = 0; k < n; ++k) {
      const int64_t i = c.query[k];
      float* feat = &out.features[k * kNumFeatures];
      feat[kDecShare] = 1.f; feat[kDecCos] = 0.f; feat[kDecResid] = 1.f;
      if (q.window[i] < 0) continue;
      const int64_t fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(p.top_f, q.frag_stop[i] - fs));
      if (F <= 0) continue;
      // neighbours sharing >= 2 of our top fragments
      cnt.clear();
      hitv.clear();
      for (int f = 0; f < std::min(F, TF); ++f) {
        const int64_t b = run.bin_of(q.frag_mz[fs + f]);
        for (int64_t d = -1; d <= 1; ++d) {
          if (b + d < 0 || b + d >= NB) continue;
          const size_t sl = slot(q.window[i], b + d);
          auto lo = std::lower_bound(idx.begin() + off_idx[sl], idx.begin() + off_idx[sl + 1], c.apex[k] - 2,
                                     [](const Entry& x, int a) { return x.apex < a; });
          for (auto e = idx.begin() + off_idx[sl + 1]; lo != e && lo->apex <= c.apex[k] + 2; ++lo)
            if (lo->query != i) hitv.push_back(lo->cand);
        }
      }
      st_hits += static_cast<long long>(hitv.size());
      // count hits per candidate in a small open-addressing table (sorting ~100 hits per candidate
      // cost more than the lookups); keep those hit by >= 2 fragments
      {
        size_t cap = 64;
        while (cap < 2 * hitv.size()) cap <<= 1;
        if (tab_key.size() < cap) { tab_key.resize(cap); tab_cnt.resize(cap); }
        std::fill(tab_key.begin(), tab_key.begin() + cap, -1);
        for (const int32_t h : hitv) {
          size_t z = (static_cast<uint32_t>(h) * 2654435761u) & (cap - 1);
          while (tab_key[z] != -1 && tab_key[z] != h) z = (z + 1) & (cap - 1);
          if (tab_key[z] == -1) { tab_key[z] = h; tab_cnt[z] = 0; }
          if (++tab_cnt[z] == 2) cnt.push_back({h, 0});
        }
        for (auto& e : cnt) {
          size_t z = (static_cast<uint32_t>(e.first) * 2654435761u) & (cap - 1);
          while (tab_key[z] != e.first) z = (z + 1) & (cap - 1);
          e.second = tab_cnt[z];
        }
      }
      neigh.clear();
      std::sort(cnt.begin(), cnt.end(), [](auto& a, auto& b) { return a.second > b.second || (a.second == b.second && a.first < b.first); });
      for (auto& e : cnt) if (e.second >= 2 && neigh.size() < 4) neigh.push_back(e.first);
      feat[kDecNeigh] = static_cast<float>(neigh.size());
      st_neigh += static_cast<long long>(neigh.size());
      // channels: union of fragment m/z of this candidate and the neighbours
      ch_mz.clear();
      auto channel = [&](double mz) {
        for (size_t a = 0; a < ch_mz.size(); ++a)
          if (std::abs(ch_mz[a] - mz) <= mz * tol) return static_cast<int>(a);
        ch_mz.push_back(mz);
        return static_cast<int>(ch_mz.size() - 1);
      };
      own.assign(F, 0);
      for (int f = 0; f < F; ++f) own[f] = channel(q.frag_mz[fs + f]);
      cols.resize(std::max(cols.size(), 1 + neigh.size()));
      for (size_t z = 0; z <= neigh.size(); ++z) cols[z].clear();
      for (int f = 0; f < F; ++f) cols[0].push_back({own[f], q.frag_int[fs + f]});
      for (size_t nb = 0; nb < neigh.size(); ++nb) {
        const int64_t j = c.query[neigh[nb]];
        const int64_t gs = q.frag_start[j];
        const int G = static_cast<int>(std::min<int64_t>(nb_frags, q.frag_stop[j] - gs));
        for (int g = 0; g < G; ++g) cols[1 + nb].push_back({channel(q.frag_mz[gs + g]), q.frag_int[gs + g]});
      }
      const int R = static_cast<int>(ch_mz.size()), C = static_cast<int>(1 + neigh.size());
      y.assign(R, -1.0);
      for (int f = 0; f < F; ++f)
        if (y[own[f]] < 0) y[own[f]] = out.apex3[k * p.top_f + f];
      for (int r = 0; r < R; ++r) {
        if (y[r] >= 0) continue;
        ++st_xic;
        std::fill(buf.begin(), buf.end(), 0.f);
        const double mzc = ch_mz[r] * (1.0 + off);
        run.xic(q.window[i], mzc * (1 - tol), mzc * (1 + tol), c.apex[k] - 1, c.apex[k] + 2, buf.data());
        y[r] = buf[0] + buf[1] + buf[2];
      }
      st_rows += R;
      A.assign(static_cast<size_t>(R) * C, 0.0);
      for (int col = 0; col < C; ++col)
        for (auto& [r, v] : cols[col]) A[r * C + col] += v;
      nnls(A, y, R, C, beta);
      double yy = 0, rr = 0;
      for (int r = 0; r < R; ++r) {
        double fit = 0;
        for (int col = 0; col < C; ++col) fit += A[r * C + col] * beta[col];
        yy += y[r] * y[r]; rr += (y[r] - fit) * (y[r] - fit);
      }
      double obs_own = 0, fit_own = 0, d = 0, l2 = 0, o2 = 0;
      for (int f = 0; f < F; ++f) {
        const int r = own[f];
        double others = 0;
        for (int col = 1; col < C; ++col) others += A[r * C + col] * beta[col];
        const double rest = std::max(0.0, y[r] - others);
        obs_own += y[r];
        fit_own += A[r * C + 0] * beta[0];
        const double li = q.frag_int[fs + f];
        d += std::sqrt(li * rest); l2 += li; o2 += rest;
      }
      feat[kDecShare] = static_cast<float>(obs_own > 0 ? std::min(1.0, fit_own / obs_own) : 0.0);
      feat[kDecCos] = static_cast<float>((l2 > 0 && o2 > 0) ? d / std::sqrt(l2 * o2) : 0.0);
      feat[kDecResid] = static_cast<float>(yy > 0 ? std::sqrt(rr / yy) : 1.0);
    }
  }
  if (std::getenv("FASTDIA_TIMING"))
    std::fprintf(stderr, "  deconvolution: %lld cands, hits %.1f, neigh %.2f, rows %.1f, xic %.1f per cand\n", (long long)n,
                 double(st_hits) / n, double(st_neigh) / n, double(st_rows) / n, double(st_xic) / n);
}

void deconvolve_profiles(const RunIndex& run, const Queries& q, const Candidates& c, const ScoringParams& p,
                         const std::vector<int64_t>& cands, Scores& out) {
  const int64_t n = out.n;
  const double tol = p.ppm * 1e-6, off = p.ppm_offset * 1e-6;
  const int TF = 6, H = p.half_width, W = 2 * H + 1;
  struct Entry { int32_t apex; int32_t cand; int32_t query; };
  const int64_t NB = run.n_bins, NW = run.n_windows;
  auto slot = [&](int w, int64_t b) { return static_cast<size_t>(w * NB + b); };
  std::vector<uint32_t> off_idx(static_cast<size_t>(NW * NB + 1), 0);
  auto for_each_entry = [&](auto&& fn) {
    for (int64_t k = 0; k < n; ++k) {
      if (c.rank[k] != 0) continue;
      const int64_t i = c.query[k];
      if (q.window[i] < 0) continue;
      const int64_t fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(TF, q.frag_stop[i] - fs));
      for (int f = 0; f < F; ++f) {
        const int64_t bb = run.bin_of(q.frag_mz[fs + f]);
        if (bb >= 0 && bb < NB) fn(slot(q.window[i], bb), k);
      }
    }
  };
  for_each_entry([&](size_t sl, int64_t) { ++off_idx[sl + 1]; });
  for (size_t z = 1; z < off_idx.size(); ++z) off_idx[z] += off_idx[z - 1];
  std::vector<Entry> idx(off_idx.back());
  {
    std::vector<uint32_t> fill(off_idx.begin(), off_idx.end() - 1);
    for_each_entry([&](size_t sl, int64_t k) { idx[fill[sl]++] = Entry{c.apex[k], static_cast<int32_t>(k), static_cast<int32_t>(c.query[k])}; });
  }
#pragma omp parallel for schedule(dynamic, 4096)
  for (int64_t z = 0; z < static_cast<int64_t>(off_idx.size()) - 1; ++z)
    if (off_idx[z + 1] - off_idx[z] > 1)
      std::sort(idx.begin() + off_idx[z], idx.begin() + off_idx[z + 1],
                [](const Entry& x, const Entry& y) { return x.apex < y.apex || (x.apex == y.apex && x.cand < y.cand); });
#pragma omp parallel
  {
    std::vector<int32_t> hitv, tab_key, tab_cnt;
    std::vector<std::pair<int32_t, int>> cnt;
    std::vector<int64_t> neigh;
    std::vector<double> ch_mz, A, y, beta, clean, tot;
    std::vector<float> Y;
    std::vector<int> own;
    std::vector<std::vector<std::pair<int, double>>> cols;
#pragma omp for schedule(dynamic, 64)
    for (int64_t z = 0; z < static_cast<int64_t>(cands.size()); ++z) {
      const int64_t k = cands[z];
      const int64_t i = c.query[k];
      float* feat = &out.features[k * kNumFeatures];
      feat[kDcCorr] = feat[kCorrMean]; feat[kDcCount] = feat[kCorrCount];
      feat[kDcMatched] = feat[kMatched]; feat[kDcAngle] = feat[kSpectralAngle];
      if (q.window[i] < 0) continue;
      const int64_t fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(p.top_f, q.frag_stop[i] - fs));
      if (F <= 0) continue;
      hitv.clear(); cnt.clear(); neigh.clear();
      for (int f = 0; f < std::min(F, TF); ++f) {
        const int64_t b = run.bin_of(q.frag_mz[fs + f]);
        for (int64_t d = -1; d <= 1; ++d) {
          if (b + d < 0 || b + d >= NB) continue;
          const size_t sl = slot(q.window[i], b + d);
          auto lo = std::lower_bound(idx.begin() + off_idx[sl], idx.begin() + off_idx[sl + 1], c.apex[k] - 2,
                                     [](const Entry& x, int a) { return x.apex < a; });
          for (auto e = idx.begin() + off_idx[sl + 1]; lo != e && lo->apex <= c.apex[k] + 2; ++lo)
            if (lo->query != i) hitv.push_back(lo->cand);
        }
      }
      std::sort(hitv.begin(), hitv.end());
      for (size_t a = 0; a < hitv.size();) {
        size_t e = a;
        while (e < hitv.size() && hitv[e] == hitv[a]) ++e;
        if (e - a >= 2) cnt.push_back({hitv[a], static_cast<int>(e - a)});
        a = e;
      }
      std::sort(cnt.begin(), cnt.end(), [](auto& a, auto& b) { return a.second > b.second || (a.second == b.second && a.first < b.first); });
      for (auto& e : cnt) if (neigh.size() < 4) neigh.push_back(e.first);
      if (neigh.empty()) continue;  // nothing to remove: the cleaned scores equal the raw ones
#pragma omp atomic
      ++out.n_deconvolved;
      ch_mz.clear();
      auto channel = [&](double mz) {
        for (size_t a = 0; a < ch_mz.size(); ++a)
          if (std::abs(ch_mz[a] - mz) <= mz * tol) return static_cast<int>(a);
        ch_mz.push_back(mz);
        return static_cast<int>(ch_mz.size() - 1);
      };
      own.assign(F, 0);
      for (int f = 0; f < F; ++f) own[f] = channel(q.frag_mz[fs + f]);
      cols.resize(std::max(cols.size(), 1 + neigh.size()));
      for (size_t a = 0; a <= neigh.size(); ++a) cols[a].clear();
      for (int f = 0; f < F; ++f) cols[0].push_back({own[f], q.frag_int[fs + f]});
      for (size_t nb = 0; nb < neigh.size(); ++nb) {
        const int64_t j = c.query[neigh[nb]];
        const int64_t gs = q.frag_start[j];
        const int G = static_cast<int>(std::min<int64_t>(TF, q.frag_stop[j] - gs));
        for (int g = 0; g < G; ++g) cols[1 + nb].push_back({channel(q.frag_mz[gs + g]), q.frag_int[gs + g]});
      }
      const int R = static_cast<int>(ch_mz.size()), C = static_cast<int>(1 + neigh.size());
      Y.assign(static_cast<size_t>(R) * W, 0.f);
      const int c0 = c.apex[k] - H;
      for (int r = 0; r < R; ++r) {
        const double mzc = ch_mz[r] * (1.0 + off);
        run.xic(q.window[i], mzc * (1 - tol), mzc * (1 + tol), c0, c0 + W, &Y[static_cast<size_t>(r) * W]);
      }
      A.assign(static_cast<size_t>(R) * C, 0.0);
      for (int col = 0; col < C; ++col)
        for (auto& [r, v] : cols[col]) A[r * C + col] += v;
      clean.assign(static_cast<size_t>(F) * W, 0.0);
      y.resize(R);
      for (int t = 0; t < W; ++t) {
        for (int r = 0; r < R; ++r) y[r] = Y[static_cast<size_t>(r) * W + t];
        nnls(A, y, R, C, beta);
        for (int f = 0; f < F; ++f) {
          double others = 0;
          for (int col = 1; col < C; ++col) others += A[own[f] * C + col] * beta[col];
          clean[static_cast<size_t>(f) * W + t] = std::max(0.0, y[own[f]] - others);
        }
      }
      tot.assign(W, 0.0);
      for (int f = 0; f < F; ++f) for (int t = 0; t < W; ++t) tot[t] += clean[static_cast<size_t>(f) * W + t];
      auto corr = [&](const double* a) {
        double ma = 0, mb = 0;
        for (int t = 0; t < W; ++t) { ma += a[t]; mb += tot[t]; }
        ma /= W; mb /= W;
        double sab = 0, saa = 0, sbb = 0;
        for (int t = 0; t < W; ++t) { sab += (a[t] - ma) * (tot[t] - mb); saa += (a[t] - ma) * (a[t] - ma); sbb += (tot[t] - mb) * (tot[t] - mb); }
        return (saa > 0 && sbb > 0) ? sab / std::sqrt(saa * sbb) : 0.0;
      };
      double rsum = 0, dot = 0, nl = 0, no = 0;
      int rn = 0, rgood = 0, matched = 0;
      for (int f = 0; f < F; ++f) {
        const double* x = &clean[static_cast<size_t>(f) * W];
        const double r = corr(x);
        if (f < 6) { rsum += r; ++rn; }
        if (r > 0.6) ++rgood;
        const float* yr = &Y[static_cast<size_t>(own[f]) * W];
        const double raw3 = yr[H] + (H > 0 ? yr[H - 1] + yr[H + 1] : 0.f);
        const double near = x[H] + (H > 0 ? x[H - 1] + x[H + 1] : 0.0);
        if (near > 0 && near >= 0.1 * raw3) ++matched;
        double area = 0;
        for (int t = 0; t < W; ++t) area += x[t];
        const double a = std::sqrt(static_cast<double>(q.frag_int[fs + f])), b = std::sqrt(area);
        dot += a * b; nl += a * a; no += b * b;
      }
      const double cosv = (nl > 0 && no > 0) ? std::min(1.0, dot / std::sqrt(nl * no)) : 0.0;
      feat[kDcCorr] = static_cast<float>(rn ? rsum / rn : 0.0);
      feat[kDcCount] = static_cast<float>(rgood);
      feat[kDcMatched] = static_cast<float>(matched);
      feat[kDcAngle] = static_cast<float>(1.0 - 2.0 * std::acos(cosv) / 3.14159265358979);
    }
  }
}

Scores score_candidates(const RunIndex& run, const RunIndex* ms1, const Queries& q, const Candidates& c,
                        const ScoringParams& p) {
  Scores out;
  out.n = static_cast<int64_t>(c.query.size());
  out.features.assign(out.n * kNumFeatures, 0.f);
  out.frag_area.assign(out.n * p.top_f, 0.f);
  out.apex3.assign(out.n * p.top_f, 0.f);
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
        out.apex3[k * p.top_f + f] = x[H] + (H > 0 ? x[H - 1] + x[H + 1] : 0.f);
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
  // local deconvolution
  const auto tdc = std::chrono::steady_clock::now();
  if (p.deconvolve) deconvolve_candidates(run, q, c, p, out);
  if (std::getenv("FASTDIA_TIMING")) std::fprintf(stderr, "  deconvolution %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - tdc).count());
  out.apex3.clear();
  out.apex3.shrink_to_fit();

  bool det = p.detection;
  if (const char* e = std::getenv("FASTDIA_DETECTION")) det = det && std::atoi(e) != 0;  // developer aid: 0 = off
  if (det) {
    const auto tdt = std::chrono::steady_clock::now();
    detection_features(run, q, c, p, out);
    if (std::getenv("FASTDIA_TIMING")) std::fprintf(stderr, "  detection features %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - tdt).count());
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

namespace fastdia {

// MS1 + MS2 matched filter (Alex, 2026-12-18). Every channel (top fragments, MS1 M0..M2) is modelled as
// amplitude x expected share x one Gaussian elution profile (sigma 1 cycle, centred at the apex, best of
// shifts -1/0/+1) + its own background. Background mean and variance come from 15 cycles each side; a
// floor of (5% of the candidate's largest point)^2 keeps empty-background channels from dominating. The
// weighted least-squares amplitude gives the matched-filter statistic T = (sum w a s (x-b))^2 / sum w a^2 s^2,
// the Gaussian log-likelihood ratio of "profile present" vs "background only".
void matched_filter_features(const RunIndex& run, const RunIndex* ms1, const Queries& q, const Candidates& c,
                             const ScoringParams& p, Scores& out) {
  const double tol = p.ppm * 1e-6, off = p.ppm_offset * 1e-6;
  const double tol1 = p.ms1_ppm * 1e-6, off1 = p.ms1_ppm_offset * 1e-6;
  const bool use_ms1 = ms1 && ms1->n_cycles > 0 && q.prec_mz && q.charge;
  const int H = p.half_width, W = 2 * H + 1, E = 15, WF = W + 2 * E;
#pragma omp parallel
  {
    std::vector<float> buf;
    std::vector<double> amp, bmean, bvar;
#pragma omp for schedule(dynamic, 256)
    for (int64_t k = 0; k < out.n; ++k) {
      const int64_t i = c.query[k];
      float* feat = &out.features[k * kNumFeatures];
      const int64_t fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(p.top_f, q.frag_stop[i] - fs));
      if (F <= 0) continue;
      const int NC = F + (use_ms1 ? 3 : 0);
      buf.assign(static_cast<size_t>(NC) * WF, 0.f);
      amp.assign(NC, 0.0); bmean.assign(NC, 0.0); bvar.assign(NC, 0.0);
      const int c0 = c.apex[k] - H - E;
      double lsum = 0;
      for (int f = 0; f < F; ++f) {
        const double mzc = q.frag_mz[fs + f] * (1.0 + off);
        run.xic(q.window[i], mzc * (1 - tol), mzc * (1 + tol), c0, c0 + WF, &buf[f * WF]);
        amp[f] = q.frag_int[fs + f]; lsum += amp[f];
      }
      for (int f = 0; f < F; ++f) amp[f] /= (lsum > 0 ? lsum : 1.0);
      if (use_ms1) {
        const int z = std::max<int>(1, q.charge[i]);
        const double mz0 = q.prec_mz[i] * (1.0 + off1), r1 = q.prec_mz[i] * z * 0.000555, r2 = 0.5 * r1 * r1;
        const double tot = 1 + r1 + r2;
        for (int j = 0; j < 3; ++j) {
          const double mz = mz0 + j * kC13 / z;
          ms1->xic(0, mz * (1 - tol1), mz * (1 + tol1), c0, c0 + WF, &buf[(F + j) * WF]);
        }
        amp[F] = 1 / tot; amp[F + 1] = r1 / tot; amp[F + 2] = r2 / tot;
      }
      // background per channel from the flanks
      for (int j = 0; j < NC; ++j) {
        const float* x = &buf[j * WF];
        double s = 0, s2 = 0; int n = 0;
        for (int t = 0; t < WF; ++t) if (t < E || t >= E + W) { s += x[t]; s2 += double(x[t]) * x[t]; ++n; }
        bmean[j] = s / n; bvar[j] = std::max(0.0, s2 / n - bmean[j] * bmean[j]);
      }
      double best_t2 = 0, best_t1 = 0, best_a2 = 0, best_a1 = 0, best_coh = 0, best_tot = -1;
      for (int sh = -1; sh <= 1; ++sh) {
        double prof[64];
        for (int t = 0; t < W; ++t) { const double d = t - H - sh; prof[t] = std::exp(-0.5 * d * d); }
        auto group = [&](int j0, int j1, double& A, double& T, double& coh) {
          double mx = 0;
          for (int j = j0; j < j1; ++j) for (int t = 0; t < W; ++t) mx = std::max(mx, double(buf[j * WF + E + t]));
          const double floor = std::pow(0.05 * mx, 2) + 1.0;
          double num = 0, den = 0, en = 0;
          for (int j = j0; j < j1; ++j) {
            const double w = 1.0 / (bvar[j] + floor);
            for (int t = 0; t < W; ++t) {
              const double y = buf[j * WF + E + t] - bmean[j], m = amp[j] * prof[t];
              num += w * m * y; den += w * m * m; en += w * y * y;
            }
          }
          A = den > 0 ? num / den : 0;
          T = den > 0 ? (num > 0 ? 1 : -1) * num * num / den : 0;
          coh = en > 0 ? std::max(0.0, T) / en : 0;
        };
        double A2, T2, C2, A1 = 0, T1 = 0, C1;
        group(0, F, A2, T2, C2);
        if (use_ms1) group(F, F + 3, A1, T1, C1);
        const double tot = std::max(0.0, T2) + std::max(0.0, T1);
        if (tot > best_tot) { best_tot = tot; best_t2 = T2; best_t1 = T1; best_a2 = A2; best_a1 = A1; best_coh = C2; }
      }
      auto ssqrt = [](double v) { return static_cast<float>(v >= 0 ? std::sqrt(v) : -std::sqrt(-v)); };
      feat[kMfMs2] = ssqrt(best_t2);
      feat[kMfMs1] = ssqrt(best_t1);
      feat[kMfTotal] = static_cast<float>(std::sqrt(std::max(0.0, best_tot)));
      feat[kMfCoherence] = static_cast<float>(best_coh);
      feat[kMfRatio] = static_cast<float>(std::log((std::max(0.0, best_a1) + 1.0) / (std::max(0.0, best_a2) + 1.0)));
    }
  }
}


// Core-window and robust mass features (Alex, 2026-12-19). Peaks are 2-3 scans wide, so correlations
// over apex +-3 pick up interference from neighbouring cycles: these use apex +-2 against the trace of the
// cleanest fragment (highest summed correlation with the others), and mass errors that one bright
// interfering fragment cannot dominate.
void core_features(const RunIndex& run, const Queries& q, const Candidates& c, const ScoringParams& p, Scores& out) {
  const double tol = p.ppm * 1e-6, off = p.ppm_offset * 1e-6;
  const int H = 2, W = 2 * H + 1;
#pragma omp parallel
  {
    std::vector<float> x, acc;
    std::vector<double> ppm, r;
#pragma omp for schedule(dynamic, 256)
    for (int64_t k = 0; k < out.n; ++k) {
      const int64_t i = c.query[k];
      float* feat = &out.features[k * kNumFeatures];
      const int64_t fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(p.top_f, q.frag_stop[i] - fs));
      if (F <= 0) continue;
      x.assign(static_cast<size_t>(F) * W, 0.f); acc.assign(static_cast<size_t>(F) * W, 0.f);
      const int c0 = c.apex[k] - H;
      for (int f = 0; f < F; ++f) {
        const double mzc = q.frag_mz[fs + f] * (1.0 + off);
        run.xic(q.window[i], mzc * (1 - tol), mzc * (1 + tol), c0, c0 + W, &x[f * W], &acc[f * W], mzc);
      }
      // reference = fragment with the highest summed correlation with the others
      int ref = -1; double bestsum = -1e9;
      for (int a = 0; a < F; ++a) {
        double s = 0;
        for (int b = 0; b < F; ++b) if (b != a) s += pearson(&x[a * W], &x[b * W], W);
        if (s > bestsum) { bestsum = s; ref = a; }
      }
      r.assign(F, 0.0);
      for (int f = 0; f < F; ++f) r[f] = (f == ref) ? 1.0 : pearson(&x[f * W], &x[ref * W], W);
      double rs = 0; int rn = 0, good = 0;
      for (int f = 0; f < std::min(F, 6); ++f) if (f != ref) { rs += r[f]; ++rn; }
      // per-fragment ppm at apex +-1
      ppm.clear();
      double lw = 0, lsum = 0; int joint = 0;
      for (int f = 0; f < F; ++f) {
        double in = 0, a = 0;
        for (int t = H - 1; t <= H + 1; ++t) { in += x[f * W + t]; a += acc[f * W + t]; }
        const bool sig = in > 0;
        if (r[f] > 0.6 && sig) ++good;
        if (!sig) continue;
        const double e = std::abs(a / in);
        ppm.push_back(e);
        lw += q.frag_int[fs + f]; lsum += q.frag_int[fs + f] * e;
        if (r[f] > 0.6 && e <= p.ppm / 3.0) ++joint;
      }
      double med = p.ppm;
      if (!ppm.empty()) { std::nth_element(ppm.begin(), ppm.begin() + ppm.size() / 2, ppm.end()); med = ppm[ppm.size() / 2]; }
      feat[kCoreCorrMean] = static_cast<float>(rn ? rs / rn : 0.0);
      feat[kCoreCorrCount] = static_cast<float>(good);
      feat[kMassErrMed] = static_cast<float>(med);
      feat[kMassErrLib] = static_cast<float>(lw > 0 ? lsum / lw : p.ppm);
      feat[kJointCount] = static_cast<float>(joint);
    }
  }
}

}  // namespace fastdia
