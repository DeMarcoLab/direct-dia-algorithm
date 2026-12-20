#include "fastdia/fdr.hpp"
#include "fastdia/gbt.hpp"

#include <algorithm>
#include <chrono>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <cstdint>
#include <cstring>
#include <cmath>
#include <numeric>
#include <random>
#include <cstdlib>
#include <string>
#include <stdexcept>

namespace fastdia {

std::vector<float> qvalues(const std::vector<float>& score, const std::vector<uint8_t>& is_decoy) {
  const size_t n = score.size();
  std::vector<size_t> o(n);
  if (n < (size_t{1} << 32)) {
    // Same order as a stable sort by descending score (ties by index), via 64-bit keys
    // (order-preserving float bits, inverted, then the index) sorted in parallel chunks and merged.
    std::vector<uint64_t> key(n);
#pragma omp parallel for schedule(static)
    for (int64_t i = 0; i < static_cast<int64_t>(n); ++i) {
      const float v = score[i] == 0.f ? 0.f : score[i];  // -0 sorts with +0, as the comparison does
      uint32_t b;
      std::memcpy(&b, &v, 4);
      b = (b & 0x80000000u) ? ~b : (b | 0x80000000u);  // ascending with the score
      const uint32_t nb = ~b;
      key[i] = (static_cast<uint64_t>(nb) << 32) | static_cast<uint64_t>(i);
    }
    int chunks = 1;
#ifdef _OPENMP
    if (n > 200000) chunks = std::max(1, std::min(omp_get_max_threads(), 64));
#endif
    std::vector<size_t> cut(chunks + 1);
    for (int c = 0; c <= chunks; ++c) cut[c] = n * c / chunks;
#pragma omp parallel for schedule(static, 1)
    for (int c = 0; c < chunks; ++c) std::sort(key.begin() + cut[c], key.begin() + cut[c + 1]);
    for (int w = 1; w < chunks; w *= 2)
      for (int c = 0; c + w < chunks; c += 2 * w)
        std::inplace_merge(key.begin() + cut[c], key.begin() + cut[c + w], key.begin() + cut[std::min(chunks, c + 2 * w)]);
    for (size_t k = 0; k < n; ++k) o[k] = static_cast<size_t>(key[k] & 0xffffffffu);
  } else {
    std::iota(o.begin(), o.end(), 0);
    std::stable_sort(o.begin(), o.end(), [&](size_t a, size_t b) { return score[a] > score[b]; });
  }
  std::vector<float> fdr(n), q(n, 1.f);
  double t = 0, d = 0;
  for (size_t k = 0; k < n; ++k) {
    (is_decoy[o[k]] ? d : t) += 1;
    fdr[k] = static_cast<float>(d / std::max(1.0, t));
  }
  float run_min = 1.f;
  for (size_t k = n; k-- > 0;) {
    run_min = std::min(run_min, fdr[k]);
    q[o[k]] = std::min(1.f, run_min);
  }
  return q;
}

namespace {


// Solve A x = b for symmetric positive definite A (Cholesky), A is n x n row-major.
std::vector<double> solve_spd(std::vector<double> A, std::vector<double> b, int n) {
  for (int j = 0; j < n; ++j) {
    double s = A[j * n + j];
    for (int k = 0; k < j; ++k) s -= A[j * n + k] * A[j * n + k];
    if (s <= 0) throw std::runtime_error("LDA: matrix not positive definite");
    A[j * n + j] = std::sqrt(s);
    for (int i = j + 1; i < n; ++i) {
      double v = A[i * n + j];
      for (int k = 0; k < j; ++k) v -= A[i * n + k] * A[j * n + k];
      A[i * n + j] = v / A[j * n + j];
    }
  }
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < i; ++k) b[i] -= A[i * n + k] * b[k];
    b[i] /= A[i * n + i];
  }
  for (int i = n; i-- > 0;) {
    for (int k = i + 1; k < n; ++k) b[i] -= A[k * n + i] * b[k];
    b[i] /= A[i * n + i];
  }
  return b;
}

}  // namespace

std::vector<int> linear_feature_default() {
  std::vector<int> v;
  for (int f = 0; f < kNumFeatures; ++f)
    if (is_classifier_feature(f)) v.push_back(f);
  return v;
}

namespace {

// Dense layer y = b + x W (W input-major, n_in x n_out), each output summed over inputs in order.
// On x86-64 Linux with GCC an AVX2 copy is chosen at run time (8 outputs per instruction instead of 4).
// AVX2 without FMA keeps every multiply and add separately rounded, so results are bit-identical to
// the default copy; other compilers and platforms use the default copy.
#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__) && defined(__linux__)
__attribute__((target_clones("avx2", "default")))
#endif
void dense(const float* x, const float* W, const float* b, float* y, int n_in, int n_out) {
  for (int j = 0; j < n_out; ++j) y[j] = b[j];
  for (int i = 0; i < n_in; ++i) {
    const float xi = x[i];
    const float* w = W + static_cast<size_t>(i) * n_out;
    for (int j = 0; j < n_out; ++j) y[j] += w[j] * xi;
  }
}

// ---- stage 2: a small MLP (K -> h1 -> h2 -> 1, ReLU, logistic loss, Adam) -----------------
struct Mlp {
  int K = 0, H1 = 0, H2 = 0;
  std::vector<float> w1, b1, w2, b2, w3;
  float b3 = 0;

  void init(int k, int h1, int h2, std::mt19937_64& rng) {
    K = k; H1 = h1; H2 = h2;
    // He initialisation from our own uniform draws (identical on every platform)
    auto uni = [&](double scale) { return static_cast<float>(scale * (2.0 * ((rng() >> 11) * 0x1.0p-53) - 1.0)); };
    w1.resize(static_cast<size_t>(H1) * K); b1.assign(H1, 0.f);
    w2.resize(static_cast<size_t>(H2) * H1); b2.assign(H2, 0.f);
    w3.resize(H2); b3 = 0.f;
    // drawn output unit by output unit (the original order), stored input-major (see forward)
    for (int j = 0; j < H1; ++j)
      for (int i = 0; i < K; ++i) w1[static_cast<size_t>(i) * H1 + j] = uni(std::sqrt(6.0 / K));
    for (int j = 0; j < H2; ++j)
      for (int i = 0; i < H1; ++i) w2[static_cast<size_t>(i) * H2 + j] = uni(std::sqrt(6.0 / H1));
    for (auto& v : w3) v = uni(std::sqrt(6.0 / H2));
  }
  // returns the logit; a1/a2 receive the hidden activations
  // Weights are stored input-major (w1[i * H1 + j]), so the inner loops run over the output units
  // and vectorise; each unit still sums its inputs in order 0..K-1, as a plain dot product would.
  float forward(const float* x, float* a1, float* a2) const {
    dense(x, w1.data(), b1.data(), a1, K, H1);
    for (int j = 0; j < H1; ++j) a1[j] = a1[j] > 0 ? a1[j] : 0.f;
    dense(a1, w2.data(), b2.data(), a2, H1, H2);
    for (int j = 0; j < H2; ++j) a2[j] = a2[j] > 0 ? a2[j] : 0.f;
    float o = b3;
    for (int i = 0; i < H2; ++i) o += w3[i] * a2[i];
    return o;
  }
};

// Trains on rows (z-scored features X, row-major n x K) with labels y (1 target, 0 decoy).
Mlp train_mlp(const std::vector<float>& X, const std::vector<uint8_t>& y, int K, const FdrParams& p, uint64_t seed) {
  std::mt19937_64 rng(seed);
  Mlp m;
  m.init(K, p.nn_hidden1, p.nn_hidden2, rng);
  const size_t n = y.size();
  // class weights: balance targets and decoys
  double npos = 0;
  for (uint8_t v : y) npos += v;
  const double wpos = 0.5 * n / std::max(1.0, npos), wneg = 0.5 * n / std::max(1.0, n - npos);
  std::vector<float*> params = {m.w1.data(), m.b1.data(), m.w2.data(), m.b2.data(), m.w3.data(), &m.b3};
  std::vector<size_t> sizes = {m.w1.size(), m.b1.size(), m.w2.size(), m.b2.size(), m.w3.size(), 1};
  std::vector<std::vector<float>> g(6), mom(6), var(6);
  for (int t = 0; t < 6; ++t) { g[t].assign(sizes[t], 0.f); mom[t].assign(sizes[t], 0.f); var[t].assign(sizes[t], 0.f); }
  std::vector<size_t> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::vector<float> a1(m.H1), a2(m.H2), d1(m.H1), d2(m.H2);
  const double b1c = 0.9, b2c = 0.999, eps = 1e-8;
  int64_t step = 0;
  for (int ep = 0; ep < p.nn_epochs; ++ep) {
    for (size_t k = n; k > 1; --k) std::swap(order[k - 1], order[rng() % k]);
    for (size_t s0 = 0; s0 < n; s0 += p.nn_batch) {
      const size_t s1 = std::min(n, s0 + static_cast<size_t>(p.nn_batch));
      for (auto& v : g) std::fill(v.begin(), v.end(), 0.f);
      for (size_t s = s0; s < s1; ++s) {
        const size_t r = order[s];
        const float* x = &X[r * K];
        const float o = m.forward(x, a1.data(), a2.data());
        const double prob = 1.0 / (1.0 + std::exp(-static_cast<double>(o)));
        const float d = static_cast<float>((prob - y[r]) * (y[r] ? wpos : wneg));
        for (int i = 0; i < m.H2; ++i) { g[4][i] += d * a2[i]; d2[i] = a2[i] > 0 ? d * m.w3[i] : 0.f; }
        g[5][0] += d;
        for (int i = 0; i < m.H1; ++i) {  // d1[i] sums over j in order, as before
          float* gw = &g[2][static_cast<size_t>(i) * m.H2];
          const float* w = &m.w2[static_cast<size_t>(i) * m.H2];
          float acc = 0.f;
          for (int j = 0; j < m.H2; ++j) { gw[j] += d2[j] * a1[i]; acc += d2[j] * w[j]; }
          d1[i] = acc;
        }
        for (int j = 0; j < m.H2; ++j) g[3][j] += d2[j];
        for (int j = 0; j < m.H1; ++j)
          if (a1[j] <= 0) d1[j] = 0.f;  // ReLU gate: those units pass no gradient
        for (int i = 0; i < K; ++i) {
          const float xi = x[i];
          float* gw = &g[0][static_cast<size_t>(i) * m.H1];
          for (int j = 0; j < m.H1; ++j) gw[j] += d1[j] * xi;
        }
        for (int j = 0; j < m.H1; ++j) g[1][j] += d1[j];
      }
      ++step;
      const double inv = 1.0 / static_cast<double>(s1 - s0);
      const double lr = p.nn_lr * std::sqrt(1 - std::pow(b2c, step)) / (1 - std::pow(b1c, step));
      for (int t = 0; t < 6; ++t)
        for (size_t i = 0; i < sizes[t]; ++i) {
          const double gi = g[t][i] * inv + (t % 2 == 0 && t < 5 ? 1e-4 * params[t][i] : 0.0);  // small L2 on weights
          mom[t][i] = static_cast<float>(b1c * mom[t][i] + (1 - b1c) * gi);
          var[t][i] = static_cast<float>(b2c * var[t][i] + (1 - b2c) * gi * gi);
          params[t][i] -= static_cast<float>(lr * mom[t][i] / (std::sqrt(var[t][i]) + eps));
        }
    }
  }
  return m;
}

}  // namespace

FdrResult classify(const Scores& s, const Candidates& c, int64_t n_queries, const uint8_t* query_is_decoy,
                   const FdrParams& p, const int64_t* pair) {
  const int64_t n = s.n;
  const int K = kNumFeatures;
  FdrResult r;
  r.cand_score.assign(n, 0.f);
  r.weights.assign(K, 0.f);
  const bool timing = std::getenv("FASTDIA_TIMING") != nullptr && n > 1000000;
  auto tp = std::chrono::steady_clock::now();
  auto lap = [&](const char* what) {
    if (!timing) return;
    const auto now = std::chrono::steady_clock::now();
    std::fprintf(stderr, "    classify %s %.2f s\n", what, std::chrono::duration<double>(now - tp).count());
    tp = now;
  };
  // standardise
  // Rows in blocks, features split over threads inside a block: every sum still adds its rows in
  // order, so the result is the same as one serial pass.
  std::vector<double> mean(K, 0), sd(K, 0);
  constexpr int64_t kRowBlock = 16384;
  for (int64_t b0 = 0; b0 < n; b0 += kRowBlock) {
    const int64_t b1 = std::min(n, b0 + kRowBlock);
#pragma omp parallel for schedule(static)
    for (int f = 0; f < K; ++f)
      for (int64_t k = b0; k < b1; ++k) mean[f] += s.at(k, f);
  }
  for (int f = 0; f < K; ++f) mean[f] /= std::max<int64_t>(1, n);
  for (int64_t b0 = 0; b0 < n; b0 += kRowBlock) {
    const int64_t b1 = std::min(n, b0 + kRowBlock);
#pragma omp parallel for schedule(static)
    for (int f = 0; f < K; ++f)
      for (int64_t k = b0; k < b1; ++k) sd[f] += (s.at(k, f) - mean[f]) * (s.at(k, f) - mean[f]);
  }
  for (int f = 0; f < K; ++f) sd[f] = std::sqrt(sd[f] / std::max<int64_t>(1, n)) + 1e-9;
  auto z = [&](int64_t k, int f) { return (s.at(k, f) - mean[f]) / sd[f]; };
  lap("standardise");

  // Candidates come grouped by query in increasing order (select_candidates); then each query's
  // best is found in parallel, scanning its own candidates in order (same result as one pass).
  bool grouped = true;
  for (int64_t k = 1; k < n && grouped; ++k) grouped = c.query[k] >= c.query[k - 1];
  std::vector<int64_t> qstart;
  if (grouped) {
    qstart.assign(n_queries + 1, n);
    for (int64_t k = n; k-- > 0;) qstart[c.query[k]] = k;
    for (int64_t i = n_queries; i-- > 0;) qstart[i] = std::min(qstart[i], qstart[i + 1]);
  }
  auto pick_best = [&]() {
    r.best.assign(n_queries, -1);
    if (grouped) {
#pragma omp parallel for schedule(static, 4096)
      for (int64_t i = 0; i < n_queries; ++i) {
        int64_t b = -1;
        for (int64_t k = qstart[i]; k < qstart[i + 1]; ++k)
          if (b < 0 || r.cand_score[k] > r.cand_score[b]) b = k;
        r.best[i] = b;
      }
      return;
    }
    for (int64_t k = 0; k < n; ++k) {
      int64_t& b = r.best[c.query[k]];
      if (b < 0 || r.cand_score[k] > r.cand_score[b]) b = k;
    }
  };
  auto best_q = [&]() {
    std::vector<float> sc;
    std::vector<uint8_t> dec;
    std::vector<int64_t> qi;
    for (int64_t i = 0; i < n_queries; ++i)
      if (r.best[i] >= 0) { sc.push_back(r.cand_score[r.best[i]]); dec.push_back(query_is_decoy[i]); qi.push_back(i); }
    const auto q = qvalues(sc, dec);
    r.qvalue.assign(n_queries, 1.f);
    for (size_t k = 0; k < qi.size(); ++k) r.qvalue[qi[k]] = q[k];
  };
  auto count_ids = [&](double qmax) {
    int64_t m = 0;
    for (int64_t i = 0; i < n_queries; ++i) m += (!query_is_decoy[i] && r.qvalue[i] <= qmax);
    return m;
  };

  // Round 0: the best of a few features that are "higher is better" by construction,
  // by number of IDs at train_q.
  int64_t best_ids = -1;
  int best_f = kSelectionScore;
  const float best_sign = 1.f;
  for (int f : {kSelectionScore, kHyperscore, kSpectralAngle, kCorrMean}) {
#pragma omp parallel for schedule(static)
    for (int64_t k = 0; k < n; ++k) r.cand_score[k] = s.at(k, f);
    pick_best();
    best_q();
    const int64_t ids = count_ids(p.train_q);
    if (ids > best_ids) { best_ids = ids; best_f = f; }
  }
  for (int64_t k = 0; k < n; ++k) r.cand_score[k] = best_sign * s.at(k, best_f);
  pick_best();
  best_q();
  lap("round 0");

  const std::vector<int> fi = p.linear_features.empty() ? linear_feature_default() : p.linear_features;
  const int m = static_cast<int>(fi.size());
  for (int it = 0; it < p.iterations; ++it) {
    std::vector<double> mu_t(m, 0), mu_d(m, 0), S(m * m, 0);
    int64_t nt = 0, nd = 0;
    std::vector<int64_t> pos, neg;
    for (int64_t i = 0; i < n_queries; ++i) {
      if (r.best[i] < 0) continue;
      if (query_is_decoy[i]) neg.push_back(r.best[i]);
      else if (r.qvalue[i] <= p.train_q) pos.push_back(r.best[i]);
    }
    if (pos.size() < 10 || neg.size() < 10) break;
    nt = static_cast<int64_t>(pos.size());
    nd = static_cast<int64_t>(neg.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (int a = 0; a < m; ++a) {  // each mean summed over rows in order, as before
      for (int64_t k : pos) mu_t[a] += z(k, fi[a]);
      for (int64_t k : neg) mu_d[a] += z(k, fi[a]);
    }
    for (int a = 0; a < m; ++a) { mu_t[a] /= nt; mu_d[a] /= nd; }
    // Covariance: rows in blocks; each block is stored feature-major so every S[a][b] is a
    // contiguous dot product (4 partial sums), added to S block by block.
    constexpr int64_t kBlock = 8192;
    std::vector<double> cen(static_cast<size_t>(kBlock) * m);
    auto acc = [&](const std::vector<int64_t>& set, const std::vector<double>& mu) {
      for (size_t b0 = 0; b0 < set.size(); b0 += kBlock) {
        const int64_t nb = static_cast<int64_t>(std::min<size_t>(kBlock, set.size() - b0));
#pragma omp parallel for schedule(static)
        for (int a = 0; a < m; ++a) {
          double* ca = &cen[static_cast<size_t>(a) * kBlock];
          for (int64_t u = 0; u < nb; ++u) ca[u] = z(set[b0 + u], fi[a]) - mu[a];
        }
#pragma omp parallel for schedule(dynamic, 1)
        for (int a = 0; a < m; ++a) {
          const double* ca = &cen[static_cast<size_t>(a) * kBlock];
          for (int b = 0; b <= a; ++b) {
            const double* cb = &cen[static_cast<size_t>(b) * kBlock];
            double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
            int64_t u = 0;
            for (; u + 4 <= nb; u += 4) {
              s0 += ca[u] * cb[u]; s1 += ca[u + 1] * cb[u + 1];
              s2 += ca[u + 2] * cb[u + 2]; s3 += ca[u + 3] * cb[u + 3];
            }
            for (; u < nb; ++u) s0 += ca[u] * cb[u];
            S[a * m + b] += (s0 + s1) + (s2 + s3);
          }
        }
      }
    };
    acc(pos, mu_t);
    acc(neg, mu_d);
    lap("LDA covariance");
    for (int a = 0; a < m; ++a)
      for (int b = 0; b <= a; ++b) {
        S[a * m + b] /= static_cast<double>(nt + nd);
        S[b * m + a] = S[a * m + b];
      }
    for (int a = 0; a < m; ++a) S[a * m + a] += p.ridge;
    std::vector<double> diff(m);
    for (int a = 0; a < m; ++a) diff[a] = mu_t[a] - mu_d[a];
    const auto w = solve_spd(S, diff, m);
    // score = sum_a w[a] * (x[a] - mean) / sd, with mean and sd folded into the weights (no
    // division per value; same score up to rounding)
    std::vector<double> ws(m);
    double c0 = 0;
    for (int a = 0; a < m; ++a) { ws[a] = w[a] / sd[fi[a]]; c0 -= ws[a] * mean[fi[a]]; }
#pragma omp parallel for schedule(static)
    for (int64_t k = 0; k < n; ++k) {
      const float* x = &s.features[k * kNumFeatures];
      double v = c0;
      for (int a = 0; a < m; ++a) v += ws[a] * x[fi[a]];
      r.cand_score[k] = static_cast<float>(v);
    }
    std::fill(r.weights.begin(), r.weights.end(), 0.f);
    for (int a = 0; a < m; ++a) r.weights[fi[a]] = static_cast<float>(w[a]);
    pick_best();
    best_q();
  }

  lap("LDA");
  // ---- stage 2: MLP with 3-fold cross-validation
  if (!p.nonlinear) return r;
  std::vector<int> all;
  // Features the network does not see (FdrParams::nn_exclude, by name). The developer aid
  // FASTDIA_NN_DROP=prefix1,prefix2 replaces the list (names starting with a prefix).
  std::vector<std::string> drop = p.nn_exclude;
  if (const char* e = std::getenv("FASTDIA_NN_DROP")) {
    drop.clear();
    std::string v = e;
    for (size_t a = 0; a <= v.size();) {
      const size_t b = std::min(v.find(',', a), v.size());
      if (b > a) drop.push_back(v.substr(a, b - a));
      a = b + 1;
    }
  }
  for (int f = 0; f < K; ++f) {
    bool dropped = false;
    for (const auto& d : drop) dropped = dropped || (!d.empty() && std::string(feature_name(f)).rfind(d, 0) == 0);
    if (is_classifier_feature(f) && !dropped) all.push_back(f);
  }
  const int KA = static_cast<int>(all.size());
  auto fold_of = [&](int64_t i) {
    const int64_t key = (pair && pair[i] >= 0) ? std::min(i, pair[i]) : i;
    return static_cast<int>((static_cast<uint64_t>(key) * 0x9E3779B97F4A7C15ull >> 33) % 3);
  };
  auto zrow = [&](int64_t k, float* out) {
    for (int a = 0; a < KA; ++a) out[a] = static_cast<float>(std::clamp(z(k, all[a]), -8.0, 8.0));
  };
  for (int round = 0; round < p.nn_rounds; ++round) {
    // training sets of the 3 folds
    std::vector<std::vector<float>> Xs(3);
    std::vector<std::vector<uint8_t>> ys(3);
    bool ok = true;
    for (int fold = 0; fold < 3 && ok; ++fold) {
      std::vector<int64_t> pos, neg;
      for (int64_t i = 0; i < n_queries; ++i) {
        if (r.best[i] < 0 || fold_of(i) == fold) continue;
        if (query_is_decoy[i]) neg.push_back(r.best[i]);
        else if (r.qvalue[i] <= p.nn_train_q) pos.push_back(r.best[i]);
      }
      if (pos.size() < 50 || neg.size() < 50) { ok = false; break; }
      std::mt19937_64 rng(p.seed + 1000 * round + fold);
      const size_t want = std::min(neg.size(), static_cast<size_t>(5 * pos.size() + p.nn_neg_extra));
      for (size_t k = 0; k < want; ++k) std::swap(neg[k], neg[k + rng() % (neg.size() - k)]);
      neg.resize(want);
      Xs[fold].resize((pos.size() + neg.size()) * KA);
      size_t row = 0;
      for (int64_t k : pos) { zrow(k, &Xs[fold][row++ * KA]); ys[fold].push_back(1); }
      for (int64_t k : neg) { zrow(k, &Xs[fold][row++ * KA]); ys[fold].push_back(0); }
    }
    if (!ok) break;
      if (const char* e = std::getenv("FASTDIA_S1_GBT"); e && std::atoi(e) > 0) {
      // Experiment (Alex, 2026-12-19): boosted trees instead of the network in stage 1b, one model per
      // fold, FASTDIA_S1_GBT = trees (leaves from FASTDIA_S1_LEAVES, default 15). Restored after PR 7
      // for the test on top of the four positive experiments.
      GbtParams gp; gp.trees = std::atoi(e); gp.max_leaves = 15; gp.learning_rate = 0.1;
      if (const char* l = std::getenv("FASTDIA_S1_LEAVES")) gp.max_leaves = std::atoi(l);
      std::vector<Gbt> g(3);
      for (int fold = 0; fold < 3; ++fold)  // each fit uses every thread
        g[fold].fit(Xs[fold], ys[fold], static_cast<int64_t>(ys[fold].size()), KA, gp);
      std::vector<float> next(n, 0.f);
#pragma omp parallel
      {
        std::vector<float> x(KA);
#pragma omp for schedule(static)
        for (int64_t k = 0; k < n; ++k) { zrow(k, x.data()); next[k] = static_cast<float>(g[fold_of(c.query[k])].predict(x.data())); }
      }
      r.cand_score.swap(next);
      pick_best();
      best_q();
      continue;
    }
    // 3 folds x nn_ensemble networks, trained in parallel (each with its own seed, so the
    // result does not depend on the number of threads)
    const int E = std::max(1, p.nn_ensemble), J = 3 * E;
    std::vector<Mlp> nets(J);
    const auto t_train = std::chrono::steady_clock::now();
#pragma omp parallel for schedule(dynamic, 1)
    for (int jb = 0; jb < J; ++jb) {
      const int fold = jb / E, e = jb % E;
      nets[jb] = train_mlp(Xs[fold], ys[fold], KA, p, p.seed + 7919 * (1000 * round + 10 * fold + e) + 1);
    }
    const auto t_pred = std::chrono::steady_clock::now();
    // Speed experiment FASTDIA_NN_TOP=N (2026-12-20): the networks score only each query's N best
    // candidates by the current score; the others keep their order below every scored candidate.
    int nn_top = 0;
    if (const char* e = std::getenv("FASTDIA_NN_TOP")) nn_top = std::atoi(e);
    std::vector<uint8_t> scored;
    std::vector<int32_t> crank;
    if (nn_top > 0 && grouped) {
      scored.assign(n, 0);
      crank.assign(n, 0);
#pragma omp parallel for schedule(static, 4096)
      for (int64_t i = 0; i < n_queries; ++i)
        for (int64_t k = qstart[i]; k < qstart[i + 1]; ++k) {
          int32_t rk = 0;
          for (int64_t u = qstart[i]; u < qstart[i + 1]; ++u)
            rk += r.cand_score[u] > r.cand_score[k] || (r.cand_score[u] == r.cand_score[k] && u < k);
          crank[k] = rk;
          scored[k] = rk < nn_top;
        }
    }
      std::vector<float> next(n, 0.f);
#pragma omp parallel
    {
      std::vector<float> x(KA), a1(p.nn_hidden1), a2(p.nn_hidden2);
#pragma omp for schedule(static)
      for (int64_t k = 0; k < n; ++k) {
        if (!scored.empty() && !scored[k]) continue;
        const int fold = fold_of(c.query[k]);
        zrow(k, x.data());
        float sum = 0;
        for (int e = 0; e < E; ++e) sum += nets[fold * E + e].forward(x.data(), a1.data(), a2.data());
        next[k] = sum / E;
      }
    }
    if (!scored.empty()) {
      float lo = std::numeric_limits<float>::infinity();
      for (int64_t k = 0; k < n; ++k) if (scored[k]) lo = std::min(lo, next[k]);
      for (int64_t k = 0; k < n; ++k) if (!scored[k]) next[k] = lo - 1.f - 0.01f * crank[k];
    }
    if (std::getenv("FASTDIA_TIMING"))
      std::fprintf(stderr, "    nn round %d: train %.1f s (%zu+%zu+%zu rows), predict %.1f s (%lld rows)\n", round,
                   std::chrono::duration<double>(t_pred - t_train).count(), ys[0].size(), ys[1].size(), ys[2].size(),
                   std::chrono::duration<double>(std::chrono::steady_clock::now() - t_pred).count(), (long long)n);
    r.cand_score.swap(next);
    pick_best();
    best_q();
    }
  return r;
}

}  // namespace fastdia
