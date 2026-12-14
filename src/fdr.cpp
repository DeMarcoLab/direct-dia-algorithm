#include "fastdia/fdr.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace fastdia {

std::vector<float> qvalues(const std::vector<float>& score, const std::vector<uint8_t>& is_decoy) {
  const size_t n = score.size();
  std::vector<size_t> o(n);
  std::iota(o.begin(), o.end(), 0);
  std::stable_sort(o.begin(), o.end(), [&](size_t a, size_t b) { return score[a] > score[b]; });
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

// Features fed to the discriminant (kMassErrSigned depends on the calibration offset only).
bool used(int f) { return f != kMassErrSigned; }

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

FdrResult classify(const Scores& s, const Candidates& c, int64_t n_queries, const uint8_t* query_is_decoy,
                   const FdrParams& p) {
  const int64_t n = s.n;
  const int K = kNumFeatures;
  FdrResult r;
  r.cand_score.assign(n, 0.f);
  r.weights.assign(K, 0.f);
  // standardise
  std::vector<double> mean(K, 0), sd(K, 0);
  for (int64_t k = 0; k < n; ++k)
    for (int f = 0; f < K; ++f) mean[f] += s.at(k, f);
  for (int f = 0; f < K; ++f) mean[f] /= std::max<int64_t>(1, n);
  for (int64_t k = 0; k < n; ++k)
    for (int f = 0; f < K; ++f) sd[f] += (s.at(k, f) - mean[f]) * (s.at(k, f) - mean[f]);
  for (int f = 0; f < K; ++f) sd[f] = std::sqrt(sd[f] / std::max<int64_t>(1, n)) + 1e-9;
  auto z = [&](int64_t k, int f) { return (s.at(k, f) - mean[f]) / sd[f]; };

  auto pick_best = [&]() {
    r.best.assign(n_queries, -1);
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
    for (int64_t k = 0; k < n; ++k) r.cand_score[k] = s.at(k, f);
    pick_best();
    best_q();
    const int64_t ids = count_ids(p.train_q);
    if (ids > best_ids) { best_ids = ids; best_f = f; }
  }
  for (int64_t k = 0; k < n; ++k) r.cand_score[k] = best_sign * s.at(k, best_f);
  pick_best();
  best_q();

  std::vector<int> fi;
  for (int f = 0; f < K; ++f)
    if (used(f)) fi.push_back(f);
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
    for (int64_t k : pos) { for (int a = 0; a < m; ++a) mu_t[a] += z(k, fi[a]); ++nt; }
    for (int64_t k : neg) { for (int a = 0; a < m; ++a) mu_d[a] += z(k, fi[a]); ++nd; }
    for (int a = 0; a < m; ++a) { mu_t[a] /= nt; mu_d[a] /= nd; }
    auto acc = [&](const std::vector<int64_t>& set, const std::vector<double>& mu) {
      for (int64_t k : set)
        for (int a = 0; a < m; ++a)
          for (int b = 0; b <= a; ++b) S[a * m + b] += (z(k, fi[a]) - mu[a]) * (z(k, fi[b]) - mu[b]);
    };
    acc(pos, mu_t);
    acc(neg, mu_d);
    for (int a = 0; a < m; ++a)
      for (int b = 0; b <= a; ++b) {
        S[a * m + b] /= static_cast<double>(nt + nd);
        S[b * m + a] = S[a * m + b];
      }
    for (int a = 0; a < m; ++a) S[a * m + a] += p.ridge;
    std::vector<double> diff(m);
    for (int a = 0; a < m; ++a) diff[a] = mu_t[a] - mu_d[a];
    const auto w = solve_spd(S, diff, m);
    for (int64_t k = 0; k < n; ++k) {
      double v = 0;
      for (int a = 0; a < m; ++a) v += w[a] * z(k, fi[a]);
      r.cand_score[k] = static_cast<float>(v);
    }
    std::fill(r.weights.begin(), r.weights.end(), 0.f);
    for (int a = 0; a < m; ++a) r.weights[fi[a]] = static_cast<float>(w[a]);
    pick_best();
    best_q();
  }
  return r;
}

}  // namespace fastdia
