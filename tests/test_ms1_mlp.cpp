// MS1 index and the stage-2 MLP classifier.
#include <cmath>
#include <random>

#include "check.hpp"
#include "fastdia/gbt.hpp"
#include <random>
#include <cstdio>
#include "fastdia/fdr.hpp"
#include "fastdia/run.hpp"

using namespace fastdia;

TEST(ms1_index_maps_scans_to_cycles) {
  RawRun r;
  r.name = "t";
  for (int c = 0; c < 5; ++c) {
    r.add_spectrum(1, c * 0.1, 0, 0, {500.25f}, {100.f * (c + 1)});
    r.add_spectrum(2, c * 0.1 + 0.02, 400, 425, {200.f}, {1.f});
    r.add_spectrum(2, c * 0.1 + 0.04, 425, 450, {300.f}, {1.f});
  }
  const DiaRun run = index_run(r, IndexParams{});
  CHECK(run.n_cycles() == 5);
  CHECK(run.has_ms1());
  std::vector<float> x(7, 0.f);
  run.ms1.xic(0, 500.24, 500.26, -1, 6, x.data());  // c0 < 0 must work (run start)
  for (int c = 0; c < 5; ++c) CHECK_NEAR(x[c + 1], 100.0 * (c + 1), 1e-3);
  CHECK(x[0] == 0.f && x[6] == 0.f);
}

TEST(mlp_learns_what_lda_cannot) {
  // Targets: half are true (feature 0 near +-2, an XOR-like ring no linear score separates),
  // half look like decoys. The spectral angle gives the first, weak ranking.
  const int n = 20000;
  Scores s;
  s.n = 2 * n;
  s.features.assign(s.n * kNumFeatures, 0.f);
  Candidates c;
  std::vector<uint8_t> dec(2 * n);
  std::vector<int64_t> pair(2 * n);
  std::mt19937_64 rng(3);
  std::normal_distribution<double> g(0, 1);
  int64_t n_true = 0;
  for (int64_t i = 0; i < 2 * n; ++i) {
    const bool decoy = i >= n, real = !decoy && (i % 2 == 0);
    n_true += real;
    dec[i] = decoy;
    pair[i] = decoy ? i - n : i + n;
    c.query.push_back(i);
    c.apex.push_back(0);
    c.score.push_back(0.f);
    float* f = &s.features[i * kNumFeatures];
    const double sign = (rng() & 1) ? 1.0 : -1.0;
    f[kCorrMean] = static_cast<float>(real ? sign * 2.0 + 0.3 * g(rng) : g(rng));
    f[kSpectralAngle] = static_cast<float>((real ? 2.5 : 0.0) + g(rng));
    for (int k = 0; k < kNumFeatures; ++k)
      if (k != kCorrMean && k != kSpectralAngle && k < 12) f[k] = static_cast<float>(g(rng));  // 9 noise features
  }
  FdrParams lin;
  lin.nonlinear = false;
  const FdrResult a = classify(s, c, 2 * n, dec.data(), lin, pair.data());
  const FdrResult b = classify(s, c, 2 * n, dec.data(), FdrParams{}, pair.data());
  auto ids = [&](const FdrResult& r) {
    int64_t m = 0;
    for (int64_t i = 0; i < n; ++i) m += r.qvalue[i] <= 0.01;
    return m;
  };
  std::fprintf(stderr, "  linear %lld, mlp %lld of %lld true\n", (long long)ids(a), (long long)ids(b), (long long)n_true);
  CHECK(ids(b) > ids(a) + 1500);
  CHECK(ids(b) < n_true * 11 / 10);  // nothing beyond the true ones (+ ~1% false)
}

// Boosted trees: a checkerboard in two features (no linear signal) plus noise features.
TEST(gbt_learns_interaction) {
  std::mt19937_64 rng(3);
  std::uniform_real_distribution<float> u(-1.f, 1.f);
  const int64_t n = 4000;
  const int d = 5;
  std::vector<float> X(n * d);
  std::vector<uint8_t> y(n);
  std::vector<int> fold(n);
  for (int64_t i = 0; i < n; ++i) {
    for (int f = 0; f < d; ++f) X[i * d + f] = u(rng);
    y[i] = (X[i * d] > 0) != (X[i * d + 1] > 0);
    fold[i] = static_cast<int>(i % 5);
  }
  const auto p = gbt_cross_predict(X, y, fold, n, d, 5, GbtParams{});
  int64_t ok = 0;
  for (int64_t i = 0; i < n; ++i) ok += (p[i] > 0) == (y[i] == 1);
  std::printf("  gbt held-out accuracy %.3f\n", double(ok) / n);
  CHECK(ok > 0.9 * n);
}

// Trees that see a share of the features still learn, and the result does not depend on the thread count.
TEST(gbt_feature_fraction) {
  std::mt19937_64 rng(5);
  std::normal_distribution<float> g(0.f, 1.f);
  const int64_t n = 4000;
  const int d = 20;
  std::vector<float> X(n * d);
  std::vector<uint8_t> y(n);
  std::vector<int> fold(n);
  for (int64_t i = 0; i < n; ++i) {
    y[i] = static_cast<uint8_t>(i % 2);
    for (int f = 0; f < d; ++f) X[i * d + f] = g(rng) + (f < 10 && y[i] ? 0.8f : 0.f);
    fold[i] = static_cast<int>((i / 2) % 5);
  }
  GbtParams part, all;
  part.trees = all.trees = 50;
  part.feature_fraction = 0.3;
  part.threads = 1;
  const auto p1 = gbt_cross_predict(X, y, fold, n, d, 5, part);
  part.threads = 4;
  const auto p4 = gbt_cross_predict(X, y, fold, n, d, 5, part);
  CHECK(p1 == p4);
  CHECK(p1 != gbt_cross_predict(X, y, fold, n, d, 5, all));
  int64_t ok = 0;
  for (int64_t i = 0; i < n; ++i) ok += (p1[i] > 0) == (y[i] == 1);
  CHECK(ok > 0.8 * n);
}
