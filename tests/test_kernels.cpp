#include "check.hpp"
#include "fastdia/run.hpp"
#include "fastdia/scoring.hpp"
#include "fastdia/selection.hpp"

using namespace fastdia;

namespace {
// 2 windows, 50 cycles; fragments at 500.0 and 600.0 elute together at cycle 30 in window 1,
// a lone interfering 500.0 peak sits at cycle 10.
RawRun tiny_run() {
  RawRun r;
  for (int c = 0; c < 50; ++c) {
    for (int w = 0; w < 2; ++w) {
      std::vector<float> mz{300.f}, in{5.f};
      if (w == 1) {
        const double g = std::exp(-0.5 * (c - 30) * (c - 30) / 4.0);
        if (g > 1e-3) { mz.push_back(500.001f); in.push_back(float(1000 * g)); mz.push_back(600.f); in.push_back(float(500 * g)); }
        if (c == 10) { mz.push_back(500.0f); in.push_back(5000.f); }
      }
      r.add_spectrum(2, c * 0.02 + w * 0.01, 400 + 25 * w, 425 + 25 * w, mz, in);
    }
  }
  return r;
}
}  // namespace

TEST(run_index_xic) {
  const DiaRun run = index_run(tiny_run(), IndexParams{});
  CHECK(run.n_windows() == 2);
  CHECK(run.n_cycles() == 50);
  CHECK(run.window_of(430.0) == 1);
  CHECK(run.window_of(399.0) == -1);
  std::vector<float> x(50, 0.f), acc(50, 0.f);
  run.ms2.xic(1, 600.0 * (1 - 10e-6), 600.0 * (1 + 10e-6), 0, 50, x.data(), acc.data(), 600.0);
  CHECK_NEAR(x[30], 500.0, 1e-3);
  CHECK(x[10] == 0.f);
  std::vector<float> y(10, 0.f);
  run.ms2.xic(1, 500.0 * (1 - 10e-6), 500.0 * (1 + 10e-6), 25, 35, y.data(), nullptr, 0);
  CHECK_NEAR(y[5], 1000.0, 1e-2);  // cycle 30
  std::vector<float> m(50, 0.f), a2(50, 0.f);
  run.ms2.xic(1, 500.0 * (1 - 10e-6), 500.0 * (1 + 10e-6), 0, 50, m.data(), a2.data(), 500.0);
  CHECK_NEAR(a2[30] / m[30], 2.0, 0.1);  // 500.001 is +2 ppm
}

TEST(selection_prefers_coeluting_fragments) {
  const DiaRun run = index_run(tiny_run(), IndexParams{});
  std::vector<int32_t> window{1}, c0{0}, c1{50};
  std::vector<float> center{25.f};
  std::vector<int64_t> fs{0}, fe{2};
  std::vector<float> fmz{500.f, 600.f}, fint{1.f, 0.5f};
  Queries q;
  q.n = 1; q.window = window.data(); q.c0 = c0.data(); q.c1 = c1.data(); q.rt_center = center.data();
  q.frag_start = fs.data(); q.frag_stop = fe.data(); q.frag_mz = fmz.data(); q.frag_int = fint.data();
  SelectionParams sp;
  sp.n_candidates = 2;
  const auto c = select_candidates(run.ms2, q, sp);
  CHECK(c.query.size() >= 1);
  CHECK(c.apex[0] == 30);
  CHECK(c.rank[0] == 0);

  ScoringParams sc;
  const auto s = score_candidates(run.ms2, nullptr, q, c, sc);
  CHECK(s.n == static_cast<int64_t>(c.query.size()));
  CHECK(s.at(0, kMatched) == 2.f);
  CHECK(s.at(0, kCorrMean) > 0.9f);
  CHECK_NEAR(s.at(0, kRtErr), 5.0, 1e-6);
  CHECK(s.at(0, kSpectralAngle) > 0.9f);
}

// Local deconvolution: a weak precursor A whose fragments 500 and 600 are shared with a strong
// co-eluting precursor B (500, 600, 700) and whose own 800 is small. The fit should give A only a
// small share of the signal in its channels and B nearly all of its own.
TEST(deconvolution_separates_shared_fragments) {
  RawRun r;
  for (int c = 0; c < 50; ++c) {
    const double g = std::exp(-0.5 * (c - 30) * (c - 30) / 4.0);
    std::vector<float> mz{300.f}, in{5.f};
    if (g > 1e-3) {
      mz.insert(mz.end(), {500.f, 600.f, 700.f, 800.f});
      in.insert(in.end(), {float(10000 * g + 100 * g), float(8000 * g + 80 * g), float(6000 * g), float(60 * g)});
    }
    r.add_spectrum(2, c * 0.02, 400, 425, mz, in);
  }
  const DiaRun run = index_run(r, IndexParams{});
  std::vector<int32_t> window{0, 0}, c0{0, 0}, c1{50, 50};
  std::vector<float> center{30.f, 30.f};
  std::vector<int64_t> fs{0, 3}, fe{3, 6};
  std::vector<float> fmz{500.f, 600.f, 800.f, 500.f, 600.f, 700.f}, fint{1.f, 0.8f, 0.6f, 1.f, 0.8f, 0.6f};
  Queries q;
  q.n = 2; q.window = window.data(); q.c0 = c0.data(); q.c1 = c1.data(); q.rt_center = center.data();
  q.frag_start = fs.data(); q.frag_stop = fe.data(); q.frag_mz = fmz.data(); q.frag_int = fint.data();
  Candidates c;
  c.query = {0, 1}; c.apex = {30, 30}; c.score = {1.f, 1.f}; c.rank = {0, 0};
  ScoringParams sc;
  const auto s = score_candidates(run.ms2, nullptr, q, c, sc);
  CHECK(s.at(0, kDecNeigh) == 1.f);
  CHECK(s.at(1, kDecNeigh) == 1.f);
  CHECK(s.at(0, kDecShare) < 0.2f);   // A explains little of what it sees
  CHECK(s.at(1, kDecShare) > 0.95f);  // B explains its own channels
  CHECK(s.at(0, kDecResid) < 0.1f);   // two spectra fit the four channels well
  sc.deconvolve = false;
  const auto s0 = score_candidates(run.ms2, nullptr, q, c, sc);
  CHECK(s0.at(0, kDecNeigh) == 0.f);
}

// Four strong single-scan spikes, 3 cycles apart, against four weaker fragments that elute together at
// cycle 35. After smoothing the spikes overlap, but they never have signal at the same time.
TEST(selection_ignores_fragments_that_only_overlap_after_smoothing) {
  const float fmz[4] = {500.f, 600.f, 700.f, 800.f};
  RawRun r;
  for (int c = 0; c < 50; ++c) {
    std::vector<float> mz{300.f}, in{5.f};
    for (int f = 0; f < 4; ++f) {
      float v = c == 10 + 3 * f ? 20000.f : 0.f;
      if (c >= 34 && c <= 36) v += c == 35 ? 200.f : 100.f;
      if (v > 0) { mz.push_back(fmz[f]); in.push_back(v); }
    }
    r.add_spectrum(2, c * 0.02, 400, 450, mz, in);
  }
  const DiaRun run = index_run(r, IndexParams{});
  std::vector<int32_t> window{0}, c0{0}, c1{50};
  std::vector<float> center{25.f}, fint{1.f, 1.f, 1.f, 1.f};
  std::vector<int64_t> fs{0}, fe{4};
  Queries q;
  q.n = 1;
  q.window = window.data(); q.c0 = c0.data(); q.c1 = c1.data(); q.rt_center = center.data();
  q.frag_start = fs.data(); q.frag_stop = fe.data(); q.frag_mz = fmz; q.frag_int = fint.data();
  const auto c = select_candidates(run.ms2, q, SelectionParams{});
  CHECK(!c.apex.empty());
  CHECK(c.apex[0] == 35);
}
