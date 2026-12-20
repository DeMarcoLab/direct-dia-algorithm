// HeLa QC mode: frozen model file, panel library, frozen scoring on a simulated run.
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>

#include "check.hpp"
#include "fastdia/pipeline.hpp"
#include "fastdia/qc.hpp"
#include "fastdia/qc_model.hpp"
#include "fastdia/synthetic.hpp"

using namespace fastdia;

namespace {

QcModel tiny_model() {
  QcModel m;
  m.features = {kCorrMean, kSpectralAngle, kLogArea};
  m.mean = {0.5f, 0.4f, 8.f};
  m.sd = {0.2f, 0.1f, 2.f};
  QcLayer h;
  h.in = 3; h.out = 2; h.relu = true;
  h.w = {1.f, -0.5f, 0.25f, 0.3f, 0.2f, -0.1f};
  h.b = {0.1f, -0.2f};
  QcLayer o;
  o.in = 2; o.out = 1; o.relu = false;
  o.w = {1.5f, -2.f};
  o.b = {0.05f};
  m.layers = {h, o};
  m.info = {"label=test", "entrapment=none (unit test)"};
  m.reference = {{"precursors", 100, 10}};
  return m;
}

}  // namespace

TEST(qc_model_round_trip_and_logit) {
  const QcModel m = tiny_model();
  std::vector<float> row(kNumFeatures, 0.f);
  row[kCorrMean] = 0.9f; row[kSpectralAngle] = 0.3f; row[kLogArea] = 10.f;
  // by hand: z = (2, -1, 1); h0 = relu(2 + 0.5 + 0.25 + 0.1) = 2.85; h1 = relu(0.6 - 0.2 - 0.1 - 0.2) = 0.1
  CHECK_NEAR(m.logit(row.data()), 1.5 * 2.85 - 2 * 0.1 + 0.05, 1e-5);
  const std::string path = "test_qc_model.fdqc";
  save_qc_model(path, m);
  const QcModel back = load_qc_model(path);
  CHECK(back.features == m.features);
  CHECK(back.info_value("label") == "test");
  CHECK(back.reference.size() == 1 && back.reference[0].metric == "precursors");
  CHECK_NEAR(back.logit(row.data()), m.logit(row.data()), 1e-6);
  std::remove(path.c_str());
}

TEST(qc_model_rejects_unavailable_features) {
  CHECK(!qc_feature_allowed(kProtEvidence));
  CHECK(!qc_feature_allowed(kMassErrSigned));
  CHECK(qc_feature_allowed(kCorrMean));
  QcModel m = tiny_model();
  m.features[0] = kProtEvidence;  // needs a first classification, which the QC mode does not run
  bool threw = false;
  try { m.check(); } catch (const std::exception&) { threw = true; }
  CHECK(threw);
  const std::string path = "test_qc_bad.fdqc";
  {
    std::ofstream o(path);
    o << "fastdia-qc-model 1\nfeatures 1\nno_such_feature 0 1\nlayers 1\nlayer 1 1 linear\n1\n0\nend\n";
  }
  threw = false;
  try { load_qc_model(path); } catch (const std::exception&) { threw = true; }
  CHECK(threw);
  std::remove(path.c_str());
}

TEST(qc_panel_library_keeps_decoys_and_maps_rt) {
  auto lib = digest(random_proteome(60, 300, 5), DigestParams{});
  FragmentParams fp;
  HeuristicPredictor().predict(lib, fp);
  add_decoys(lib, fp);
  flatten(lib, FlattenParams{});
  PanelSpec panel;
  std::vector<float> want_rt;
  for (int64_t i = 0; i < lib.size(); i += 2) {
    if (lib.decoy[i]) continue;
    panel.precursor_id.push_back(diann_style(lib.sequence[i]) + std::to_string(int(lib.charge[i])));
    panel.rt.push_back(100.0 * lib.rt[i] + 5.0);  // an "empirical" scale, linear in library RT
  }
  panel.precursor_id.push_back("NOTINLIBRARYK2");
  panel.rt.push_back(50.0);
  PanelStats st;
  const Library out = panel_library(lib, panel, &st);
  CHECK(st.found == static_cast<int64_t>(panel.precursor_id.size()) - 1);
  CHECK(out.n_targets() == st.found);
  CHECK(out.size() == st.found + st.decoys);
  CHECK_NEAR(st.rt_slope, 0.01, 1e-4);
  CHECK_NEAR(st.rt_intercept, -0.05, 1e-3);
  int64_t same = 0, paired = 0;
  for (int64_t i = 0; i < out.size(); ++i)
    if (out.decoy[i] && out.pair[i] >= 0) { ++paired; same += out.rt[i] == out.rt[out.pair[i]]; }
  CHECK(paired == st.decoys);
  CHECK(same == paired);  // decoys carry their target's (new) RT
}

TEST(qc_frozen_model_on_a_new_run) {
  // Train a linear frozen model on run A (labels: targets at 1% from the normal search vs all decoy
  // candidates), then search run B with it: no per-run training on B.
  auto lib = digest(random_proteome(250, 350, 11), DigestParams{});
  FragmentParams fp;
  HeuristicPredictor().predict(lib, fp);
  SimParams sa, sb;
  sb.seed = 8;
  sb.ppm_offset = -2.0;
  std::vector<uint8_t> present_b;
  const RawRun raw_a = simulate_run(lib, sa, nullptr);
  const RawRun raw_b = simulate_run(lib, sb, &present_b);
  std::unordered_map<std::string, uint8_t> truth;
  for (int64_t i = 0; i < lib.size(); ++i) truth[lib.sequence[i] + "/" + std::to_string(lib.charge[i])] = present_b[i];
  add_decoys(lib, fp);
  flatten(lib, FlattenParams{});
  const DiaRun run_a = index_run(raw_a, IndexParams{});
  const DiaRun run_b = index_run(raw_b, IndexParams{});

  SearchParams sp;
  Calibration cal_a;
  const RunResult ra = search_run(lib, run_a, sp, &cal_a);
  const std::vector<int> feats = qc_feature_default();
  const int d = static_cast<int>(feats.size());
  std::vector<float> X;
  std::vector<float> y;
  for (int64_t k = 0; k < ra.scores.n; ++k) {
    const int64_t i = ra.candidates.query[k];
    float label;
    if (lib.decoy[i]) label = 0.f;
    else if (ra.best[i] == k && ra.qvalue[i] <= 0.01) label = 1.f;
    else continue;
    for (int f : feats) X.push_back(ra.scores.at(k, f));
    y.push_back(label);
  }
  const int64_t n = static_cast<int64_t>(y.size());
  QcModel m;
  m.features = feats;
  m.mean.assign(d, 0.f);
  m.sd.assign(d, 1.f);
  for (int j = 0; j < d; ++j) {
    double s = 0, s2 = 0;
    for (int64_t r = 0; r < n; ++r) { const double v = std::isfinite(X[r * d + j]) ? X[r * d + j] : 0; s += v; s2 += v * v; }
    const double mu = s / n, var = s2 / n - mu * mu;
    m.mean[j] = static_cast<float>(mu);
    m.sd[j] = var > 1e-12 ? static_cast<float>(std::sqrt(var)) : 1.f;
  }
  // class-balanced logistic regression, full-batch gradient descent
  double npos = 0;
  for (float v : y) npos += v;
  const double wpos = 0.5 / std::max(1.0, npos), wneg = 0.5 / std::max(1.0, n - npos);
  std::vector<double> w(d, 0.0);
  double b = 0;
  std::vector<float> z(d);
  for (int it = 0; it < 300; ++it) {
    std::vector<double> g(d, 0.0);
    double gb = 0;
    for (int64_t r = 0; r < n; ++r) {
      double s = b;
      for (int j = 0; j < d; ++j) {
        const float v = std::isfinite(X[r * d + j]) ? X[r * d + j] : m.mean[j];
        z[j] = (v - m.mean[j]) / m.sd[j];
        s += w[j] * z[j];
      }
      const double p = 1 / (1 + std::exp(-s));
      const double e = (p - y[r]) * (y[r] > 0 ? wpos : wneg);
      for (int j = 0; j < d; ++j) g[j] += e * z[j];
      gb += e;
    }
    for (int j = 0; j < d; ++j) w[j] -= 1.0 * (g[j] + 1e-3 * w[j]);
    b -= 1.0 * gb;
  }
  QcLayer out;
  out.in = d; out.out = 1; out.relu = false;
  for (double v : w) out.w.push_back(static_cast<float>(v));
  out.b = {static_cast<float>(b)};
  m.layers = {out};
  m.check();

  Calibration cal_n, cal_q;
  const RunResult rn = search_run(lib, run_b, sp, &cal_n);
  SearchParams sq = sp;
  sq.qc_model = &m;
  StepTimes t;
  const RunResult rq = search_run(lib, run_b, sq, &cal_q, &t);
  int64_t ids_n = rn.n_ids(0.01, lib), ids_q = 0, false_q = 0;
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (lib.decoy[i] || rq.qvalue[i] > 0.01) continue;
    ++ids_q;
    false_q += !truth[lib.sequence[i] + "/" + std::to_string(lib.charge[i])];
  }
  const double false_frac = double(false_q) / std::max<int64_t>(1, ids_q);
  std::cerr << "  run B: normal search " << ids_n << " IDs, frozen model " << ids_q << " IDs (false-target fraction "
            << false_frac << "), classification " << t.fdr << " s\n";
  CHECK(ids_q > 0.7 * ids_n);
  CHECK(false_frac < 0.05);

  const auto metrics = qc_metrics(lib, run_b, cal_q, rq, raw_stats(raw_b), 0.01);
  CHECK(metrics[0].first == "precursors" && metrics[0].second == ids_q);
  double ppm = 0;
  for (const auto& kv : metrics)
    if (kv.first == "ms2_ppm_median") ppm = kv.second;
  CHECK_NEAR(ppm, sb.ppm_offset, 1.5);
  const std::string json = "test_qc.json";
  QcModel withref = m;
  withref.reference = {{"precursors", 10.0 * ids_q, 1.0}};  // far away: must be flagged
  CHECK(write_qc_json(json, "B", "b.mzML", "m.fdqc", &withref, metrics, {{"total", 1.0}}) == 1);
  std::ifstream in(json);
  std::stringstream ss;
  ss << in.rdbuf();
  CHECK(ss.str().find("\"status\": \"check\"") != std::string::npos);
  std::remove(json.c_str());
}
