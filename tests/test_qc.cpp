// HeLa QC mode: frozen model file, panel library, frozen scoring on a simulated run.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <unordered_map>

#include "check.hpp"
#include "fastdia/library_io.hpp"
#include "fastdia/mzml.hpp"
#include "fastdia/pipeline.hpp"
#include "fastdia/qc.hpp"
#include "fastdia/qc_model.hpp"
#include "fastdia/qc_train.hpp"
#include "fastdia/synthetic.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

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

TEST(qc_reads_reports_of_every_program) {
  CHECK(qc_run_name("D:\\qc\\HeLa.01.mzML") == "HeLa.01" && qc_run_name("a/HeLa_01.raw") == "HeLa_01");
  const std::string diann = "test_qc_diann.tsv", sn = "test_qc_sn.csv";
  std::ofstream(diann) << "Run\tPrecursor.Id\tQ.Value\tRT\tDecoy\n"
                          "A\tPEPC(UniMod:4)M(UniMod:35)K2\t0.001\t10.5\t0\n"
                          "A\tPEPTIDEK2\t0.02\t11\t0\n"      // q too high
                          "A\tKEDITPEP2\t0.001\t11\t1\n"      // decoy
                          "B\t(UniMod:1)PEPTIDEK3\t0.01\t12\t0\n";
  std::ofstream(sn) << "R.FileName,EG.PrecursorId,EG.Qvalue,EG.ApexRT,EG.IsDecoy,PG.Names\r\n"
                       "A.raw,_PEPCM[Oxidation (M)]K_.2,0.001,10.7,False,\"x, y\"\r\n"
                       "B,_[Acetyl (Protein N-term)]PEPTIDEK_.3,0.001,12.2,False,z\r\n"
                       "B,_PEPT[Unheard of (T)]IDEK_.3,0.001,12.2,False,z\r\n";  // unknown modification: left out
  const Labels l = read_labels({diann, sn}, 0.01);
  CHECK(l.id == std::vector<std::string>({"PEPC(UniMod:4)M(UniMod:35)K2", "(UniMod:1)PEPTIDEK3"}));
  CHECK(l.runs.size() == 2 && l.runs.at("A").size() == 2 && l.runs.at("B").size() == 2);
  CHECK(l.runs.at("A")[1].size() == 1 && l.runs.at("A")[1][0].first == 0);
  CHECK_NEAR(l.runs.at("A")[1][0].second, 10.7, 1e-5);
  for (const char* bad : {"Run\tPrecursor.Id\tQ.Value\tRT\nA\tPEPK2\t0,001\t10\n",  // decimal comma
                          "Run\tPrecursor.Id\tQ.Value\tRT\nA\tPEPK2\t0.001\n",      // cut off
                          "a\tb\n", "PAR1"}) {
    std::ofstream(diann) << bad;
    bool threw = false;
    try { read_labels({diann}, 0.01); } catch (const std::runtime_error&) { threw = true; }
    CHECK(threw);
  }
  std::remove(diann.c_str());
  std::remove(sn.c_str());
}

TEST(qc_network_learns_what_a_line_cannot) {
  // right peak groups: two features with the same sign; a third is constant and must be left out of the model
  Rng rng(3);
  TrainingRows t;
  t.d = static_cast<int>(qc_feature_default().size());
  for (int k = 0; k < 20000; ++k) {
    std::vector<float> x(t.d, 1.f);
    x[0] = static_cast<float>(rng.normal());
    x[1] = static_cast<float>(5 + 3 * rng.normal());
    t.y.push_back(x[0] * (x[1] - 5) > 0);
    if (k % 50 == 0) x[0] = std::numeric_limits<float>::quiet_NaN();
    t.x.insert(t.x.end(), x.begin(), x.end());
  }
  const TrainingRows rows = t;
  const QcModel m = train_qc_network(t, rows, 40, 1);
  CHECK(m.features.size() == 2);
  int right = 0;
  std::vector<float> row(kNumFeatures, 0.f);
  for (int64_t r = 0; r < rows.size(); ++r) {
    for (int j = 0; j < 2; ++j) row[m.features[j]] = rows.x[r * rows.d + j];
    right += (m.logit(row.data()) > 0) == (rows.y[r] == 1);
  }
  CHECK(right > 0.95 * rows.size());

  TrainingRows a = rows, b = rows;  // the number of threads does not matter
  const QcModel many = train_qc_network(a, {}, 1, 1);
#ifdef _OPENMP
  const int threads = omp_get_max_threads();
  omp_set_num_threads(1);
#endif
  const QcModel one = train_qc_network(b, {}, 1, 1);
#ifdef _OPENMP
  omp_set_num_threads(threads);
#endif
  CHECK(one.layers[0].w == many.layers[0].w);
}

TEST(qc_train_end_to_end) {
  // four runs of one sample; the reports are the simulation's truth, so every count below is checked against it
  namespace fs = std::filesystem;
  const fs::path dir = "test_qc_train";
  fs::remove_all(dir);
  fs::create_directories(dir);
  auto proteome = random_proteome(240, 300, 5);
  DigestParams dp;
  dp.var_mods = {"none"};
  FragmentParams fp;
  Library sample = digest({proteome.begin(), proteome.begin() + 120}, dp), lib = digest(proteome, dp);
  HeuristicPredictor().predict(sample, fp);
  HeuristicPredictor().predict(lib, fp);
  add_decoys(lib, fp);
  flatten(lib, FlattenParams{});
  QcTrainParams p;
  {
    std::ofstream f(dir / "foreign.fasta");  // proteins that are in the library but in no run
    for (size_t k = 120; k < proteome.size(); ++k) f << '>' << proteome[k].accession << '\n' << proteome[k].sequence << '\n';
  }
  std::ofstream diann(dir / "report.tsv"), sn(dir / "sn.tsv");
  diann << "Run\tPrecursor.Id\tQ.Value\tRT\n";
  sn << "R.FileName\tEG.PrecursorId\tEG.Qvalue\tEG.ApexRT\n";
  std::unordered_map<std::string, int> truth;
  for (int k = 0; k < 4; ++k) {
    SimParams s;
    s.seed = 20 + k;
    s.gradient_min = 10;
    s.present_fraction = 0.6;
    s.rt_noise = 0.003;
    s.ppm_offset = k - 1.5;
    std::vector<uint8_t> present;
    RawRun raw = simulate_run(sample, s, &present);
    const std::string name = "run" + std::to_string(k), path = (dir / (name + ".mzML")).string();
    write_mzml(path, raw);
    p.runs.push_back(path);
    for (int64_t i = 0; i < sample.size(); ++i) {
      if (!present[i]) continue;
      if (k == 3) truth[sample.sequence[i] + std::to_string(sample.charge[i])] = 1;
      const double x = sample.rt[i], rt = 10 * (0.05 + 0.9 * (x + 0.12 * std::sin(3.14159265358979 * x)));  // as simulate_run
      diann << name << '\t' << diann_style(sample.sequence[i]) << int(sample.charge[i]) << "\t0.001\t" << rt << '\n';
      if (i % 20) sn << name << "\t_" << sample.sequence[i] << "_." << int(sample.charge[i]) << "\t0.001\t" << rt << '\n';
    }
  }
  diann.close();
  sn.close();
  p.reports = {(dir / "report.tsv").string(), (dir / "sn.tsv").string()};
  p.entrapment_fasta = (dir / "foreign.fasta").string();
  p.out_dir = (dir / "out").string();
  p.label = "test";
  p.version = "test";
  p.test_runs = {"*3"};
  p.min_frac = 0.3;
  p.epochs = 8;
  p.rt_tol = 0.15;
  p.search.stage2_q = 0;  // the calibration's boosted trees take most of the time and change nothing here

  // two jobs extract the runs, the last call trains; a changed setting makes the files stale
  p.jobs = 2;
  CHECK(qc_train(lib, p).extracted == 2);
  CHECK(!fs::exists(dir / "out" / "model.fdqc"));
  p.job = 1;
  CHECK(qc_train(lib, p).extracted == 2);
  p.job = 0;
  p.jobs = 1;
  const QcTrainResult r = qc_train(lib, p);
  CHECK(r.extracted == 0);
  CHECK(r.test.size() == 1 && r.test[0].run == "run3");
  CHECK(r.test[0].entrapment_fdp < 0.02);
  CHECK(r.model.reference.size() >= 10);
  CHECK(r.model.info_value("training_run_names") == "run0,run1,run2");
  CHECK(!r.model.info_value("entrapment").empty());

  // the files, as `fastdia qc` uses them, on the run the model never saw
  const Library panel = load_library((dir / "out" / "panel.fdlib").string());
  const QcModel m = load_qc_model((dir / "out" / "model.fdqc").string());
  const RawRun raw = read_run(p.runs[3]);
  const DiaRun run = index_run(raw, IndexParams{});
  SearchParams sp = p.search;
  sp.qc_model = &m;
  Calibration cal;
  const RunResult q = search_run(panel, run, sp, &cal);
  int64_t ids = 0, wrong = 0, there = 0;
  for (int64_t i = 0; i < panel.size(); ++i) {
    if (panel.decoy[i]) continue;
    const bool real = truth.count(panel.sequence[i] + std::to_string(panel.charge[i])) > 0;
    there += real;
    if (q.qvalue[i] > 0.01) continue;
    ++ids;
    wrong += !real;
  }
  std::cerr << "  run3: " << ids << " precursors, " << wrong << " wrong, " << there << " in the sample and the panel\n";
  CHECK(ids == r.test[0].precursors);  // training reports exactly what `fastdia qc` finds
  CHECK(ids > 0.8 * there);
  CHECK(wrong < 0.03 * ids);

  const auto metrics = qc_metrics(panel, run, cal, q, raw_stats(raw), 0.01);
  CHECK(metrics[0].first == "precursors" && metrics[0].second == ids);
  for (const auto& kv : metrics)
    if (kv.first == "ms2_ppm_median") CHECK_NEAR(kv.second, 1.5, 0.5);
  const std::string json = (dir / "qc.json").string();
  QcModel far = m;
  far.reference = {{"precursors", 10.0 * ids, 1.0}};  // must be flagged
  CHECK(write_qc_json(json, "B", "b.mzML", "m.fdqc", &far, metrics, {{"total", 1.0}}) == 1);
  std::stringstream ss;
  ss << std::ifstream(json).rdbuf();
  CHECK(ss.str().find("\"status\": \"check\"") != std::string::npos);
  fs::remove_all(dir);
}
