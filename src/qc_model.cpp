// HeLa QC mode: the frozen scoring network (see qc_model.hpp). Written fresh for fastdia.
#include "fastdia/qc_model.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace fastdia {

std::string QcModel::info_value(const std::string& key) const {
  for (const auto& kv : info)
    if (kv.size() > key.size() && kv.compare(0, key.size(), key) == 0 && kv[key.size()] == '=')
      return kv.substr(key.size() + 1);
  return "";
}

void QcModel::check() const {
  const size_t n = features.size();
  if (n == 0) throw std::runtime_error("QC model has no features");
  if (mean.size() != n || sd.size() != n) throw std::runtime_error("QC model: feature statistics do not match");
  for (int f : features)
    if (f < 0 || f >= kNumFeatures || !qc_feature_allowed(f))
      throw std::runtime_error(std::string("QC model uses a feature the QC mode does not compute: ") + feature_name(f));
  if (layers.empty()) throw std::runtime_error("QC model has no layers");
  int width = static_cast<int>(n);
  for (const auto& l : layers) {
    if (l.in != width || l.out <= 0 || l.w.size() != size_t(l.in) * l.out || l.b.size() != size_t(l.out))
      throw std::runtime_error("QC model: layer shapes do not chain");
    width = l.out;
  }
  if (width != 1) throw std::runtime_error("QC model: the last layer must have one output");
}

double QcModel::logit(const float* row) const {
  // per-thread scratch, swapped per layer
  thread_local std::vector<float> a, b;
  a.resize(features.size());
  for (size_t j = 0; j < features.size(); ++j) {
    float x = row[features[j]];
    if (!std::isfinite(x)) x = mean[j];
    a[j] = (x - mean[j]) / sd[j];
  }
  for (const auto& l : layers) {
    b.assign(l.out, 0.f);
    for (int o = 0; o < l.out; ++o) {
      const float* w = l.w.data() + size_t(o) * l.in;
      float s = l.b[o];
      for (int i = 0; i < l.in; ++i) s += w[i] * a[i];
      b[o] = (l.relu && s < 0.f) ? 0.f : s;
    }
    a.swap(b);
  }
  return a[0];
}

int feature_by_name(const std::string& name) {
  for (int f = 0; f < kNumFeatures; ++f)
    if (name == feature_name(f)) return f;
  return -1;
}

bool qc_feature_allowed(int f) {
  switch (f) {
    case kMassErrSigned: case kMs1PpmSigned:                      // calibration data
    case kProtEvidence: case kProtAbundDev: case kProtGraded:     // need a first classification
    case kRatioDev: case kRatioAbsDev: case kWidthDev:
      return false;
    default:
      return f >= 0 && f < kNumFeatures;
  }
}

std::vector<int> qc_feature_default() {
  std::vector<int> v;
  for (int f = 0; f < kNumFeatures; ++f)
    if (qc_feature_allowed(f) && is_classifier_feature(f)) v.push_back(f);
  return v;
}

namespace {

std::string next_word(std::istream& in, const char* what) {
  std::string w;
  if (!(in >> w)) throw std::runtime_error(std::string("QC model file ends early (expected ") + what + ")");
  return w;
}

void expect(std::istream& in, const std::string& word) {
  const std::string w = next_word(in, word.c_str());
  if (w != word) throw std::runtime_error("QC model file: expected '" + word + "', found '" + w + "'");
}

template <class T>
T read_num(std::istream& in, const char* what) {
  T v;
  if (!(in >> v)) throw std::runtime_error(std::string("QC model file: bad number for ") + what);
  return v;
}

}  // namespace

QcModel load_qc_model(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open QC model " + path);
  expect(in, "fastdia-qc-model");
  const int version = read_num<int>(in, "version");
  if (version != 1) throw std::runtime_error("QC model " + path + ": unsupported version " + std::to_string(version));
  QcModel m;
  std::string w = next_word(in, "features");
  while (w == "info") {
    std::string line;
    std::getline(in, line);
    const size_t s = line.find_first_not_of(" \t");
    m.info.push_back(s == std::string::npos ? "" : line.substr(s));
    w = next_word(in, "features");
  }
  if (w != "features") throw std::runtime_error("QC model file: expected 'features', found '" + w + "'");
  const int n = read_num<int>(in, "feature count");
  for (int j = 0; j < n; ++j) {
    const std::string name = next_word(in, "feature name");
    const int f = feature_by_name(name);
    if (f < 0) throw std::runtime_error("QC model " + path + " uses feature '" + name + "', unknown to this fastdia");
    m.features.push_back(f);
    m.mean.push_back(read_num<float>(in, "mean"));
    const float sd = read_num<float>(in, "sd");
    m.sd.push_back(sd > 0 ? sd : 1.f);
  }
  expect(in, "layers");
  const int L = read_num<int>(in, "layer count");
  for (int k = 0; k < L; ++k) {
    expect(in, "layer");
    QcLayer l;
    l.in = read_num<int>(in, "layer inputs");
    l.out = read_num<int>(in, "layer outputs");
    const std::string act = next_word(in, "activation");
    if (act != "relu" && act != "linear") throw std::runtime_error("QC model: unknown activation " + act);
    l.relu = act == "relu";
    if (l.in <= 0 || l.out <= 0 || l.in > 100000 || l.out > 100000) throw std::runtime_error("QC model: bad layer size");
    l.w.resize(size_t(l.in) * l.out);
    for (auto& v : l.w) v = read_num<float>(in, "weight");
    l.b.resize(l.out);
    for (auto& v : l.b) v = read_num<float>(in, "bias");
    m.layers.push_back(std::move(l));
  }
  w = next_word(in, "reference or end");
  if (w == "reference") {
    const int r = read_num<int>(in, "reference count");
    for (int k = 0; k < r; ++k) {
      QcReference ref;
      ref.metric = next_word(in, "metric");
      ref.median = read_num<double>(in, "median");
      ref.mad = read_num<double>(in, "mad");
      m.reference.push_back(ref);
    }
    w = next_word(in, "end");
  }
  if (w != "end") throw std::runtime_error("QC model file: expected 'end', found '" + w + "'");
  m.check();
  return m;
}

void save_qc_model(const std::string& path, const QcModel& m) {
  m.check();
  std::ofstream o(path);
  if (!o) throw std::runtime_error("cannot write " + path);
  char buf[64];
  auto num = [&](double v) { std::snprintf(buf, sizeof buf, "%.9g", v); return std::string(buf); };
  o << "fastdia-qc-model 1\n";
  for (const auto& kv : m.info) o << "info " << kv << '\n';
  o << "features " << m.features.size() << '\n';
  for (size_t j = 0; j < m.features.size(); ++j)
    o << feature_name(m.features[j]) << ' ' << num(m.mean[j]) << ' ' << num(m.sd[j]) << '\n';
  o << "layers " << m.layers.size() << '\n';
  for (const auto& l : m.layers) {
    o << "layer " << l.in << ' ' << l.out << ' ' << (l.relu ? "relu" : "linear") << '\n';
    for (int r = 0; r < l.out; ++r) {
      for (int i = 0; i < l.in; ++i) o << (i ? " " : "") << num(l.w[size_t(r) * l.in + i]);
      o << '\n';
    }
    for (int r = 0; r < l.out; ++r) o << (r ? " " : "") << num(l.b[r]);
    o << '\n';
  }
  if (!m.reference.empty()) {
    o << "reference " << m.reference.size() << '\n';
    for (const auto& r : m.reference) o << r.metric << ' ' << num(r.median) << ' ' << num(r.mad) << '\n';
  }
  o << "end\n";
}

FdrResult qc_classify(const QcModel& m, const Scores& s, const Candidates& c, int64_t n_queries,
                      const uint8_t* query_is_decoy) {
  FdrResult f;
  f.cand_score.resize(s.n);
#pragma omp parallel for schedule(static)
  for (int64_t k = 0; k < s.n; ++k)
    f.cand_score[k] = static_cast<float>(m.logit(s.features.data() + k * kNumFeatures));
  f.best.assign(n_queries, -1);
  for (int64_t k = 0; k < s.n; ++k) {
    const int64_t i = c.query[k];
    if (f.best[i] < 0 || f.cand_score[k] > f.cand_score[f.best[i]]) f.best[i] = k;
  }
  std::vector<float> sc;
  std::vector<uint8_t> dec;
  std::vector<int64_t> rows;
  for (int64_t i = 0; i < n_queries; ++i)
    if (f.best[i] >= 0) { sc.push_back(f.cand_score[f.best[i]]); dec.push_back(query_is_decoy[i]); rows.push_back(i); }
  const auto q = qvalues(sc, dec);
  f.qvalue.assign(n_queries, 1.f);
  for (size_t k = 0; k < rows.size(); ++k) f.qvalue[rows[k]] = q[k];
  return f;
}

}  // namespace fastdia
