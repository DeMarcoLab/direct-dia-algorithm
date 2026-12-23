#include "fastdia/qc_train.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include "fastdia/library_io.hpp"
#include "fastdia/progress.hpp"

namespace fastdia {
namespace fs = std::filesystem;

namespace {

const double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr int kNegativesPerPositive = 5;

double median(std::vector<double> v) {
  if (v.empty()) return kNaN;
  std::sort(v.begin(), v.end());
  const size_t m = v.size() / 2;
  return v.size() % 2 ? v[m] : 0.5 * (v[m - 1] + v[m]);
}

uint64_t hash_bytes(const void* data, size_t n, uint64_t h) {  // FNV-1a
  const auto* p = static_cast<const unsigned char*>(data);
  for (size_t i = 0; i < n; ++i) h = (h ^ p[i]) * 1099511628211ull;
  return h;
}
template <class T>
uint64_t hash_value(const T& v, uint64_t h) { return hash_bytes(&v, sizeof v, h); }
template <class T>
uint64_t hash_vector(const std::vector<T>& v, uint64_t h) { return hash_bytes(v.data(), v.size() * sizeof(T), h); }
uint64_t hash_string(const std::string& s, uint64_t h) { return hash_bytes(s.c_str(), s.size() + 1, h); }
constexpr uint64_t kHashStart = 14695981039346656037ull;

template <class T>
void shuffle(std::vector<T>& v, std::mt19937_64& rng) {  // own index draw: the same order on every platform
  for (size_t k = v.size(); k > 1; --k) std::swap(v[k - 1], v[rng() % k]);
}

bool matches(const char* pattern, const char* s) {  // * and ?
  if (!*pattern) return !*s;
  if (*pattern == '*') return matches(pattern + 1, s) || (*s && matches(pattern, s + 1));
  return *s && (*pattern == '?' || *pattern == *s) && matches(pattern + 1, s + 1);
}
bool matches_any(const std::vector<std::string>& patterns, const std::string& s) {
  return std::any_of(patterns.begin(), patterns.end(), [&](const std::string& p) { return matches(p.c_str(), s.c_str()); });
}

}  // namespace

std::string qc_run_name(const std::string& path) {
  std::string s = path.substr(path.find_last_of("/\\") + 1);
  for (bool more = true; more;) {
    more = false;
    for (const char* ext : {".mzml", ".raw", ".gz", ".d", ".dia"}) {
      const size_t n = std::strlen(ext);
      if (s.size() <= n) continue;
      std::string end = s.substr(s.size() - n);
      for (char& c : end) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
      if (end == ext) { s.resize(s.size() - n); more = true; }
    }
  }
  return s;
}

// ---------------------------------------------------------------- search reports

namespace {

struct Dialect {
  const char* name;
  const char* id;
  std::vector<const char*> run, q, rt, decoy;  // first match wins
};
const std::vector<Dialect>& dialects() {
  static const std::vector<Dialect> d = {
      {"DIA-NN", "Precursor.Id", {"Run"}, {"Q.Value"}, {"RT"}, {"Decoy"}},
      {"Spectronaut", "EG.PrecursorId", {"R.FileName", "R.Label"}, {"EG.Qvalue"},
       {"EG.ApexRT", "EG.RTEmpirical", "EG.MeanApexRT"}, {"EG.IsDecoy"}},
      {"fastdia", "precursor_id", {"run"}, {"qvalue"}, {"rt_obs"}, {"decoy"}}};
  return d;
}

// One precursor name for all programs: "_PEPC[Carbamidomethyl (C)]K_.2" and "PEPC(UniMod:4)K2" -> "PEPC(UniMod:4)K2".
// "" if it has a modification that fastdia does not know.
std::string common_id(const std::string& s, bool spectronaut) {
  const size_t z = s.find_last_not_of("0123456789") + 1;
  if (z == 0 || z >= s.size()) return "";
  std::string seq = s.substr(0, z), out;
  if (spectronaut)  // writes carbamidomethyl only where the search had it; cysteine is always alkylated here
    for (size_t k = 0, depth = 0; k < seq.size(); ++k) {
      if (seq[k] == '[') ++depth;
      if (seq[k] == ']' && depth) --depth;
      if (seq[k] == 'C' && !depth && (k + 1 == seq.size() || seq[k + 1] != '[')) seq.insert(k + 1, "[Carbamidomethyl (C)]");
    }
  return parse_modified_sequence(seq, out) ? diann_style(out) + s.substr(z) : "";
}

double number(const std::string& s, const std::string& path) {
  if (s.empty()) return kNaN;
  char* end = nullptr;
  const double v = std::strtod(s.c_str(), &end);
  if (*end) throw std::runtime_error(path + ": '" + s + "' is not a number (reports need a decimal point, not a comma)");
  return v;
}

}  // namespace

Labels read_labels(const std::vector<std::string>& reports, double q_max) {
  Labels out;
  std::unordered_map<std::string, int32_t> index;                       // precursor -> index in out.id
  for (const auto& path : reports) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::string line;
    std::getline(in, line);
    if (line.compare(0, 4, "PAR1") == 0)
      throw std::runtime_error(path + " is a .parquet file; convert it to .tsv first (docs/qc-training.md)");
    if (line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
    const char sep = line.find('\t') != std::string::npos ? '\t' : ',';
    const auto head = split_row(line, sep);
    auto column = [&](const std::vector<const char*>& names) {
      for (const char* n : names) {
        const auto it = std::find(head.begin(), head.end(), n);
        if (it != head.end()) return static_cast<int>(it - head.begin());
      }
      return -1;
    };
    const Dialect* d = nullptr;
    for (const auto& x : dialects())
      if (!d && column({x.id}) >= 0) d = &x;
    if (!d) throw std::runtime_error(path + " is not a DIA-NN, Spectronaut or fastdia report");
    const int c_id = column({d->id}), c_run = column(d->run), c_q = column(d->q), c_rt = column(d->rt), c_dec = column(d->decoy);
    if (c_q < 0 || c_rt < 0)
      throw std::runtime_error(path + ": no " + (c_q < 0 ? d->q[0] : d->rt[0]) + " column");
    const bool spectronaut = std::strcmp(d->name, "Spectronaut") == 0;
    const std::string only_run = qc_run_name(path);
    std::unordered_map<std::string, int32_t> raw;                       // as written -> index in out.id, -1 = skipped
    std::map<std::string, std::unordered_map<int32_t, float>> found;    // the first row of a precursor counts
    int64_t rows = 0, unknown = 0;
    while (std::getline(in, line)) {
      if (line.empty() || line == "\r") continue;
      const auto f = split_row(line, sep);
      if (f.size() != head.size()) throw std::runtime_error(path + ": a row has " + std::to_string(f.size()) +
                                                            " columns instead of " + std::to_string(head.size()) + " (cut off?)");
      if (!(number(f[c_q], path) <= q_max)) continue;
      if (c_dec >= 0 && (f[c_dec] == "1" || f[c_dec] == "True" || f[c_dec] == "TRUE" || f[c_dec] == "true")) continue;
      const auto r = raw.emplace(f[c_id], -1);
      if (r.second) {
        const std::string id = common_id(f[c_id], spectronaut);
        if (!id.empty()) {
          const auto e = index.emplace(id, static_cast<int32_t>(out.id.size()));
          if (e.second) out.id.push_back(id);
          r.first->second = e.first->second;
        }
      }
      if (r.first->second < 0) { ++unknown; continue; }
      const double rt = number(f[c_rt], path);
      if (!std::isfinite(rt)) continue;
      found[c_run >= 0 ? qc_run_name(f[c_run]) : only_run].emplace(r.first->second, static_cast<float>(rt));
      ++rows;
    }
    for (const auto& r : found) {
      std::vector<std::pair<int32_t, float>> v(r.second.begin(), r.second.end());
      std::sort(v.begin(), v.end());
      out.runs[r.first].push_back(std::move(v));
    }
    progress::Log() << path << ": " << d->name << " report, " << progress::count(rows) << " precursors in " << found.size()
                    << " runs" << (unknown ? "; " + progress::count(unknown) + " with an unknown modification left out" : "");
  }
  return out;
}

// ---------------------------------------------------------------- the network

namespace {

struct Net {
  std::vector<int> size;                    // d, 64, 32, 1
  std::vector<std::vector<float>> par;      // W (in x out, input-major) and b of every layer, alternating
  int layers() const { return static_cast<int>(size.size()) - 1; }
};

struct Chunk {  // work space of a block of rows
  std::vector<std::vector<float>> grad, act;
  std::vector<float> d, up;
  double loss = 0;
};

// Loss and gradient over rows idx[0..n). An AVX2 copy is chosen at run time where the compiler can (see dense() in
// fdr.cpp); without FMA the results are identical.
#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__) && defined(__linux__)
__attribute__((target_clones("avx2", "default")))
#endif
void backprop(const Net& net, const TrainingRows& t, const int64_t* idx, int64_t n, const float* weight, bool gradient, Chunk& c) {
  const int L = net.layers();
  c.loss = 0;
  c.act.resize(L + 1);
  for (int k = 0; k <= L; ++k) c.act[k].resize(net.size[k]);
  if (gradient) {
    c.grad.resize(net.par.size());
    for (size_t k = 0; k < net.par.size(); ++k) c.grad[k].assign(net.par[k].size(), 0.f);
  }
  for (int64_t r = 0; r < n; ++r) {
    std::memcpy(c.act[0].data(), &t.x[idx[r] * t.d], t.d * sizeof(float));
    for (int k = 0; k < L; ++k) {
      const int ni = net.size[k], no = net.size[k + 1];
      const float* a = c.act[k].data();
      float* y = c.act[k + 1].data();
      const float* b = net.par[2 * k + 1].data();
      for (int j = 0; j < no; ++j) y[j] = b[j];
      for (int i = 0; i < ni; ++i) {
        const float ai = a[i];
        const float* w = net.par[2 * k].data() + size_t(i) * no;
        for (int j = 0; j < no; ++j) y[j] += w[j] * ai;
      }
      if (k + 1 < L)
        for (int j = 0; j < no; ++j) y[j] = y[j] > 0.f ? y[j] : 0.f;
    }
    const uint8_t label = t.y[idx[r]];
    const double z = c.act[L][0], s = label ? -z : z;                   // loss = log(1 + e^s)
    c.loss += s > 0 ? s + std::log1p(std::exp(-s)) : std::log1p(std::exp(s));
    if (!gradient) continue;
    c.d.assign(1, static_cast<float>((1 / (1 + std::exp(-z)) - label) * weight[label]));
    for (int k = L - 1; k >= 0; --k) {
      const int ni = net.size[k], no = net.size[k + 1];
      const float* a = c.act[k].data();
      const float* d = c.d.data();
      c.up.assign(ni, 0.f);
      for (int i = 0; i < ni; ++i) {
        const float ai = a[i];
        if (k && ai <= 0.f) continue;                                   // a ReLU unit that is off passes nothing on
        float* g = c.grad[2 * k].data() + size_t(i) * no;
        for (int j = 0; j < no; ++j) g[j] += d[j] * ai;
        if (!k) continue;
        const float* w = net.par[2 * k].data() + size_t(i) * no;
        float u = 0;
        for (int j = 0; j < no; ++j) u += d[j] * w[j];
        c.up[i] = u;
      }
      for (int j = 0; j < no; ++j) c.grad[2 * k + 1][j] += d[j];
      c.d.swap(c.up);
    }
  }
}

double mean_loss(const Net& net, const TrainingRows& t) {
  const int64_t n = std::min<int64_t>(t.size(), 200000), block = 4096;
  if (!n) return kNaN;
  std::vector<int64_t> idx(n);
  for (int64_t k = 0; k < n; ++k) idx[k] = k * t.size() / n;            // spread over all runs
  std::vector<double> part((n + block - 1) / block);
#pragma omp parallel
  {
    Chunk c;
#pragma omp for schedule(dynamic)
    for (int64_t b = 0; b < static_cast<int64_t>(part.size()); ++b) {
      backprop(net, t, &idx[b * block], std::min(block, n - b * block), nullptr, false, c);
      part[b] = c.loss;
    }
  }
  return std::accumulate(part.begin(), part.end(), 0.0) / static_cast<double>(n);
}

}  // namespace

QcModel train_qc_network(TrainingRows& train, const TrainingRows& test_in, int epochs, uint64_t seed) {
  const std::vector<int> features = qc_feature_default();
  const int64_t n = train.size();
  const int d = train.d;
  if (d != static_cast<int>(features.size())) throw std::runtime_error("training rows have the wrong features");
  const double n_pos = std::accumulate(train.y.begin(), train.y.end(), 0.0);
  if (n_pos < 1 || n_pos == static_cast<double>(n)) throw std::runtime_error("training needs right and wrong peak groups");

  // standardise; a value that is missing becomes the mean, as in QcModel::logit
  std::vector<double> mean(d), sd(d);
#pragma omp parallel for schedule(static)
  for (int j = 0; j < d; ++j) {
    double s = 0, s2 = 0;
    int64_t m = 0;
    for (int64_t r = 0; r < n; ++r)
      if (const float v = train.x[r * d + j]; std::isfinite(v)) { s += v; ++m; }
    mean[j] = m ? s / static_cast<double>(m) : 0;
    for (int64_t r = 0; r < n; ++r)
      if (const double v = train.x[r * d + j]; std::isfinite(v)) s2 += (v - mean[j]) * (v - mean[j]);
    sd[j] = std::sqrt(s2 / static_cast<double>(n));
  }
  QcModel m;
  std::vector<int> col;
  for (int j = 0; j < d; ++j) {
    if (!(sd[j] > 1e-8)) continue;
    col.push_back(j);
    m.features.push_back(features[j]);
    m.mean.push_back(static_cast<float>(mean[j]));
    m.sd.push_back(static_cast<float>(sd[j]));
  }
  const int nf = static_cast<int>(col.size());
  auto standardise = [&](TrainingRows& t) {                             // in place: nf <= d, so no row is overwritten early
    for (int64_t r = 0; r < t.size(); ++r)
      for (int j = 0; j < nf; ++j) {
        const float v = t.x[r * d + col[j]];
        t.x[r * nf + j] = std::isfinite(v) ? (v - m.mean[j]) / m.sd[j] : 0.f;
      }
    t.x.resize(t.size() * nf);
    t.d = nf;
  };
  standardise(train);
  TrainingRows test = test_in;
  standardise(test);

  std::mt19937_64 rng(seed);
  Net net;
  net.size = {nf, 64, 32, 1};
  for (int k = 0; k < net.layers(); ++k) {
    std::vector<float> w(size_t(net.size[k]) * net.size[k + 1]);
    const double scale = std::sqrt(6.0 / net.size[k]);                  // He initialisation, uniform
    for (auto& v : w) v = static_cast<float>(scale * (2.0 * static_cast<double>(rng() >> 11) * 0x1.0p-53 - 1.0));
    net.par.push_back(std::move(w));
    net.par.emplace_back(net.size[k + 1], 0.f);
  }
  std::vector<std::vector<float>> mom, var;
  for (const auto& p : net.par) { mom.emplace_back(p.size(), 0.f); var.emplace_back(p.size(), 0.f); }

  const int64_t batch = 4096, block = 256;                              // fixed blocks: the sums do not depend on the threads
  const float weight[2] = {static_cast<float>(0.5 * static_cast<double>(n) / (static_cast<double>(n) - n_pos)),
                           static_cast<float>(0.5 * static_cast<double>(n) / n_pos)};
  const float lr = 1e-3f, l2 = 1e-5f, b1 = 0.9f, b2 = 0.999f, eps = 1e-8f;
  std::vector<int64_t> order(n);
  std::iota(order.begin(), order.end(), int64_t{0});
  std::vector<Chunk> chunk(batch / block);
  double c1 = 1, c2 = 1;
  for (int ep = 1; ep <= epochs; ++ep) {
    shuffle(order, rng);
    for (int64_t s = 0; s < n; s += batch) {
      const int64_t e = std::min(n, s + batch), blocks = (e - s + block - 1) / block;
#pragma omp parallel for schedule(static)
      for (int64_t b = 0; b < blocks; ++b)
        backprop(net, train, &order[s + b * block], std::min(block, e - s - b * block), weight, true, chunk[b]);
      double sum_w = 0;
      for (int64_t k = s; k < e; ++k) sum_w += weight[train.y[order[k]]];
      const float inv = static_cast<float>(1 / sum_w);
      c1 *= b1;
      c2 *= b2;
      const float f1 = static_cast<float>(1 / (1 - c1)), f2 = static_cast<float>(1 / (1 - c2));
      for (size_t k = 0; k < net.par.size(); ++k) {
        const float decay = k % 2 ? 0.f : l2;
        for (int64_t b = 1; b < blocks; ++b)
          for (size_t i = 0; i < net.par[k].size(); ++i) chunk[0].grad[k][i] += chunk[b].grad[k][i];
        for (size_t i = 0; i < net.par[k].size(); ++i) {
          const float g = chunk[0].grad[k][i] * inv + decay * net.par[k][i];
          mom[k][i] = b1 * mom[k][i] + (1 - b1) * g;
          var[k][i] = b2 * var[k][i] + (1 - b2) * g * g;
          net.par[k][i] -= lr * mom[k][i] * f1 / (std::sqrt(var[k][i] * f2) + eps);
        }
      }
    }
    auto log = progress::Log();
    log << "epoch " << ep << " of " << epochs << ": training loss " << mean_loss(net, train);
    if (test.size()) log << ", test loss " << mean_loss(net, test);
  }

  for (int k = 0; k < net.layers(); ++k) {
    QcLayer l;
    l.in = net.size[k];
    l.out = net.size[k + 1];
    l.relu = k + 1 < net.layers();
    for (int o = 0; o < l.out; ++o)
      for (int i = 0; i < l.in; ++i) l.w.push_back(net.par[2 * k][size_t(i) * l.out + o]);
    l.b = net.par[2 * k + 1];
    m.layers.push_back(std::move(l));
  }
  m.info = {"training_rows=" + std::to_string(n) + " (" + std::to_string(static_cast<int64_t>(n_pos)) + " right peak groups)",
            "layers=" + std::to_string(nf) + "-64-32-1 epochs=" + std::to_string(epochs) + " seed=" + std::to_string(seed)};
  m.check();
  return m;
}

std::vector<QcReference> qc_reference(const std::vector<std::vector<std::pair<std::string, double>>>& runs) {
  // smallest spread per metric: absolute where the unit gives one, else (0) 5% of the median
  static const std::vector<std::pair<const char*, double>> monitored = {
      {"precursors", 0}, {"peptides", 0}, {"protein_groups", 0}, {"genes", 0}, {"panel_fraction", 0},
      {"ms2_ppm_median", 0.5}, {"ms2_ppm_mad", 0.2}, {"ms1_ppm_median", 0.5}, {"rt_abs_err_median_min", 0.02},
      {"rt_at_lib_50_min", 0.2}, {"fwhm_median_s", 0.3}, {"quantity_log10_median", 0.05}, {"ms1_tic_log10", 0.05},
      {"ms2_tic_log10", 0.05}};
  std::vector<QcReference> out;
  for (const auto& m : monitored) {
    std::vector<double> v;
    for (const auto& r : runs)
      for (const auto& kv : r)
        if (kv.first == m.first && std::isfinite(kv.second)) v.push_back(kv.second);
    if (v.size() < 3) continue;
    QcReference ref;
    ref.metric = m.first;
    ref.median = median(v);
    for (double& x : v) x = std::abs(x - ref.median);
    ref.mad = std::max(median(v), (m.second > 0 ? m.second : 0.05 * std::abs(ref.median)) / 1.4826);
    out.push_back(ref);
  }
  return out;
}

// ---------------------------------------------------------------- everything

namespace {

// Targets whose proteins are all in the foreign proteome.
std::vector<uint8_t> foreign_targets(const Library& lib, const std::unordered_set<std::string>& accessions) {
  std::vector<uint8_t> prot(lib.protein_names.size()), out(lib.size(), 0);
  for (size_t k = 0; k < prot.size(); ++k) prot[k] = accessions.count(uniprot_accession(lib.protein_names[k])) > 0;
  for (int64_t i = 0; i < lib.size(); ++i) {
    bool all = !lib.decoy[i] && lib.prot_stop[i] > lib.prot_start[i];
    for (int64_t k = lib.prot_start[i]; all && k < lib.prot_stop[i]; ++k) all = prot[lib.prot_ids[k]];
    out[i] = all;
  }
  return out;
}

std::string row_id(const Library& lib, int64_t i) { return diann_style(lib.sequence[i]) + std::to_string(int(lib.charge[i])); }

// What a run contributes: its calibration (searching it again with the model then takes a second or two) and its
// labelled peak groups.
struct RunData {
  Calibration cal;
  TrainingRows rows;
};

struct File {  // binary, for this machine only
  std::fstream f;
  bool writing;
  File(const std::string& path, bool write)
      : f(path, std::ios::binary | (write ? std::ios::out | std::ios::trunc : std::ios::in)), writing(write) {}
  void bytes(void* p, size_t n) {
    if (writing) f.write(static_cast<const char*>(p), static_cast<std::streamsize>(n));
    else f.read(static_cast<char*>(p), static_cast<std::streamsize>(n));
  }
  template <class T>
  void value(T& v) { bytes(&v, sizeof v); }
  template <class T>
  void vector(std::vector<T>& v) {
    uint64_t n = v.size();
    value(n);
    if (!f) return;
    if (!writing) v.resize(n);
    bytes(v.data(), n * sizeof(T));
  }
};

// Reads or writes the file of a run; false if it is missing, incomplete or made with another key.
bool run_file(const std::string& path, bool write, uint64_t key, RunData& r) {
  File f(path, write);
  uint64_t k = key, end = ~key;
  f.value(k);
  if (!f.f || k != key) return false;
  Calibration& c = r.cal;
  f.vector(c.rt.x); f.vector(c.rt.y); f.vector(c.rt_corr);
  for (double* v : {&c.rt_tol, &c.ppm_offset, &c.ppm_tol, &c.ms1_ppm_offset, &c.ms1_ppm_tol}) f.value(*v);
  f.value(c.n_ids); f.value(c.rounds);
  f.value(r.rows.d); f.vector(r.rows.x); f.vector(r.rows.y);
  f.value(end);
  f.f.flush();
  return f.f.good() && end == ~key;
}

// Peak groups of one run. Right: the one closest to the reported RT, within rt_tol. Wrong: every one of a decoy, and
// those of a reported precursor more than 3 rt_tol away. Left out: precursors no report (or not all of them) has, which
// may be real, and entrapment precursors. Keeps kNegativesPerPositive wrong ones per right one.
RunData extract(const Library& panel, const std::vector<uint8_t>& foreign, const DiaRun& run,
                const std::unordered_map<std::string, float>& rt, const QcTrainParams& p, uint64_t key) {
  RunData out;
  out.cal = calibrate(panel, run, p.search);
  SearchParams sp = p.search;
  sp.score_only = true;
  const RunResult r = search(panel, run, out.cal, sp);
  std::vector<float> want(panel.size(), std::numeric_limits<float>::quiet_NaN());
  std::vector<double> best(panel.size(), p.rt_tol);
  for (int64_t i = 0; i < panel.size(); ++i) {
    if (panel.decoy[i] || foreign[i]) continue;
    const auto it = rt.find(row_id(panel, i));
    if (it != rt.end()) want[i] = it->second;
  }
  auto dist = [&](int64_t k) { return std::abs(run.rt_of_cycle(r.candidates.apex[k]) - want[r.candidates.query[k]]); };
  for (int64_t k = 0; k < r.scores.n; ++k)
    if (const double x = dist(k); x < best[r.candidates.query[k]]) best[r.candidates.query[k]] = x;
  std::vector<int64_t> right, wrong;
  for (int64_t k = 0; k < r.scores.n; ++k) {
    const int64_t i = r.candidates.query[k];
    if (panel.decoy[i]) wrong.push_back(k);
    else if (std::isnan(want[i])) continue;
    else if (const double x = dist(k); x <= p.rt_tol && x <= best[i]) right.push_back(k);
    else if (x > 3 * p.rt_tol) wrong.push_back(k);
  }
  std::mt19937_64 rng(key);
  shuffle(wrong, rng);
  wrong.resize(std::min(wrong.size(), kNegativesPerPositive * std::max<size_t>(1, right.size())));
  const std::vector<int> features = qc_feature_default();
  out.rows.d = static_cast<int>(features.size());
  for (const auto* v : {&right, &wrong})
    for (int64_t k : *v) {
      for (int f : features) out.rows.x.push_back(r.scores.at(k, f));
      out.rows.y.push_back(v == &right);
    }
  return out;
}

}  // namespace

QcTrainResult qc_train(const Library& lib, const QcTrainParams& p) {
  // runs and their labels
  std::map<std::string, std::string> path_of;
  for (const auto& path : p.runs)
    if (const auto e = path_of.emplace(qc_run_name(path), path); !e.second && e.first->second != path)
      throw std::runtime_error("two runs have the same name: " + e.first->second + " and " + path);
  const Labels labels = read_labels(p.reports, p.label_q);
  std::vector<std::string> names;
  for (const auto& r : path_of) {
    if (labels.runs.count(r.first)) names.push_back(r.first);
    else progress::Log() << "warning: " << r.first << " is in no report and is left out";
  }

  // test runs: chosen by name, or at random
  std::set<std::string> test;
  if (p.test_runs.empty()) {
    std::vector<std::string> v = names;
    std::mt19937_64 rng(p.seed);
    shuffle(v, rng);
    v.resize(std::min(v.size(), std::max<size_t>(1, static_cast<size_t>(std::lround(p.test_frac * static_cast<double>(v.size()))))));
    test.insert(v.begin(), v.end());
  } else {
    for (const auto& r : names)
      if (matches_any(p.test_runs, r)) test.insert(r);
    if (test.empty()) throw std::runtime_error("no run matches --test-runs");
  }
  const int64_t n_train = static_cast<int64_t>(names.size() - test.size());
  if (n_train < 1) throw std::runtime_error("no training runs left (" + std::to_string(names.size()) + " runs have labels)");
  std::vector<std::string> reference;
  for (const auto& r : names)
    if (p.reference_runs.empty() ? !test.count(r) : matches_any(p.reference_runs, r)) reference.push_back(r);
  if (reference.empty()) throw std::runtime_error("no run matches --reference-runs");
  progress::Log() << n_train << " training runs, " << test.size() << " test runs, " << reference.size() << " reference runs";

  // panel: precursors reported in at least min_frac of the training runs, at their median RT (scaled to each run's
  // range, so that gradients of different lengths can be pooled)
  std::vector<std::vector<double>> seen(labels.id.size());
  for (const auto& name : names) {
    if (test.count(name)) continue;
    std::unordered_map<int32_t, float> rt;
    for (const auto& report : labels.runs.at(name)) rt.insert(report.begin(), report.end());  // the first report's RT counts
    float lo = std::numeric_limits<float>::infinity(), hi = -lo;
    for (const auto& x : rt) { lo = std::min(lo, x.second); hi = std::max(hi, x.second); }
    if (!(hi > lo)) throw std::runtime_error("the reports have too few precursors for " + name);
    for (const auto& x : rt) seen[x.first].push_back((x.second - lo) / (hi - lo));
  }
  PanelSpec spec;
  for (size_t k = 0; k < seen.size(); ++k)
    if (!seen[k].empty() && static_cast<double>(seen[k].size()) >= p.min_frac * static_cast<double>(n_train)) {
      spec.precursor_id.push_back(labels.id[k]);
      spec.rt.push_back(median(seen[k]));
    }
  if (spec.precursor_id.empty()) throw std::runtime_error("no precursor is in enough training runs");

  // as many entrapment precursors, at their predicted RT
  std::unordered_set<std::string> accessions;
  if (!p.entrapment_fasta.empty()) {
    for (const auto& x : read_fasta(p.entrapment_fasta)) accessions.insert(uniprot_accession(x.accession));
    const std::unordered_set<std::string> have(spec.precursor_id.begin(), spec.precursor_id.end());
    const auto foreign = foreign_targets(lib, accessions);
    std::vector<int64_t> pool;
    size_t in_lib = 0;
    for (int64_t i = 0; i < lib.size(); ++i) {
      if (lib.decoy[i]) continue;
      if (have.count(row_id(lib, i))) ++in_lib;
      else if (foreign[i]) pool.push_back(i);
    }
    if (pool.empty()) throw std::runtime_error("the library has no precursors of the proteins in " + p.entrapment_fasta);
    std::mt19937_64 rng(p.seed);
    shuffle(pool, rng);
    pool.resize(std::min(pool.size(), in_lib));
    for (int64_t i : pool) { spec.precursor_id.push_back(row_id(lib, i)); spec.rt.push_back(kNaN); }
  }
  PanelStats ps;
  Library panel = panel_library(lib, spec, &ps);
  panel.set_info("label", p.label + " panel");
  const std::vector<uint8_t> foreign = foreign_targets(panel, accessions);
  const int64_t n_foreign = std::accumulate(foreign.begin(), foreign.end(), int64_t{0}), n_sample = ps.found - n_foreign;
  progress::Log() << "panel: " << progress::count(n_sample) << " precursors and " << progress::count(n_foreign)
                  << " entrapment precursors; " << progress::count(ps.asked - ps.found) << " are not in the library";
  if (n_sample < 1) throw std::runtime_error("the library has none of the reported precursors: was it made from another FASTA?");

  // everything that a run's file depends on, except the run and its labels
  uint64_t base = hash_string(p.version, kHashStart);
  base = hash_vector(panel.charge, hash_vector(panel.rt, hash_vector(panel.decoy, base)));
  base = hash_vector(panel.frag_mz, hash_vector(panel.frag_int, hash_vector(foreign, base)));
  for (const auto& s : panel.sequence) base = hash_string(s, base);
  base = hash_value(p.rt_tol, hash_value(p.any_report, hash_value(p.search.selection.top_f, base)));

  const fs::path dir = p.out_dir.empty() ? fs::path(".") : fs::path(p.out_dir);
  fs::create_directories(dir / "runs");
  if (p.jobs == 1) save_library((dir / "panel.fdlib").string(), panel);

  QcTrainResult out;
  std::map<std::string, Calibration> cal;
  std::map<std::string, int64_t> reported;  // labelled precursors of a run that are in the panel
  TrainingRows train_rows, test_rows;
  std::unordered_set<std::string> in_panel;
  for (int64_t i = 0; i < panel.size(); ++i)
    if (!panel.decoy[i] && !foreign[i]) in_panel.insert(row_id(panel, i));
  for (size_t k = 0; k < names.size(); ++k) {
    if (static_cast<int>(k % p.jobs) != p.job) continue;
    const std::string& name = names[k];
    const auto& sources = labels.runs.at(name);
    std::unordered_map<int32_t, std::vector<double>> rts;
    for (const auto& s : sources)
      for (const auto& x : s) rts[x.first].push_back(x.second);
    std::unordered_map<std::string, float> rt;
    uint64_t key = 0;
    for (const auto& x : rts)
      if ((p.any_report || x.second.size() == sources.size()) && in_panel.count(labels.id[x.first])) {
        const auto e = rt.emplace(labels.id[x.first], static_cast<float>(median(x.second)));
        key += hash_value(e.first->second, hash_string(e.first->first, kHashStart));  // a sum: any order
      }
    reported[name] = static_cast<int64_t>(rt.size());
    const std::string& path = path_of[name];
    key = hash_string(path, hash_value(key, base));
    if (fs::is_regular_file(path)) {
      key = hash_value(static_cast<uint64_t>(fs::file_size(path)), key);
      key = hash_value(fs::last_write_time(path).time_since_epoch().count(), key);
    }
    const std::string file = (dir / "runs" / (name + ".bin")).string(), at = "[" + std::to_string(k + 1) + "/" + std::to_string(names.size()) + "] " + name;
    RunData r;
    if (!run_file(file, false, key, r)) {
      progress::Log() << at << (p.jobs == 1 ? "" : " (job " + std::to_string(p.job) + ")");
      r = extract(panel, foreign, index_run(read_run(path), IndexParams{}), rt, p, key);
      if (!run_file(file + ".part", true, key, r)) throw std::runtime_error("cannot write " + file);
      fs::rename(file + ".part", file);
      ++out.extracted;
      const auto right = std::accumulate(r.rows.y.begin(), r.rows.y.end(), int64_t{0});
      progress::Log() << at << ": " << progress::count(right) << " of " << progress::count(reported[name])
                      << " reported precursors have a peak group at the reported time";
      if (static_cast<double>(right) < 0.7 * static_cast<double>(reported[name]))
        progress::Log() << "warning: under 70%; check that the reports are of this run";
    }
    if (p.jobs > 1) continue;
    TrainingRows& to = test.count(name) ? test_rows : train_rows;
    to.d = r.rows.d;
    to.x.insert(to.x.end(), r.rows.x.begin(), r.rows.x.end());
    to.y.insert(to.y.end(), r.rows.y.begin(), r.rows.y.end());
    cal[name] = std::move(r.cal);
  }
  if (p.jobs > 1) {
    progress::Log() << "job " << p.job << " of " << p.jobs << " done; when all are, run the same command without --job";
    return out;
  }

  progress::Log() << "training on " << progress::count(train_rows.size()) << " peak groups";
  out.model = train_qc_network(train_rows, test_rows, p.epochs, p.seed);
  train_rows = test_rows = TrainingRows();

  // search the test and reference runs with the model, exactly as `fastdia qc` does
  SearchParams sp = p.search;
  sp.qc_model = &out.model;
  std::vector<std::vector<std::pair<std::string, double>>> metrics;
  for (const auto& name : names) {
    const bool is_reference = std::find(reference.begin(), reference.end(), name) != reference.end();
    if (!is_reference && !test.count(name)) continue;
    const RawRun raw = read_run(path_of[name]);
    const DiaRun run = index_run(raw, IndexParams{});
    const RunResult r = search(panel, run, cal[name], sp);
    if (is_reference) metrics.push_back(qc_metrics(panel, run, cal[name], r, raw_stats(raw), sp.report_fdr));
    if (!test.count(name)) continue;
    QcTestRun t;
    t.run = name;
    t.reported = reported[name];
    int64_t wrong = 0;
    for (int64_t i = 0; i < panel.size(); ++i)
      if (!panel.decoy[i] && r.best[i] >= 0 && r.qvalue[i] <= sp.report_fdr) { ++t.precursors; wrong += foreign[i]; }
    // combined estimate (Wen et al., Nat Methods 2025): every entrapment hit stands for 1/ratio false sample hits
    t.entrapment_fdp = n_foreign && t.precursors
        ? static_cast<double>(wrong) * (1 + static_cast<double>(n_sample) / static_cast<double>(n_foreign)) / static_cast<double>(t.precursors)
        : kNaN;
    out.test.push_back(t);
  }
  out.model.reference = qc_reference(metrics);

  // report
  auto percent = [](double x) {
    char b[32];
    std::snprintf(b, sizeof b, "%.2f%%", 100 * x);
    return std::string(std::isfinite(x) ? b : "not checked");
  };
  std::ofstream tsv(dir / "test.tsv");
  tsv << "run\tprecursors\treported_in_panel\tentrapment_fdp\n";
  std::vector<double> fdp, ids;
  for (const auto& t : out.test) {
    tsv << t.run << '\t' << t.precursors << '\t' << t.reported << '\t' << percent(t.entrapment_fdp) << '\n';
    progress::Log() << "test run " << t.run << ": " << progress::count(t.precursors) << " precursors ("
                    << progress::count(t.reported) << " of the panel in the reports), real error rate " << percent(t.entrapment_fdp);
    ids.push_back(static_cast<double>(t.precursors));
    if (std::isfinite(t.entrapment_fdp)) fdp.push_back(t.entrapment_fdp);
  }
  std::string runs;
  for (const auto& r : names)
    if (!test.count(r)) runs += (runs.empty() ? "" : ",") + r;
  auto& info = out.model.info;
  info.insert(info.begin(), {"label=" + p.label, "trainer=fastdia " + p.version, "training_runs=" + std::to_string(n_train),
                             "training_run_names=" + runs, "test_precursors_median=" + std::to_string(std::llround(median(ids)))});
  std::string sources;
  for (const auto& r : p.reports) sources += (sources.empty() ? "" : ",") + r.substr(r.find_last_of("/\\") + 1);
  info.push_back("labels=" + sources + (p.any_report ? " (any)" : " (all agree)"));
  if (!fdp.empty()) {
    const double worst = *std::max_element(fdp.begin(), fdp.end());
    info.push_back("entrapment=real precursor FDR at " + percent(sp.report_fdr) + ": median " + percent(median(fdp)) + ", highest " +
                   percent(worst) + " over " + std::to_string(fdp.size()) + " test runs");
    if (worst > sp.report_fdr)
      progress::Log() << "warning: the real error rate is above " << percent(sp.report_fdr) << "; do not use this model";
  }
  const std::string file = (dir / "model.fdqc").string();
  save_qc_model(file, out.model);
  progress::Log() << "model: " << file << ", panel: " << (dir / "panel.fdlib").string();
  return out;
}

}  // namespace fastdia
