#include "fastdia/experiments.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>

#include "fastdia/ext_features.hpp"
#include "fastdia/fdr.hpp"
#include "fastdia/pipeline.hpp"

namespace fastdia {

bool env_flag(const char* name) {
  const char* e = std::getenv(name);
  return e && std::atoi(e) != 0;
}

// ---------------------------------------------------------------- score cache
namespace {
constexpr int64_t kCacheMagic = 0x46444332;
}

bool load_score_cache(const std::string& path, int64_t lib_size, int top_f, Candidates& c, Scores& s) {
  std::FILE* fh = std::fopen(path.c_str(), "rb");
  if (!fh) return false;
  bool ok = false;
  int64_t hdr[4] = {};
  if (std::fread(hdr, sizeof(int64_t), 4, fh) == 4 && hdr[0] == kCacheMagic && hdr[1] == lib_size &&
      hdr[2] == kNumFeatures && hdr[3] == top_f) {
    int64_t n = 0;
    ok = std::fread(&n, sizeof n, 1, fh) == 1;
    auto rd = [&](auto& v) {  // each array is stored as its length, then its values
      int64_t m = 0;
      if (ok) ok = std::fread(&m, sizeof m, 1, fh) == 1 && m >= 0;
      v.resize(ok ? static_cast<size_t>(m) : 0);
      if (ok && m) ok = std::fread(v.data(), sizeof(v[0]), static_cast<size_t>(m), fh) == static_cast<size_t>(m);
    };
    rd(c.query); rd(c.apex); rd(c.score); rd(c.rank);
    s.n = n;
    rd(s.features); rd(s.frag_area); rd(s.apex3);
    std::fprintf(stderr, "  score cache %s: %s (%lld candidates)\n", path.c_str(), ok ? "loaded" : "unreadable",
                 static_cast<long long>(n));
  }
  std::fclose(fh);
  return ok;
}

void save_score_cache(const std::string& path, int64_t lib_size, int top_f, const Candidates& c, const Scores& s) {
  std::FILE* fh = std::fopen(path.c_str(), "wb");
  if (!fh) return;
  const int64_t hdr[5] = {kCacheMagic, lib_size, kNumFeatures, top_f, s.n};
  bool ok = std::fwrite(hdr, sizeof(int64_t), 5, fh) == 5;
  auto wr = [&](const auto& v) {
    const int64_t m = static_cast<int64_t>(v.size());
    if (ok) ok = std::fwrite(&m, sizeof m, 1, fh) == 1;
    if (ok && m) ok = std::fwrite(v.data(), sizeof(v[0]), v.size(), fh) == v.size();
  };
  wr(c.query); wr(c.apex); wr(c.score); wr(c.rank);
  wr(s.features); wr(s.frag_area); wr(s.apex3);
  std::fclose(fh);
  std::fprintf(stderr, "  score cache %s: %s\n", path.c_str(), ok ? "saved" : "write failed");
  if (!ok) std::remove(path.c_str());
}

// ---------------------------------------------------------------- b/y ladder
// A real peptide tends to show consecutive ions of a series, a chance match scattered ones. Counted
// over the scored library fragments with signal (area > 0 in the window).
void ladder_features(const Library& lib, const Queries& q, const Candidates& c, int top_f, Scores& s) {
#pragma omp parallel for schedule(dynamic, 1024)
  for (int64_t k = 0; k < s.n; ++k) {
    const int64_t i = c.query[k], fs = q.frag_start[i];
    const int F = static_cast<int>(std::min<int64_t>(top_f, q.frag_stop[i] - fs));
    int keys[64], nk = 0;  // key = type * 1024 + charge * 64 + number
    bool sig[64];
    for (int j = 0; j < F && j < 64; ++j) {
      keys[nk] = lib.frag_type[fs + j] * 1024 + lib.frag_charge[fs + j] * 64 + lib.frag_num[fs + j];
      sig[nk++] = s.frag_area[k * top_f + j] > 0;
    }
    int pobs = 0, plib = 0, run = 0;
    for (int a = 0; a < nk; ++a)
      for (int b = 0; b < nk; ++b)
        if (keys[b] == keys[a] + 1) { ++plib; if (sig[a] && sig[b]) ++pobs; }
    for (int a = 0; a < nk; ++a) {
      if (!sig[a]) continue;
      bool start = true;
      for (int b = 0; b < nk; ++b) if (keys[b] == keys[a] - 1 && sig[b]) start = false;
      if (!start) continue;
      int len = 1, cur = keys[a];
      for (bool more = true; more;) {
        more = false;
        for (int b = 0; b < nk; ++b) if (keys[b] == cur + 1 && sig[b]) { ++len; cur = keys[b]; more = true; break; }
      }
      run = std::max(run, len);
    }
    float* x = &s.features[k * kNumFeatures];
    x[kLadderPairs] = static_cast<float>(pobs);
    x[kLadderFrac] = plib > 0 ? static_cast<float>(pobs) / plib : 0.f;
    x[kLadderRun] = static_cast<float>(run);
  }
}

// ---------------------------------------------------------------- expected protein evidence
// From the confident targets, fit log_area ~ peptide terms (charge, length, m/z) by least squares; a
// protein's abundance is the median residual of its confident precursors. A peak's deviation from
// protein abundance + its peptide terms says whether it looks like a peptide this protein should show
// at this intensity. Decoys use their target's protein (and the target's peptide terms).
void expected_protein_features(const Library& lib, const FdrResult& f, const std::vector<int64_t>& target,
                               const Candidates& c, Scores& s) {
  auto plen = [&](int64_t i) { int n = 0; for (char ch : lib.sequence[i]) n += (ch >= 'A' && ch <= 'Z'); return n; };
  auto terms = [&](int64_t i, double* x) {
    x[0] = 1; x[1] = lib.charge[i] == 2; x[2] = lib.charge[i] >= 3; x[3] = plen(i) / 10.0; x[4] = lib.mz[i] / 1000.0; };
  constexpr int P = 5;
  double A[P][P] = {}, b[P] = {};
  std::vector<int64_t> conf;
  for (int64_t i = 0; i < lib.size(); ++i)
    if (!lib.decoy[i] && f.best[i] >= 0 && f.qvalue[i] <= 0.01f) {
      conf.push_back(i);
      double x[P]; terms(i, x); const double y = s.at(f.best[i], kLogArea);
      for (int u = 0; u < P; ++u) { b[u] += x[u] * y; for (int v = 0; v < P; ++v) A[u][v] += x[u] * x[v]; }
    }
  double beta[P] = {};
  {  // Gauss-Jordan with a small ridge
    double M[P][P + 1];
    for (int u = 0; u < P; ++u) { for (int v = 0; v < P; ++v) M[u][v] = A[u][v] + (u == v ? 1e-6 : 0); M[u][P] = b[u]; }
    for (int col = 0; col < P; ++col) {
      int piv = col; for (int u = col + 1; u < P; ++u) if (std::fabs(M[u][col]) > std::fabs(M[piv][col])) piv = u;
      for (int v = 0; v <= P; ++v) std::swap(M[col][v], M[piv][v]);
      const double d = M[col][col]; if (std::fabs(d) < 1e-12) continue;
      for (int v = 0; v <= P; ++v) M[col][v] /= d;
      for (int u = 0; u < P; ++u) if (u != col) { const double g = M[u][col]; for (int v = 0; v <= P; ++v) M[u][v] -= g * M[col][v]; }
    }
    for (int u = 0; u < P; ++u) beta[u] = M[u][P];
  }
  auto pred = [&](int64_t i) { double x[P]; terms(i, x); double y = 0; for (int u = 0; u < P; ++u) y += beta[u] * x[u]; return y; };
  const size_t NP = lib.protein_names.size();
  std::vector<std::vector<float>> res(NP);
  for (int64_t i : conf) {
    const float e = static_cast<float>(s.at(f.best[i], kLogArea) - pred(i));
    for (int64_t a = lib.prot_start[i]; a < lib.prot_stop[i]; ++a) res[lib.prot_ids[a]].push_back(e);
  }
  std::vector<float> pab(NP, std::numeric_limits<float>::quiet_NaN());
  for (size_t a = 0; a < NP; ++a) if (!res[a].empty()) {
    auto& v = res[a]; std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end()); pab[a] = v[v.size() / 2]; }
  std::vector<float> grad(NP, 0.f);
  for (int64_t i = 0; i < lib.size(); ++i)
    if (!lib.decoy[i] && f.best[i] >= 0 && f.qvalue[i] <= 0.05f)
      for (int64_t a = lib.prot_start[i]; a < lib.prot_stop[i]; ++a) grad[lib.prot_ids[a]] += 1.f - f.qvalue[i] / 0.05f;
  for (int64_t k = 0; k < s.n; ++k) {
    const int64_t i = c.query[k];
    const int64_t t = target[i];
    const int64_t pr = t >= 0 ? t : i;
    // abundance from the protein with most confident precursors; leave the target itself out
    float best_ab = std::numeric_limits<float>::quiet_NaN(); size_t best_n = 0; float g = 0.f;
    const bool self_conf = t >= 0 && !lib.decoy[t] && f.best[t] >= 0 && f.qvalue[t] <= 0.01f;
    const float self_g = (t >= 0 && f.best[t] >= 0 && f.qvalue[t] <= 0.05f) ? 1.f - f.qvalue[t] / 0.05f : 0.f;
    for (int64_t a = lib.prot_start[pr]; a < lib.prot_stop[pr]; ++a) {
      const uint32_t pa = lib.prot_ids[a];
      const size_t n = res[pa].size() - (self_conf ? 1 : 0);
      if (n > best_n && !std::isnan(pab[pa])) { best_n = n; best_ab = pab[pa]; }
      g = std::max(g, grad[pa] - self_g);
    }
    float dev = 0.f;
    if (best_n > 0) dev = std::clamp(static_cast<float>(s.at(k, kLogArea) - pred(pr) - best_ab), -8.f, 8.f);
    s.features[k * kNumFeatures + kProtAbundDev] = dev;
    s.features[k * kNumFeatures + kProtGraded] = std::log1p(std::max(0.f, g));
  }
}

// ---------------------------------------------------------------- MS2/MS1 ratio vs expected
void ratio_dev_features(const Library& lib, const Queries& q, const FdrResult& f, const Candidates& c, Scores& s) {
  constexpr int P = 6;
  auto terms = [&](int64_t i, double* x) {
    int len = 0;
    for (char ch : lib.sequence[i]) len += (ch >= 'A' && ch <= 'Z') || ch == 'm';
    x[0] = 1; x[1] = lib.charge[i] == 2; x[2] = lib.charge[i] >= 3; x[3] = len / 10.0; x[4] = lib.mz[i] / 1000.0;
    x[5] = static_cast<double>(q.frag_stop[i] - q.frag_start[i]) / 12.0;
  };
  auto ratio = [&](int64_t k) { return static_cast<double>(s.at(k, kLogArea)) - s.at(k, kMs1LogInt); };
  double A[P][P] = {}, b[P] = {};
  int64_t n = 0;
  for (int64_t i = 0; i < lib.size(); ++i) {
    const int64_t k = f.best[i];
    if (lib.decoy[i] || k < 0 || f.qvalue[i] > 0.01f || s.at(k, kMs1LogInt) <= 0) continue;
    double x[P]; terms(i, x);
    const double y = ratio(k);
    for (int u = 0; u < P; ++u) { b[u] += x[u] * y; for (int v = 0; v < P; ++v) A[u][v] += x[u] * x[v]; }
    ++n;
  }
  double beta[P] = {};
  if (n >= 50) {  // Gauss-Jordan with a small ridge
    double M[P][P + 1];
    for (int u = 0; u < P; ++u) { for (int v = 0; v < P; ++v) M[u][v] = A[u][v] + (u == v ? 1e-6 * n : 0); M[u][P] = b[u]; }
    for (int col = 0; col < P; ++col) {
      int piv = col; for (int u = col + 1; u < P; ++u) if (std::fabs(M[u][col]) > std::fabs(M[piv][col])) piv = u;
      for (int v = 0; v <= P; ++v) std::swap(M[col][v], M[piv][v]);
      const double d = M[col][col]; if (std::fabs(d) < 1e-12) continue;
      for (int v = 0; v <= P; ++v) M[col][v] /= d;
      for (int u = 0; u < P; ++u) if (u != col) { const double g = M[u][col]; for (int v = 0; v <= P; ++v) M[u][v] -= g * M[col][v]; }
    }
    for (int u = 0; u < P; ++u) beta[u] = M[u][P];
  }
#pragma omp parallel for schedule(static)
  for (int64_t k = 0; k < s.n; ++k) {
    float dev = 0.f;
    if (n >= 50 && s.at(k, kMs1LogInt) > 0) {
      double x[P]; terms(c.query[k], x);
      double e = 0; for (int u = 0; u < P; ++u) e += beta[u] * x[u];
      dev = std::clamp(static_cast<float>(ratio(k) - e), -8.f, 8.f);
    }
    s.features[k * kNumFeatures + kRatioDev] = dev;
    s.features[k * kNumFeatures + kRatioAbsDev] = std::fabs(dev);
  }
}

// ---------------------------------------------------------------- elution width vs expected
void width_dev_features(const Library& lib, const FdrResult& f, const Candidates& c, Scores& s) {
  constexpr int P = 7;
  auto terms = [&](int64_t i, double* x) {
    int len = 0;
    for (char ch : lib.sequence[i]) len += (ch >= 'A' && ch <= 'Z') || ch == 'm';
    const double rt = lib.rt[i];
    x[0] = 1; x[1] = lib.charge[i] == 2; x[2] = lib.charge[i] >= 3; x[3] = len / 10.0; x[4] = lib.mz[i] / 1000.0;
    x[5] = rt; x[6] = rt * rt;
  };
  double A[P][P] = {}, b[P] = {};
  int64_t n = 0;
  for (int64_t i = 0; i < lib.size(); ++i) {
    const int64_t k = f.best[i];
    if (lib.decoy[i] || k < 0 || f.qvalue[i] > 0.01f || s.at(k, kWidthSigma) <= 0) continue;
    double x[P]; terms(i, x);
    const double y = s.at(k, kWidthSigma);
    for (int u = 0; u < P; ++u) { b[u] += x[u] * y; for (int v = 0; v < P; ++v) A[u][v] += x[u] * x[v]; }
    ++n;
  }
  double beta[P] = {};
  if (n >= 50) {
    double M[P][P + 1];
    for (int u = 0; u < P; ++u) { for (int v = 0; v < P; ++v) M[u][v] = A[u][v] + (u == v ? 1e-6 * n : 0); M[u][P] = b[u]; }
    for (int col = 0; col < P; ++col) {
      int piv = col; for (int u = col + 1; u < P; ++u) if (std::fabs(M[u][col]) > std::fabs(M[piv][col])) piv = u;
      for (int v = 0; v <= P; ++v) std::swap(M[col][v], M[piv][v]);
      const double d = M[col][col]; if (std::fabs(d) < 1e-12) continue;
      for (int v = 0; v <= P; ++v) M[col][v] /= d;
      for (int u = 0; u < P; ++u) if (u != col) { const double g = M[u][col]; for (int v = 0; v <= P; ++v) M[u][v] -= g * M[col][v]; }
    }
    for (int u = 0; u < P; ++u) beta[u] = M[u][P];
  }
#pragma omp parallel for schedule(static)
  for (int64_t k = 0; k < s.n; ++k) {
    float dev = 0.f;
    if (n >= 50 && s.at(k, kWidthSigma) > 0) {
      double x[P]; terms(c.query[k], x);
      double e = 0; for (int u = 0; u < P; ++u) e += beta[u] * x[u];
      dev = static_cast<float>(s.at(k, kWidthSigma) - e);
    }
    s.features[k * kNumFeatures + kWidthDev] = dev;
  }
}

// ---------------------------------------------------------------- dumps
// One row per target precursor with candidates: its candidate apexes and stage-1 scores, the stage-1
// winner and q before competition (after protein evidence), the q after competition (1 if competition
// removed it), whether it entered stage 2, and the final peak and q. <path>.feat: float32, one row per
// line of the TSV (same order), kNumFeatures scores of the stage-1 winner before competition.
void dump_trace(const std::string& path, const Library& lib, const DiaRun& run, const Candidates& c,
                const Scores& s, const SearchTrace& t, const FdrResult& f) {
  std::vector<std::vector<int64_t>> cand_of(lib.size());
  for (int64_t k = 0; k < s.n; ++k) cand_of[c.query[k]].push_back(k);
  std::FILE* o = std::fopen(path.c_str(), "w");
  std::FILE* b = std::fopen((path + ".feat").c_str(), "wb");
  if (!o || !b) {
    if (o) std::fclose(o);
    if (b) std::fclose(b);
    std::fprintf(stderr, "  cannot write %s\n", path.c_str());
    return;
  }
  std::fprintf(o, "prec\tsequence\tcharge\tdecoy\tc_rts\tc_scores\ts1_rt\ts1_q\tcompeted\ts1c_q\tstage2\tfinal_rt\tfinal_q\n");
  std::vector<float> row(kNumFeatures);
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (cand_of[i].empty()) continue;
    std::string rts, scs;
    for (int64_t k : cand_of[i]) {
      char buf[64];
      std::snprintf(buf, sizeof buf, "%s%.4f", rts.empty() ? "" : ",", run.rt_of_cycle(c.apex[k])); rts += buf;
      std::snprintf(buf, sizeof buf, "%s%.4g", scs.empty() ? "" : ",", t.score_pre.empty() ? 0.f : t.score_pre[k]); scs += buf;
    }
    const int64_t b0 = t.best_pre.empty() ? -1 : t.best_pre[i];
    const bool competed = b0 >= 0 && t.best_post[i] < 0;
    const int64_t bf = f.best[i];
    std::fprintf(o, "%lld\t%s\t%d\t%d\t%s\t%s\t%.4f\t%.5g\t%d\t%.5g\t%d\t%.4f\t%.5g\n", (long long)i, lib.sequence[i].c_str(),
                 int(lib.charge[i]), int(lib.decoy[i]), rts.c_str(), scs.c_str(),
                 b0 >= 0 ? run.rt_of_cycle(c.apex[b0]) : -1.0, b0 >= 0 ? t.q_pre[i] : 1.f, int(competed),
                 t.q_post[i], int(t.stage2[i]), bf >= 0 ? run.rt_of_cycle(c.apex[bf]) : -1.0, f.qvalue[i]);
    for (int a = 0; a < kNumFeatures; ++a) row[a] = b0 >= 0 ? s.at(b0, a) : 0.f;
    std::fwrite(row.data(), sizeof(float), row.size(), b);
  }
  std::fclose(o);
  std::fclose(b);
}

namespace {
bool is_entrapment(const Library& lib, int64_t i) {
  bool ent = lib.prot_stop[i] > lib.prot_start[i];
  for (int64_t a = lib.prot_start[i]; a < lib.prot_stop[i]; ++a)
    ent = ent && lib.protein_names[lib.prot_ids[a]].find("ENTRAP") != std::string::npos;
  return ent;
}
}  // namespace

void dump_features(const std::string& path, const Library& lib, const DiaRun& run, const Calibration& cal,
                   const Candidates& c, const Scores& s, const FdrResult& f) {
  std::ofstream o(path);
  o << "row\tprec\tmz\tdecoy\tentrap\tapex_rt\tlib_rt\tpred_rt\tscore\tis_best\tqvalue";
  for (int a = 0; a < kNumFeatures; ++a) o << '\t' << feature_name(a);
  o << '\n';
  for (int64_t k = 0; k < s.n; ++k) {
    const int64_t i = c.query[k];
    o << i << '\t' << diann_style(lib.sequence[i]) << int(lib.charge[i]) << '\t' << lib.mz[i] << '\t' << int(lib.decoy[i])
      << '\t' << int(is_entrapment(lib, i)) << '\t' << run.rt_of_cycle(c.apex[k]) << '\t' << lib.rt[i] << '\t'
      << cal.predict_rt(lib.rt[i], lib.sequence[i]) << '\t' << f.cand_score[k] << '\t' << int(f.best[i] == k) << '\t'
      << f.qvalue[i];
    for (int a = 0; a < kNumFeatures; ++a) o << '\t' << s.at(k, a);
    o << '\n';
  }
}

void dump_ext(const std::string& path, const Library& lib, const DiaRun& run, const Queries& q,
              const Candidates& c, const Scores& s, const ScoringParams& sc, const FdrResult& f) {
  std::vector<int64_t> rows, cands;
  for (int64_t i = 0; i < lib.size(); ++i)
    if (f.best[i] >= 0 && (!lib.decoy[i] || (static_cast<uint64_t>(i) * 0x9E3779B97F4A7C15ull >> 40) % 7 == 0)) {
      rows.push_back(i); cands.push_back(f.best[i]);
    }
  std::vector<float> E;
  ext_features(run.ms2, run.has_ms1() ? &run.ms1 : nullptr, q, c, sc, lib.sequence, cands, E);
  const int NE = ext_feature_count();
  std::ofstream o(path);
  o << "prec\tdecoy\tentrap\tapex_rt\tscore\tqvalue";
  for (int a = 0; a < kNumFeatures; ++a) o << '\t' << feature_name(a);
  for (int a = 0; a < NE; ++a) o << '\t' << ext_feature_name(a);
  o << '\n';
  o.precision(5);
  for (size_t z = 0; z < rows.size(); ++z) {
    const int64_t i = rows[z], k = cands[z];
    o << diann_style(lib.sequence[i]) << int(lib.charge[i]) << '\t' << int(lib.decoy[i]) << '\t' << int(is_entrapment(lib, i))
      << '\t' << run.rt_of_cycle(c.apex[k]) << '\t' << f.cand_score[k] << '\t' << f.qvalue[i];
    for (int a = 0; a < kNumFeatures; ++a) o << '\t' << s.at(k, a);
    for (int a = 0; a < NE; ++a) o << '\t' << E[z * NE + a];
    o << '\n';
  }
}

}  // namespace fastdia
