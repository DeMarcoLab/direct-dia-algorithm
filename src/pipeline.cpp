#include <cstring>
#include "fastdia/pipeline.hpp"
#include "fastdia/gbt.hpp"
#include "fastdia/ext_features.hpp"
#include "fastdia/protein_fdr.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cmath>
#include <fstream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <unordered_map>

namespace fastdia {

namespace {

double seconds_since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

double quantile(std::vector<double> v, double q) {
  if (v.empty()) return 0.0;
  const size_t k = std::min(v.size() - 1, static_cast<size_t>(q * (v.size() - 1) + 0.5));
  std::nth_element(v.begin(), v.begin() + k, v.end());
  return v[k];
}

}  // namespace

// ---------------------------------------------------------------- RT model
double RtModel::predict(double v) const {
  const size_t n = x.size();
  if (n == 0) return v;
  if (n == 1) return y[0];
  size_t i = std::upper_bound(x.begin(), x.end(), v) - x.begin();
  i = std::clamp<size_t>(i, 1, n - 1);  // extrapolate with the end segments
  const double f = (v - x[i - 1]) / (x[i] - x[i - 1]);
  return y[i - 1] + f * (y[i] - y[i - 1]);
}

void rt_corr_features(const std::string& seq, double* v) {
  static const char* aa = "ACDEFGHIKLMNPQRSTVWY";
  static const char* term = "DEKRHP";
  std::fill(v, v + kRtCorrFeatures, 0.0);
  const int L = static_cast<int>(seq.size());
  for (int p = 0; p < L; ++p) {
    char c = seq[p];
    if (c == 'm') { v[21] += 1; c = 'M'; }
    if (const char* a = std::strchr(aa, c)) v[a - aa] += 1;
    if (const char* t = std::strchr(term, c)) {
      if (p < 3) v[22 + (t - term)] += 1;
      if (p >= L - 3) v[28 + (t - term)] += 1;
    }
  }
  v[20] = L;
  v[kRtCorrFeatures - 1] = 1.0;
}

double Calibration::predict_rt(double lib_rt, const std::string& seq) const {
  double t = rt.predict(lib_rt);
  if (rt_corr.size() == static_cast<size_t>(kRtCorrFeatures)) {
    double v[kRtCorrFeatures];
    rt_corr_features(seq, v);
    for (int a = 0; a < kRtCorrFeatures; ++a) t += rt_corr[a] * v[a];
  }
  return t;
}

Calibration Calibration::initial(const DiaRun& run, double ppm) {
  Calibration c;
  c.rt.x = {0.0, 1.0};
  c.rt.y = {run.cycle_rt.front(), run.cycle_rt.back()};
  c.rt_tol = 1e9;
  c.ppm_tol = ppm;
  return c;
}

// ---------------------------------------------------------------- queries
QueryArrays make_queries(const Library& lib, const DiaRun& run, const Calibration& cal) {
  const int64_t n = lib.size();
  QueryArrays a;
  a.window.resize(n); a.c0.resize(n); a.c1.resize(n); a.center.resize(n);
  const int nc = run.n_cycles();
  const double cycle_time = nc > 1 ? (run.cycle_rt.back() - run.cycle_rt.front()) / (nc - 1) : 1.0;
  for (int64_t i = 0; i < n; ++i) {
    a.window[i] = run.window_of(lib.mz[i]);
    const double rt = cal.predict_rt(lib.rt[i], lib.sequence[i]);
    if (cal.rt_tol > 1e8) {
      a.c0[i] = 0; a.c1[i] = nc;
    } else {
      a.c0[i] = run.cycle_at(rt - cal.rt_tol);
      a.c1[i] = std::min(nc, run.cycle_at(rt + cal.rt_tol) + 1);
    }
    a.center[i] = static_cast<float>(run.cycle_at(rt) + 0.0);
    (void)cycle_time;
  }
  return a;
}

Queries QueryArrays::view(const Library& lib) const {
  Queries q;
  q.n = static_cast<int64_t>(window.size());
  q.window = window.data(); q.c0 = c0.data(); q.c1 = c1.data(); q.rt_center = center.data();
  q.frag_start = lib.frag_start.data(); q.frag_stop = lib.frag_stop.data();
  q.frag_mz = lib.frag_mz.data(); q.frag_int = lib.frag_int.data();
  if (lib.frag_charge.size() == lib.frag_mz.size()) q.frag_charge = lib.frag_charge.data();
  q.prec_mz = lib.mz.data(); q.charge = lib.charge.data();
  return q;
}

// ---------------------------------------------------------------- steps 7-10
namespace {

// Returns the number of precursors that lost. Losers get best = -1.
// Fragment-indexed: kept peak groups are registered under the log-m/z bins of their top
// fragments, so a new candidate only meets kept candidates that share a fragment bin.
int64_t compete(const Library& lib, const QueryArrays& qa, const Candidates& c, const CompetitionParams& p,
                int top_f, std::vector<int64_t>& best, const std::vector<float>& cand_score,
                const std::vector<float>& qvalue) {
  struct Item { int64_t row; int32_t window, apex; float score; };
  std::vector<Item> items;
  for (int64_t i = 0; i < lib.size(); ++i)
    if (best[i] >= 0 && qvalue[i] <= p.max_q && qa.window[i] >= 0)
      items.push_back({i, qa.window[i], c.apex[best[i]], cand_score[best[i]]});
  std::stable_sort(items.begin(), items.end(), [](const Item& x, const Item& y) { return x.score > y.score; });

  const double inv_step = 1.0 / std::log1p(p.ppm * 1e-6);
  auto key = [](int32_t window, int64_t bin) {
    return (static_cast<uint64_t>(window) << 40) ^ static_cast<uint64_t>(bin);
  };
  std::unordered_map<uint64_t, std::vector<std::pair<int32_t, uint32_t>>> kept;  // -> (apex, item)
  kept.reserve(items.size() * 4);
  std::vector<uint32_t> hits;  // one entry per (fragment, kept item) match
  std::vector<int64_t> bins;
  int64_t lost = 0;
  for (uint32_t k = 0; k < items.size(); ++k) {
    const Item& it = items[k];
    const int64_t fs = lib.frag_start[it.row];
    const int64_t fe = std::min(lib.frag_stop[it.row], fs + top_f);
    bins.clear();
    for (int64_t f = fs; f < fe; ++f)
      bins.push_back(static_cast<int64_t>(std::floor(std::log(lib.frag_mz[f]) * inv_step)));
    hits.clear();
    for (int64_t b : bins) {
      const size_t mark = hits.size();  // count each kept item once per fragment
      for (int64_t d = -1; d <= 1; ++d) {
        const auto e = kept.find(key(it.window, b + d));
        if (e == kept.end()) continue;
        for (const auto& [apex, other] : e->second) {
          if (std::abs(apex - it.apex) > p.max_apex_dist) continue;
          if (std::find(hits.begin() + mark, hits.end(), other) == hits.end()) hits.push_back(other);
        }
      }
    }
    std::sort(hits.begin(), hits.end());
    bool loses = false;
    for (size_t h = 0; h < hits.size() && !loses;) {
      size_t e = h;
      while (e < hits.size() && hits[e] == hits[h]) ++e;
      if (static_cast<int>(e - h) >= p.min_shared) loses = true;
      h = e;
    }
    if (loses) {
      best[it.row] = -1;
      ++lost;
      continue;
    }
    for (int64_t b : bins) kept[key(it.window, b)].push_back({it.apex, k});
  }
  return lost;
}
}  // namespace

int64_t RunResult::n_ids(double fdr, const Library& lib) const {
  int64_t m = 0;
  for (int64_t i = 0; i < lib.size(); ++i) m += (!lib.decoy[i] && qvalue[i] <= fdr);
  return m;
}

RunResult search(const Library& lib, const DiaRun& run, const Calibration& cal, const SearchParams& p,
                 StepTimes* times) {
  const auto t0 = std::chrono::steady_clock::now();
  const QueryArrays qa = make_queries(lib, run, cal);
  const Queries q = qa.view(lib);

  SelectionParams sp = p.selection;
  if (const char* e = std::getenv("FASTDIA_N_CAND")) sp.n_candidates = std::atoi(e);  // developer aid
  if (const char* e = std::getenv("FASTDIA_TOPF")) sp.top_f = std::atoi(e);  // developer aid (library must hold that many)
  sp.ppm = cal.ppm_tol;
  sp.ppm_offset = cal.ppm_offset;
  ScoringParams sc = p.scoring;
  sc.ppm = cal.ppm_tol;
  sc.ppm_offset = cal.ppm_offset;
  sc.top_f = sp.top_f;
  sc.ms1_ppm = cal.ms1_ppm_tol;
  sc.ms1_ppm_offset = cal.ms1_ppm_offset;
  if (const char* e = std::getenv("FASTDIA_HALF_WIDTH")) sc.half_width = std::atoi(e);  // developer aid
  if (const char* e = std::getenv("FASTDIA_DECONVOLVE")) sc.deconvolve = std::atoi(e) != 0;  // developer aid

  RunResult r;
  auto t = std::chrono::steady_clock::now();
  // Developer aid (Alex, 2026-12-18): FASTDIA_SCORE_CACHE=<file> saves the candidates and their scores
  // after the first run and loads them on later runs, so classifier experiments skip selection and
  // scoring. The file is only reused if the library size and feature count match; delete it after
  // changing selection or scoring code.
  // One file per library size, so the calibration rounds (smaller libraries) are cached too.
  const char* cache_env = std::getenv("FASTDIA_SCORE_CACHE");
  const std::string cache_s = cache_env ? std::string(cache_env) + "." + std::to_string(lib.size()) : std::string();
  const char* cache = cache_env ? cache_s.c_str() : nullptr;
  bool loaded = false;
  if (cache) {
    if (std::FILE* fh = std::fopen(cache, "rb")) {
      int64_t hdr[4] = {};
      if (std::fread(hdr, sizeof(int64_t), 4, fh) == 4 && hdr[0] == 0x46444332 && hdr[1] == lib.size() &&
          hdr[2] == kNumFeatures && hdr[3] == sp.top_f) {
        int64_t n = 0;
        bool ok = std::fread(&n, sizeof n, 1, fh) == 1;
        auto rd = [&](auto& v, size_t) {  // each array is stored as its length, then its values
          int64_t m = 0; if (ok) ok = std::fread(&m, sizeof m, 1, fh) == 1 && m >= 0;
          v.resize(ok ? static_cast<size_t>(m) : 0);
          if (ok && m) ok = std::fread(v.data(), sizeof(v[0]), static_cast<size_t>(m), fh) == static_cast<size_t>(m); };
        rd(r.candidates.query, n); rd(r.candidates.apex, n); rd(r.candidates.score, n); rd(r.candidates.rank, n);
        r.scores.n = n;
        rd(r.scores.features, static_cast<size_t>(n) * kNumFeatures);
        rd(r.scores.frag_area, static_cast<size_t>(n) * sp.top_f);
        rd(r.scores.apex3, static_cast<size_t>(n) * sp.top_f);
        loaded = ok;
        std::fprintf(stderr, "  score cache %s: %s (%lld candidates)\n", cache, ok ? "loaded" : "unreadable", (long long)n);
      }
      std::fclose(fh);
    }
  }
  if (!loaded) {
    r.candidates = select_candidates(run.ms2, q, sp);
    if (times) times->selection += seconds_since(t);
    t = std::chrono::steady_clock::now();
    r.scores = score_candidates(run.ms2, run.has_ms1() ? &run.ms1 : nullptr, q, r.candidates, sc);
    if (times) times->scoring += seconds_since(t);
    if (cache) {
      if (std::FILE* fh = std::fopen(cache, "wb")) {
        const int64_t hdr[5] = {0x46444332, lib.size(), kNumFeatures, sp.top_f, r.scores.n};
        bool ok = std::fwrite(hdr, sizeof(int64_t), 5, fh) == 5;
        auto wr = [&](const auto& v) {
          const int64_t m = static_cast<int64_t>(v.size()); if (ok) ok = std::fwrite(&m, sizeof m, 1, fh) == 1;
          if (ok && m) ok = std::fwrite(v.data(), sizeof(v[0]), v.size(), fh) == v.size(); };
        wr(r.candidates.query); wr(r.candidates.apex); wr(r.candidates.score); wr(r.candidates.rank);
        wr(r.scores.features); wr(r.scores.frag_area); wr(r.scores.apex3);
        std::fclose(fh);
        std::fprintf(stderr, "  score cache %s: %s\n", cache, ok ? "saved" : "write failed");
        if (!ok) std::remove(cache);
      }
    }
  } else if (times) times->scoring += seconds_since(t);
  if (const char* e = std::getenv("FASTDIA_LADDER"); e && std::atoi(e) != 0) {  // experiment (Alex, 2026-12-19)
    // b/y ladder continuity: a real peptide tends to show consecutive ions of a series, a chance match
    // scattered ones. Counted over the scored library fragments with signal (area > 0 in the window).
    const int tf = sc.top_f;
#pragma omp parallel for schedule(dynamic, 1024)
    for (int64_t k = 0; k < r.scores.n; ++k) {
      const int64_t i = r.candidates.query[k], fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(tf, q.frag_stop[i] - fs));
      // key = type * 1024 + charge * 64 + number
      int keys[64], nk = 0; bool sig[64];
      for (int j = 0; j < F && j < 64; ++j) {
        keys[nk] = lib.frag_type[fs + j] * 1024 + lib.frag_charge[fs + j] * 64 + lib.frag_num[fs + j];
        sig[nk++] = r.scores.frag_area[k * tf + j] > 0;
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
      float* x = &r.scores.features[k * kNumFeatures];
      x[kLadderPairs] = static_cast<float>(pobs);
      x[kLadderFrac] = plib > 0 ? static_cast<float>(pobs) / plib : 0.f;
      x[kLadderRun] = static_cast<float>(run);
    }
  }
  if (const char* e = std::getenv("FASTDIA_CORE"); e && std::atoi(e) != 0) {  // experiment (Alex, 2026-12-19)
    const auto tm = std::chrono::steady_clock::now();
    core_features(run.ms2, q, r.candidates, sc, r.scores);
    if (std::getenv("FASTDIA_TIMING")) std::fprintf(stderr, "  core features %.1f s\n", seconds_since(tm));
  }
  if (const char* e = std::getenv("FASTDIA_MATCHED"); e && std::atoi(e) != 0) {  // experiment (Alex, 2026-12-18)
    const auto tm = std::chrono::steady_clock::now();
    matched_filter_features(run.ms2, run.has_ms1() ? &run.ms1 : nullptr, q, r.candidates, sc, r.scores);
    if (std::getenv("FASTDIA_TIMING")) std::fprintf(stderr, "  matched filter %.1f s\n", seconds_since(tm));
  }
  t = std::chrono::steady_clock::now();
  FdrParams fp = p.fdr;
  // developer aids for experiments (docs/scores.md)
  if (const char* e = std::getenv("FASTDIA_NN_SEED")) fp.seed = std::strtoull(e, nullptr, 10);
  if (const char* e = std::getenv("FASTDIA_NN_ROUNDS")) fp.nn_rounds = std::atoi(e);
  if (const char* e = std::getenv("FASTDIA_NN_ENSEMBLE")) fp.nn_ensemble = std::atoi(e);
  if (const char* e = std::getenv("FASTDIA_NN_LR")) fp.nn_lr = std::atof(e);
  if (const char* e = std::getenv("FASTDIA_NN_EPOCHS")) fp.nn_epochs = std::atoi(e);
  if (const char* e = std::getenv("FASTDIA_NN_TRAIN_Q")) fp.nn_train_q = std::atof(e);
  std::vector<int64_t> trace_best_pre;  // FASTDIA_DUMP_TRACE: stage-1 winner and q before competition
  std::vector<float> trace_q_pre, trace_score_pre;
  CompetitionParams comp = p.competition;
  if (const char* e = std::getenv("FASTDIA_COMP_APEX")) comp.max_apex_dist = std::atoi(e);  // developer aid
  auto classify_and_compete = [&]() {
    FdrResult f = classify(r.scores, r.candidates, lib.size(), lib.decoy.data(), fp, lib.pair.data());
    trace_best_pre = f.best; trace_q_pre = f.qvalue; trace_score_pre = f.cand_score;
    if (comp.enabled) {
      r.n_competed = compete(lib, qa, r.candidates, comp, sc.top_f, f.best, f.cand_score, f.qvalue);
      // q-values again over the precursors that kept a peak group
      std::vector<float> s2;
      std::vector<uint8_t> d2;
      std::vector<int64_t> rows;
      for (int64_t i = 0; i < lib.size(); ++i)
        if (f.best[i] >= 0) { s2.push_back(f.cand_score[f.best[i]]); d2.push_back(lib.decoy[i]); rows.push_back(i); }
      const auto q2 = qvalues(s2, d2);
      std::fill(f.qvalue.begin(), f.qvalue.end(), 1.f);
      for (size_t k = 0; k < rows.size(); ++k) f.qvalue[rows[k]] = q2[k];
    }
    return f;
  };
  auto tc = std::chrono::steady_clock::now();
  FdrResult f = classify_and_compete();
  if (std::getenv("FASTDIA_TIMING"))
    std::fprintf(stderr, "  classification %.1f s (%lld candidates)\n", seconds_since(tc), (long long)r.scores.n);
  bool prot_ev = p.protein_evidence;
  if (const char* e = std::getenv("FASTDIA_PROT_EVIDENCE")) prot_ev = std::atoi(e) != 0;  // developer aid
  if (prot_ev) {
    // Protein evidence (Alex, 2026-12-17): confident target precursors per protein from the first
    // classification. A decoy carries its target's proteins and gets the same value, so decoys keep
    // modelling false targets inside real proteins and the FDR estimate stays valid.
    std::vector<int32_t> cnt(lib.protein_names.size(), 0);
    for (int64_t i = 0; i < lib.size(); ++i)
      if (!lib.decoy[i] && f.qvalue[i] <= 0.01f)
        for (int64_t a = lib.prot_start[i]; a < lib.prot_stop[i]; ++a) ++cnt[lib.prot_ids[a]];
    // An unpaired decoy borrows a target chosen by a hash of its row, so decoys follow the targets'
    // distribution of this score (a decoy with its own decoy proteins would always get 0).
    std::vector<int64_t> trows;
    for (int64_t i = 0; i < lib.size(); ++i) if (!lib.decoy[i]) trows.push_back(i);
    auto target_of = [&](int64_t i) -> int64_t {
      if (!lib.decoy[i]) return i;
      if (lib.pair[i] >= 0) return lib.pair[i];
      if (trows.empty()) return -1;
      const uint64_t h = static_cast<uint64_t>(i) * 0x9E3779B97F4A7C15ull;
      return trows[(h >> 17) % trows.size()];
    };
    for (int64_t k = 0; k < r.scores.n; ++k) {
      const int64_t i = r.candidates.query[k];
      const int64_t t = target_of(i);  // the target whose proteins these are
      int32_t m = 0;
      const int64_t pr = t >= 0 ? t : i;  // predicted decoys may carry decoy protein names: use the target's
      for (int64_t a = lib.prot_start[pr]; a < lib.prot_stop[pr]; ++a) m = std::max(m, cnt[lib.prot_ids[a]]);
      if (t >= 0 && f.qvalue[t] <= 0.01f) m -= 1;  // leave the target itself out (for its decoy too)
      r.scores.features[k * kNumFeatures + kProtEvidence] = std::log1p(static_cast<float>(std::max(0, m)));
    }
    const char* pxe = std::getenv("FASTDIA_PROT_EXPECT");
    if (pxe && std::atoi(pxe) != 0) {
      // Expected protein evidence (Alex, 2026-12-18): from the confident targets, fit
      // log_area ~ peptide terms (charge, length, m/z) by least squares; a protein's abundance is the
      // median residual of its confident precursors. A peak's deviation from protein abundance + its
      // peptide terms says whether it looks like a peptide this protein should show at this intensity.
      // Decoys use their target's protein (and the target's peptide terms), as for kProtEvidence.
      auto plen = [&](int64_t i) { int n = 0; for (char ch : lib.sequence[i]) n += (ch >= 'A' && ch <= 'Z'); return n; };
      auto terms = [&](int64_t i, double* x) {
        x[0] = 1; x[1] = lib.charge[i] == 2; x[2] = lib.charge[i] >= 3; x[3] = plen(i) / 10.0; x[4] = lib.mz[i] / 1000.0; };
      constexpr int P = 5;
      double A[P][P] = {}, b[P] = {};
      std::vector<int64_t> conf;
      for (int64_t i = 0; i < lib.size(); ++i)
        if (!lib.decoy[i] && f.best[i] >= 0 && f.qvalue[i] <= 0.01f) {
          conf.push_back(i);
          double x[P]; terms(i, x); const double y = r.scores.at(f.best[i], kLogArea);
          for (int u = 0; u < P; ++u) { b[u] += x[u] * y; for (int v = 0; v < P; ++v) A[u][v] += x[u] * x[v]; }
        }
      double beta[P] = {};
      {  // Gauss-Jordan with a small ridge
        double M[P][P + 1];
        for (int u = 0; u < P; ++u) { for (int v = 0; v < P; ++v) M[u][v] = A[u][v] + (u == v ? 1e-6 : 0); M[u][P] = b[u]; }
        for (int c = 0; c < P; ++c) {
          int piv = c; for (int u = c + 1; u < P; ++u) if (std::fabs(M[u][c]) > std::fabs(M[piv][c])) piv = u;
          for (int v = 0; v <= P; ++v) std::swap(M[c][v], M[piv][v]);
          const double d = M[c][c]; if (std::fabs(d) < 1e-12) continue;
          for (int v = 0; v <= P; ++v) M[c][v] /= d;
          for (int u = 0; u < P; ++u) if (u != c) { const double g = M[u][c]; for (int v = 0; v <= P; ++v) M[u][v] -= g * M[c][v]; }
        }
        for (int u = 0; u < P; ++u) beta[u] = M[u][P];
      }
      auto pred = [&](int64_t i) { double x[P]; terms(i, x); double y = 0; for (int u = 0; u < P; ++u) y += beta[u] * x[u]; return y; };
      const size_t NP = lib.protein_names.size();
      std::vector<std::vector<float>> res(NP);
      for (int64_t i : conf) {
        const float e = static_cast<float>(r.scores.at(f.best[i], kLogArea) - pred(i));
        for (int64_t a = lib.prot_start[i]; a < lib.prot_stop[i]; ++a) res[lib.prot_ids[a]].push_back(e);
      }
      std::vector<float> pab(NP, std::numeric_limits<float>::quiet_NaN());
      for (size_t a = 0; a < NP; ++a) if (!res[a].empty()) {
        auto& v = res[a]; std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end()); pab[a] = v[v.size() / 2]; }
      std::vector<float> grad(NP, 0.f);
      for (int64_t i = 0; i < lib.size(); ++i)
        if (!lib.decoy[i] && f.best[i] >= 0 && f.qvalue[i] <= 0.05f)
          for (int64_t a = lib.prot_start[i]; a < lib.prot_stop[i]; ++a) grad[lib.prot_ids[a]] += 1.f - f.qvalue[i] / 0.05f;
      for (int64_t k = 0; k < r.scores.n; ++k) {
        const int64_t i = r.candidates.query[k];
        const int64_t t = target_of(i);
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
        if (best_n > 0) dev = std::clamp(static_cast<float>(r.scores.at(k, kLogArea) - pred(pr) - best_ab), -8.f, 8.f);
        r.scores.features[k * kNumFeatures + kProtAbundDev] = dev;
        r.scores.features[k * kNumFeatures + kProtGraded] = std::log1p(std::max(0.f, g));
      }
    }
    if (std::getenv("FASTDIA_TIMING")) {
      int64_t nd = 0, unp = 0;
      for (int64_t i = 0; i < lib.size(); ++i) if (lib.decoy[i]) { ++nd; unp += lib.pair[i] < 0; }
      std::fprintf(stderr, "  protein evidence: %lld of %lld decoys unpaired\n", (long long)unp, (long long)nd);
    }
    f = classify_and_compete();
  }
  if (const char* e = std::getenv("FASTDIA_SUBTRACT"); e && std::atoi(e) != 0) {
    // Peak subtraction (Alex, 2026-12-18): remove the fitted fragment signal of every confident target
    // (q <= 1%) from a copy of the run, then rescore all other precursors on the cleaned copy and classify
    // again. A confident target and its decoy keep their scores, so every rescored decoy, like every
    // rescored target, loses only signal explained by other precursors.
    const auto ts = std::chrono::steady_clock::now();
    RunIndex clean = run.ms2;
    const int tf = sc.top_f, H = sc.half_width;
    const double tol = sc.ppm * 1e-6, off = sc.ppm_offset * 1e-6;
    std::vector<uint8_t> keep(lib.size(), 0);
    int64_t n_sub = 0;
    double removed = 0;
    for (int64_t i = 0; i < lib.size(); ++i) {
      if (lib.decoy[i] || f.best[i] < 0 || f.qvalue[i] > 0.01f || q.window[i] < 0) continue;
      keep[i] = 1; if (lib.pair[i] >= 0) keep[lib.pair[i]] = 1;
      const int64_t k = f.best[i], fs = q.frag_start[i];
      const int F = static_cast<int>(std::min<int64_t>(tf, q.frag_stop[i] - fs));
      // amplitude: median of area / library intensity over the 3 strongest fragments with signal
      std::vector<double> ratio;
      for (int j = 0; j < F && ratio.size() < 3; ++j)
        if (r.scores.frag_area[k * tf + j] > 0 && q.frag_int[fs + j] > 0) ratio.push_back(r.scores.frag_area[k * tf + j] / q.frag_int[fs + j]);
      if (ratio.empty()) continue;
      std::sort(ratio.begin(), ratio.end());
      const double A = ratio[ratio.size() / 2];
      double prof[64], ps = 0;
      for (int t = -H; t <= H; ++t) { prof[t + H] = std::exp(-0.5 * t * t); ps += prof[t + H]; }
      const int w = q.window[i];
      const auto& st = clean.bucket_start[w];
      auto& cy = clean.cycle[w];
      auto& mzs = clean.mz[w];
      auto& its = clean.intensity[w];
      for (int j = 0; j < F; ++j) {
        const double mzc = q.frag_mz[fs + j] * (1.0 + off), lo = mzc * (1 - tol), hi = mzc * (1 + tol);
        int64_t b0 = clean.bin_of(lo), b1 = clean.bin_of(hi);
        if (b1 < 0 || b0 >= clean.n_bins) continue;
        b0 = std::max<int64_t>(b0, 0); b1 = std::min<int64_t>(b1, clean.n_bins - 1);
        for (int t = -H; t <= H; ++t) {
          const int cyc = r.candidates.apex[k] + t;
          if (cyc < 0 || cyc >= clean.n_cycles) continue;
          double want = A * q.frag_int[fs + j] * prof[t + H] / ps;
          for (int64_t b = b0; b <= b1 && want > 0; ++b) {
            uint32_t a = std::lower_bound(cy.begin() + st[b], cy.begin() + st[b + 1], static_cast<uint32_t>(cyc)) - cy.begin();
            for (; a < st[b + 1] && cy[a] == static_cast<uint32_t>(cyc) && want > 0; ++a) {
              if (mzs[a] < lo || mzs[a] > hi) continue;
              const double d = std::min<double>(its[a], want);
              its[a] -= static_cast<float>(d); want -= d; removed += d;
            }
          }
        }
      }
      ++n_sub;
    }
    Candidates sub;
    std::vector<int64_t> rows;
    for (int64_t k = 0; k < r.scores.n; ++k) {
      const int64_t i = r.candidates.query[k];
      if (keep[i]) continue;
      rows.push_back(k);
      sub.query.push_back(i); sub.apex.push_back(r.candidates.apex[k]);
      sub.score.push_back(r.candidates.score[k]); sub.rank.push_back(r.candidates.rank[k]);
    }
    ScoringParams sc2 = sc; sc2.deconvolve = false; sc2.detection = false;
    const Scores s2 = score_candidates(clean, run.has_ms1() ? &run.ms1 : nullptr, q, sub, sc2);
    auto kept_old = [](int a) {
      return (a >= kDecNeigh && a <= kDecResid) || a == kProtEvidence || (a >= kDetFaintHits && a <= kWinShareZ) ||
             a == kProtAbundDev || a == kProtGraded || a == kClaimedSig || (a >= kMfMs2 && a <= kMfRatio) ||
             a == kSelectionScore;
    };
    for (size_t u = 0; u < rows.size(); ++u)
      for (int a = 0; a < kNumFeatures; ++a)
        if (!kept_old(a)) r.scores.features[rows[u] * kNumFeatures + a] = s2.features[u * kNumFeatures + a];
    std::fprintf(stderr, "  subtraction: %lld confident targets removed (%.3g intensity), %zu candidates rescored, %.1f s\n",
                 (long long)n_sub, removed, rows.size(), seconds_since(ts));
    f = classify_and_compete();
  }
  if (const char* e = std::getenv("FASTDIA_CLAIMED"); e && std::atoi(e) != 0) {
    // Claimed signal (Alex, 2026-12-18): share of each peak's fragments with signal that are also top
    // fragments of a confident target (q <= 1%) of another target/decoy pair in the same window, apex
    // within 2 cycles; library-weighted. Decoys are scored on their own fragments the same way. Used by
    // stage 2 (no extra classification round).
    const int tf = sc.top_f;
    struct Hit { float mz; int32_t apex; int64_t prec; };
    std::vector<std::vector<Hit>> byw;
    for (int64_t i = 0; i < lib.size(); ++i) {
      if (lib.decoy[i] || f.best[i] < 0 || f.qvalue[i] > 0.01f || q.window[i] < 0) continue;
      if (static_cast<size_t>(q.window[i]) >= byw.size()) byw.resize(q.window[i] + 1);
      for (int64_t a = q.frag_start[i], j = 0; a < q.frag_stop[i] && j < tf; ++a, ++j)
        byw[q.window[i]].push_back({q.frag_mz[a], r.candidates.apex[f.best[i]], i});
    }
    for (auto& v : byw) std::sort(v.begin(), v.end(), [](const Hit& x, const Hit& y) { return x.mz < y.mz; });
    const double tol = sc.ppm * 1e-6;
    const std::vector<Hit> none;
#pragma omp parallel for schedule(dynamic, 1024)
    for (int64_t k = 0; k < r.scores.n; ++k) {
      const int64_t i = r.candidates.query[k];
      if (q.window[i] < 0) continue;
      const auto& v = static_cast<size_t>(q.window[i]) < byw.size() ? byw[q.window[i]] : none;
      double wsig = 0, wcl = 0;
      for (int64_t a = q.frag_start[i], j = 0; a < q.frag_stop[i] && j < tf; ++a, ++j) {
        if (r.scores.frag_area[k * tf + j] <= 0) continue;
        const float mz = q.frag_mz[a], w = q.frag_int[a];
        wsig += w;
        auto it = std::lower_bound(v.begin(), v.end(), mz * (1 - tol), [](const Hit& h, double x) { return h.mz < x; });
        for (; it != v.end() && it->mz <= mz * (1 + tol); ++it)
          if (it->prec != i && it->prec != lib.pair[i] && std::abs(it->apex - r.candidates.apex[k]) <= 2) { wcl += w; break; }
      }
      r.scores.features[k * kNumFeatures + kClaimedSig] = static_cast<float>(wsig > 0 ? wcl / wsig : 0.0);
    }
  }
  double st2_q = p.stage2_q;
  if (const char* e = std::getenv("FASTDIA_STAGE2_Q")) st2_q = std::atof(e);  // developer aid; 0 = off
  const std::vector<int64_t> trace_post_best = f.best;
  const std::vector<float> trace_post_q = f.qvalue;
  std::vector<uint8_t> trace_stage2(lib.size(), 0);
  for (int64_t i = 0; i < lib.size(); ++i) trace_stage2[i] = st2_q > 0 && f.best[i] >= 0 && f.qvalue[i] <= st2_q;
  if (st2_q > 0) {
    // Stage 2 (Alex, 2026-12-17: accept low scores first, clean up later): the best peaks of targets
    // and decoys down to q = st2_q are rescored by boosted trees trained on just those, 5-fold
    // cross-validated by target/decoy pair, with the stage-1 score as one input. They rank above all
    // other peaks; q-values are recomputed over everything, so the FDR stays decoys / targets.
    bool dc = p.dc_profiles;
    if (const char* e = std::getenv("FASTDIA_DC_PROFILES")) dc = std::atoi(e) != 0;  // developer aid
    std::vector<int> fs;
    for (int a = 0; a < kNumFeatures; ++a) if (is_classifier_feature(a)) fs.push_back(a);
    if (dc) {
      // In-between deconvolution (Alex, 2026-12-17): only for the peaks stage 2 rescores, fit the
      // neighbours on every scan of the peak and recompute the main scores on the cleaned traces.
      const auto td = std::chrono::steady_clock::now();
      std::vector<int64_t> cands;
      for (int64_t i = 0; i < lib.size(); ++i)
        if (f.best[i] >= 0 && f.qvalue[i] <= st2_q) cands.push_back(f.best[i]);
      deconvolve_profiles(run.ms2, q, r.candidates, sc, cands, r.scores);
      for (int a : {kDcCorr, kDcCount, kDcMatched, kDcAngle}) fs.push_back(a);
      if (std::getenv("FASTDIA_TIMING"))
        std::fprintf(stderr, "  profile deconvolution: %zu peaks, %lld with neighbours, %.1f s\n", cands.size(),
                     static_cast<long long>(r.scores.n_deconvolved), seconds_since(td));
    }
    bool pick = p.stage2_pick_peak;
    if (const char* e = std::getenv("FASTDIA_ST2_PEAK")) pick = std::atoi(e) != 0;  // developer aid
    std::vector<int64_t> rows, rcand;  // precursor and candidate of each stage-2 row
    if (pick) {
      // every candidate of the precursors kept to st2_q; the trees train on the best peaks only and
      // then choose each precursor's peak among its candidates (DIA-NN 1.7.12 scores all peaks and
      // lets the classifier pick)
      std::vector<uint8_t> keep(lib.size(), 0);
      for (int64_t i = 0; i < lib.size(); ++i) keep[i] = f.best[i] >= 0 && f.qvalue[i] <= st2_q;
      for (int64_t k = 0; k < r.scores.n; ++k)
        if (keep[r.candidates.query[k]]) { rows.push_back(r.candidates.query[k]); rcand.push_back(k); }
    } else {
      for (int64_t i = 0; i < lib.size(); ++i)
        if (f.best[i] >= 0 && f.qvalue[i] <= st2_q) { rows.push_back(i); rcand.push_back(f.best[i]); }
    }
    bool ext = p.ext_features;
    if (const char* e = std::getenv("FASTDIA_EXT")) ext = std::atoi(e) != 0;  // developer aid: 1 all, 2 compact
    std::vector<float> E;
    std::vector<int> ecols;  // which extended features stage 2 uses
    if (ext) {
      int mode = 2;
      if (const char* e = std::getenv("FASTDIA_EXT")) mode = std::atoi(e);
      for (int a = 0; a < ext_feature_count(); ++a) {
        const std::string nm = ext_feature_name(a);
        const bool vec = nm.rfind("e_corr", 0) == 0 || nm.rfind("e_sig", 0) == 0 || nm.rfind("e_ref", 0) == 0 ||
                         nm.rfind("e_acc", 0) == 0 || nm.rfind("e_shape", 0) == 0 || nm.rfind("e_aa_", 0) == 0;
        if (mode == 1 || !vec) ecols.push_back(a);
      }
      const std::vector<int64_t>& cands = rcand;
      std::vector<float> all;
      ext_features(run.ms2, run.has_ms1() ? &run.ms1 : nullptr, q, r.candidates, sc, lib.sequence, cands, all);
      const int NA = ext_feature_count();
      E.resize(cands.size() * ecols.size());
      for (size_t z = 0; z < cands.size(); ++z)
        for (size_t a = 0; a < ecols.size(); ++a) E[z * ecols.size() + a] = all[z * NA + ecols[a]];
    }
    const int NE = static_cast<int>(ecols.size());
    const int D = static_cast<int>(fs.size()) + 1 + NE;
    std::vector<float> X(rows.size() * D);
    std::vector<uint8_t> y(rows.size());
    std::vector<int> fold(rows.size());
    int64_t npos = 0;
    std::vector<uint8_t> train(rows.size());
    for (size_t k = 0; k < rows.size(); ++k) {
      const int64_t i = rows[k], c = rcand[k];
      train[k] = (c == f.best[i]);
      const int NF = static_cast<int>(fs.size());
      for (int a = 0; a < NF; ++a) X[k * D + a] = r.scores.at(c, fs[a]);
      X[k * D + NF] = f.cand_score[c];
      for (int a = 0; a < NE; ++a) X[k * D + NF + 1 + a] = E[k * NE + a];
      y[k] = !lib.decoy[i];
      npos += y[k] && train[k];
      const int64_t key = lib.pair[i] >= 0 ? std::min(i, lib.pair[i]) : i;
      fold[k] = static_cast<int>((static_cast<uint64_t>(key) * 0x9E3779B97F4A7C15ull >> 33) % 5);
    }
    if (npos >= 200 && static_cast<int64_t>(rows.size()) - npos >= 50) {
      const auto tg = std::chrono::steady_clock::now();
      const auto pred = gbt_cross_predict(X, y, fold, static_cast<int64_t>(rows.size()), D, 5, GbtParams{}, &train);
      if (std::getenv("FASTDIA_TIMING"))
        std::fprintf(stderr, "  stage 2 trees %.1f s (%zu rows x %d)\n", seconds_since(tg), rows.size(), D);
      float lo = std::numeric_limits<float>::infinity(), hi = -lo;
      for (size_t k = 0; k < rows.size(); ++k) { lo = std::min(lo, static_cast<float>(pred[k])); }
      for (int64_t i = 0; i < lib.size(); ++i) if (f.best[i] >= 0) hi = std::max(hi, f.cand_score[f.best[i]]);
      if (pick) {  // each precursor's peak = its candidate with the highest stage-2 score
        std::vector<double> bestp(lib.size(), -std::numeric_limits<double>::infinity());
        for (size_t k = 0; k < rows.size(); ++k)
          if (pred[k] > bestp[rows[k]]) { bestp[rows[k]] = pred[k]; f.best[rows[k]] = rcand[k]; }
      }
      for (size_t k = 0; k < rows.size(); ++k)  // shift above every stage-1 score
        if (rcand[k] == f.best[rows[k]]) f.cand_score[rcand[k]] = static_cast<float>(pred[k]) - lo + hi + 1.f;
      std::vector<float> s2;
      std::vector<uint8_t> d2;
      std::vector<int64_t> all;
      for (int64_t i = 0; i < lib.size(); ++i)
        if (f.best[i] >= 0) { s2.push_back(f.cand_score[f.best[i]]); d2.push_back(lib.decoy[i]); all.push_back(i); }
      const auto q2 = qvalues(s2, d2);
      std::fill(f.qvalue.begin(), f.qvalue.end(), 1.f);
      for (size_t k = 0; k < all.size(); ++k) f.qvalue[all[k]] = q2[k];
    }
  }
  if (times) times->fdr += seconds_since(t);
  if (const char* dump = std::getenv("FASTDIA_DUMP_TRACE")) {  // developer aid (2026-12-19): where IDs drop out
    // One row per target precursor with candidates: its candidate apexes and stage-1 scores, the stage-1
    // winner and q before competition (after protein evidence), the q after competition (1 if competition
    // removed it), whether it entered stage 2, and the final peak and q.
    std::vector<std::vector<int64_t>> cand_of(lib.size());
    for (int64_t k = 0; k < r.scores.n; ++k) cand_of[r.candidates.query[k]].push_back(k);
    std::FILE* o = std::fopen(dump, "w");
    std::fprintf(o, "prec\tsequence\tcharge\tdecoy\tc_rts\tc_scores\ts1_rt\ts1_q\tcompeted\ts1c_q\tstage2\tfinal_rt\tfinal_q\n");
    for (int64_t i = 0; i < lib.size(); ++i) {
      if (cand_of[i].empty()) continue;
      std::string rts, scs;
      for (int64_t k : cand_of[i]) {
        char b[64];
        std::snprintf(b, sizeof b, "%s%.4f", rts.empty() ? "" : ",", run.rt_of_cycle(r.candidates.apex[k])); rts += b;
        std::snprintf(b, sizeof b, "%s%.4g", scs.empty() ? "" : ",", trace_score_pre.empty() ? 0.f : trace_score_pre[k]); scs += b;
      }
      const int64_t b0 = trace_best_pre.empty() ? -1 : trace_best_pre[i];
      const bool competed = b0 >= 0 && trace_post_best[i] < 0;
      const int64_t bf = f.best[i];
      std::fprintf(o, "%lld\t%s\t%d\t%d\t%s\t%s\t%.4f\t%.5g\t%d\t%.5g\t%d\t%.4f\t%.5g\n", (long long)i, lib.sequence[i].c_str(),
                   int(lib.charge[i]), int(lib.decoy[i]), rts.c_str(), scs.c_str(),
                   b0 >= 0 ? run.rt_of_cycle(r.candidates.apex[b0]) : -1.0, b0 >= 0 ? trace_q_pre[i] : 1.f, int(competed),
                   trace_post_q[i], int(trace_stage2[i]), bf >= 0 ? run.rt_of_cycle(r.candidates.apex[bf]) : -1.0, f.qvalue[i]);
    }
    std::fclose(o);
    // <dump>.feat: float32, one row per line of the TSV above (same order), kNumFeatures scores of the
    // stage-1 winner before competition (zeros if none)
    std::FILE* b = std::fopen((std::string(dump) + ".feat").c_str(), "wb");
    std::vector<float> row(kNumFeatures);
    for (int64_t i = 0; i < lib.size(); ++i) {
      if (cand_of[i].empty()) continue;
      const int64_t b0 = trace_best_pre.empty() ? -1 : trace_best_pre[i];
      for (int a = 0; a < kNumFeatures; ++a) row[a] = b0 >= 0 ? r.scores.at(b0, a) : 0.f;
      std::fwrite(row.data(), sizeof(float), row.size(), b);
    }
    std::fclose(b);
  }
  if (const char* dump = std::getenv("FASTDIA_DUMP_RICH")) {  // developer aid (2026-12-18): network study
    // Per precursor (best peak), rows with q <= 0.5 plus a 10% hash sample of the rest: float32 matrix
    // <dump>.bin (rows x D) and <dump>.tsv (row metadata). D = 12x15 fragment XICs (apex +-7 cycles) +
    // 3x15 MS1 isotope XICs + 12 library intensities + kNumFeatures scores.
    const int TF = 12, HW = 7, WW = 2 * HW + 1, D = TF * WW + 3 * WW + TF + kNumFeatures;
    const double tol = sc.ppm * 1e-6, off = sc.ppm_offset * 1e-6, tol1 = sc.ms1_ppm * 1e-6, off1 = sc.ms1_ppm_offset * 1e-6;
    const bool m1 = run.has_ms1() && q.prec_mz && q.charge;
    std::vector<int64_t> sel;
    for (int64_t i = 0; i < lib.size(); ++i) {
      if (f.best[i] < 0 || q.window[i] < 0) continue;
      const uint64_t h = static_cast<uint64_t>(i) * 0x9E3779B97F4A7C15ull;
      if (f.qvalue[i] <= 0.5f || (h >> 40) % 10 == 0) sel.push_back(i);
    }
    std::vector<float> X(sel.size() * static_cast<size_t>(D), 0.f);
#pragma omp parallel for schedule(dynamic, 256)
    for (int64_t u = 0; u < static_cast<int64_t>(sel.size()); ++u) {
      const int64_t i = sel[u], k = f.best[i], fs = q.frag_start[i];
      float* x = &X[u * static_cast<size_t>(D)];
      const int F = static_cast<int>(std::min<int64_t>(TF, q.frag_stop[i] - fs));
      const int c0 = r.candidates.apex[k] - HW;
      for (int j = 0; j < F; ++j) {
        const double mzc = q.frag_mz[fs + j] * (1.0 + off);
        run.ms2.xic(q.window[i], mzc * (1 - tol), mzc * (1 + tol), c0, c0 + WW, x + j * WW);
        x[TF * WW + 3 * WW + j] = q.frag_int[fs + j];
      }
      if (m1) {
        const int z = std::max<int>(1, q.charge[i]);
        for (int j = 0; j < 3; ++j) {
          const double mz = q.prec_mz[i] * (1.0 + off1) + j * 1.0033548 / z;
          run.ms1.xic(0, mz * (1 - tol1), mz * (1 + tol1), c0, c0 + WW, x + TF * WW + j * WW);
        }
      }
      for (int a = 0; a < kNumFeatures; ++a) x[TF * WW + 3 * WW + TF + a] = r.scores.at(k, a);
    }
    std::FILE* b = std::fopen((std::string(dump) + ".bin").c_str(), "wb");
    std::fwrite(X.data(), sizeof(float), X.size(), b); std::fclose(b);
    std::FILE* o = std::fopen((std::string(dump) + ".tsv").c_str(), "w");
    std::fprintf(o, "row\tprec\tsequence\tcharge\tdecoy\tqvalue\tscore\tapex_rt\tD=%d\n", D);
    for (size_t u = 0; u < sel.size(); ++u) {
      const int64_t i = sel[u], k = f.best[i];
      std::fprintf(o, "%zu\t%lld\t%s\t%d\t%d\t%.5g\t%.5g\t%.4f\n", u, (long long)i, lib.sequence[i].c_str(), int(lib.charge[i]),
                   int(lib.decoy[i]), f.qvalue[i], f.cand_score[k], run.rt_of_cycle(r.candidates.apex[k]));
    }
    std::fclose(o);
    std::fprintf(stderr, "  rich dump: %zu rows x %d\n", sel.size(), D);
  }
  if (const char* dump = std::getenv("FASTDIA_DUMP_CLAIMED")) {  // developer aid (2026-12-18): signal claimed by IDs
    // For each precursor's best peak: share of its top fragments with signal whose m/z (+-ppm) is also a
    // top fragment of a confident target (q <= 1%, another precursor) in the same window with apex
    // within 2 cycles; weighted by library intensity.
    const int tf = sc.top_f;
    struct Hit { float mz; int32_t apex; int64_t prec; };
    std::vector<std::vector<Hit>> byw;
    for (int64_t i = 0; i < lib.size(); ++i) {
      if (lib.decoy[i] || f.best[i] < 0 || f.qvalue[i] > 0.01f || q.window[i] < 0) continue;
      if (static_cast<size_t>(q.window[i]) >= byw.size()) byw.resize(q.window[i] + 1);
      const int64_t k = f.best[i];
      for (int64_t a = q.frag_start[i], j = 0; a < q.frag_stop[i] && j < tf; ++a, ++j)
        byw[q.window[i]].push_back({q.frag_mz[a], r.candidates.apex[k], i});
    }
    for (auto& v : byw) std::sort(v.begin(), v.end(), [](const Hit& x, const Hit& y) { return x.mz < y.mz; });
    std::FILE* o = std::fopen(dump, "w");
    std::fprintf(o, "prec\tdecoy\tqvalue\tscore\tn_sig\tclaimed_n\tclaimed_w\tclaimed_sig_w\n");
    const double tol = sc.ppm * 1e-6;
    for (int64_t i = 0; i < lib.size(); ++i) {
      if (f.best[i] < 0 || q.window[i] < 0) continue;
      const int64_t k = f.best[i];
      const auto& v = static_cast<size_t>(q.window[i]) < byw.size() ? byw[q.window[i]] : std::vector<Hit>();
      double wall = 0, wcl = 0, wsig = 0, wsigcl = 0; int nsig = 0, ncl = 0;
      for (int64_t a = q.frag_start[i], j = 0; a < q.frag_stop[i] && j < tf; ++a, ++j) {
        const float mz = q.frag_mz[a], w = q.frag_int[a];
        const bool sig = r.scores.frag_area[k * tf + j] > 0;
        bool cl = false;
        auto it = std::lower_bound(v.begin(), v.end(), mz * (1 - tol), [](const Hit& h, double x) { return h.mz < x; });
        for (; it != v.end() && it->mz <= mz * (1 + tol); ++it)
          if (it->prec != i && it->prec != lib.pair[i] && std::abs(it->apex - r.candidates.apex[k]) <= 2) { cl = true; break; }
        wall += w; wcl += cl ? w : 0;
        if (sig) { ++nsig; wsig += w; if (cl) { wsigcl += w; ++ncl; } }
      }
      std::fprintf(o, "%lld\t%d\t%.5g\t%.5g\t%d\t%d\t%.4f\t%.4f\n", (long long)i, int(lib.decoy[i]), f.qvalue[i],
                   r.candidates.score.empty() ? 0.f : f.cand_score[k], nsig, ncl, wall > 0 ? wcl / wall : 0.,
                   wsig > 0 ? wsigcl / wsig : 0.);
    }
    std::fclose(o);
  }
  if (const char* dump = std::getenv("FASTDIA_DUMP_FEATURES")) {  // developer aid: candidate features
    std::ofstream o(dump);
    o << "row\tprec\tmz\tdecoy\tentrap\tapex_rt\tlib_rt\tpred_rt\tscore\tis_best\tqvalue";
    for (int f = 0; f < kNumFeatures; ++f) o << '\t' << feature_name(f);
    o << '\n';
    for (int64_t k = 0; k < r.scores.n; ++k) {
      const int64_t i = r.candidates.query[k];
      bool ent = lib.prot_stop[i] > lib.prot_start[i];
      for (int64_t a = lib.prot_start[i]; a < lib.prot_stop[i]; ++a)
        ent = ent && lib.protein_names[lib.prot_ids[a]].find("ENTRAP") != std::string::npos;
      o << i << '\t' << diann_style(lib.sequence[i]) << int(lib.charge[i]) << '\t' << lib.mz[i] << '\t' << int(lib.decoy[i]) << '\t' << int(ent) << '\t' << run.rt_of_cycle(r.candidates.apex[k]) << '\t' << lib.rt[i] << '\t' << cal.predict_rt(lib.rt[i], lib.sequence[i]) << '\t'
        << f.cand_score[k] << '\t' << int(f.best[i] == k) << '\t' << f.qvalue[i];
      for (int f = 0; f < kNumFeatures; ++f) o << '\t' << r.scores.at(k, f);
      o << '\n';
    }
  }

  if (const char* dump = std::getenv("FASTDIA_DUMP_EXT")) {  // developer aid: best peaks, base + extended features
    std::vector<int64_t> rows, cands;
    for (int64_t i = 0; i < lib.size(); ++i)
      if (f.best[i] >= 0 && (!lib.decoy[i] || (static_cast<uint64_t>(i) * 0x9E3779B97F4A7C15ull >> 40) % 7 == 0)) {
        rows.push_back(i); cands.push_back(f.best[i]);
      }
    std::vector<float> E;
    ext_features(run.ms2, run.has_ms1() ? &run.ms1 : nullptr, q, r.candidates, sc, lib.sequence, cands, E);
    const int NE = ext_feature_count();
    std::vector<float> RM;
    const bool rawm = std::getenv("FASTDIA_DUMP_RAW") != nullptr;
    const int NR = rawm ? raw_matrix_width() : 0;
    if (rawm) raw_matrix(run.ms2, q, r.candidates, sc, cands, RM);
    std::ofstream o(dump);
    o << "prec\tdecoy\tentrap\tapex_rt\tscore\tqvalue";
    for (int a = 0; a < kNumFeatures; ++a) o << '\t' << feature_name(a);
    for (int a = 0; a < NE; ++a) o << '\t' << ext_feature_name(a);
    for (int a = 0; a < NR; ++a) o << "\traw" << a;
    o << '\n';
    o.precision(5);
    for (size_t z = 0; z < rows.size(); ++z) {
      const int64_t i = rows[z], k = cands[z];
      bool ent = lib.prot_stop[i] > lib.prot_start[i];
      for (int64_t a = lib.prot_start[i]; a < lib.prot_stop[i]; ++a)
        ent = ent && lib.protein_names[lib.prot_ids[a]].find("ENTRAP") != std::string::npos;
      o << diann_style(lib.sequence[i]) << int(lib.charge[i]) << '\t' << int(lib.decoy[i]) << '\t' << int(ent) << '\t'
        << run.rt_of_cycle(r.candidates.apex[k]) << '\t' << f.cand_score[k] << '\t' << f.qvalue[i];
      for (int a = 0; a < kNumFeatures; ++a) o << '\t' << r.scores.at(k, a);
      for (int a = 0; a < NE; ++a) o << '\t' << E[z * NE + a];
      for (int a = 0; a < NR; ++a) o << '\t' << RM[z * NR + a];
      o << '\n';
    }
  }

  const int64_t n = lib.size();
  r.best = f.best;
  r.qvalue = f.qvalue;
  r.score.assign(n, -std::numeric_limits<float>::infinity());
  r.rt_obs.assign(n, std::numeric_limits<double>::quiet_NaN());
  r.quantity.assign(n, 0.f);
  std::vector<float> areas;
  for (int64_t i = 0; i < n; ++i) {
    const int64_t k = r.best[i];
    if (k < 0) continue;
    r.score[i] = f.cand_score[k];
    r.rt_obs[i] = run.rt_of_cycle(r.candidates.apex[k]);
    // Step 10 (first version): sum of the 3 largest fragment areas.
    areas.assign(r.scores.frag_area.begin() + k * sc.top_f, r.scores.frag_area.begin() + (k + 1) * sc.top_f);
    std::partial_sort(areas.begin(), areas.begin() + std::min<size_t>(3, areas.size()), areas.end(),
                      std::greater<float>());
    for (size_t j = 0; j < std::min<size_t>(3, areas.size()); ++j) r.quantity[i] += areas[j];
  }
  if (times) times->total += seconds_since(t0);
  return r;
}

// ---------------------------------------------------------------- step 6
namespace {

Calibration fit(const Library& lib, const RunResult& r, const CalibrationParams& cp, const Calibration& prev) {
  std::vector<std::pair<double, double>> pts;  // (lib rt, obs rt)
  std::vector<int64_t> pt_row;
  std::vector<double> ppm, ppm1;
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (lib.decoy[i] || r.qvalue[i] > cp.fdr || r.best[i] < 0) continue;
    pts.emplace_back(lib.rt[i], r.rt_obs[i]);
    pt_row.push_back(i);
    ppm.push_back(r.scores.at(r.best[i], kMassErrSigned));
    if (r.scores.at(r.best[i], kMs1LogInt) > 0) ppm1.push_back(r.scores.at(r.best[i], kMs1PpmSigned));
  }
  Calibration c = prev;
  c.n_ids = static_cast<int64_t>(pts.size());
  if (pts.size() < 10) return c;
  {
    std::vector<size_t> o(pts.size());
    std::iota(o.begin(), o.end(), size_t{0});
    std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return pts[a] < pts[b]; });
    std::vector<std::pair<double, double>> p2(pts.size());
    std::vector<int64_t> r2(pts.size());
    for (size_t k = 0; k < o.size(); ++k) { p2[k] = pts[o[k]]; r2[k] = pt_row[o[k]]; }
    pts.swap(p2); pt_row.swap(r2);
  }
  // Binned medians -> monotone piecewise-linear model.
  const size_t nb = std::clamp<size_t>(pts.size() / 25, 2, static_cast<size_t>(cp.max_knots));
  c.rt.x.clear(); c.rt.y.clear();
  for (size_t b = 0; b < nb; ++b) {
    const size_t a = b * pts.size() / nb, e = (b + 1) * pts.size() / nb;
    std::vector<double> xs, ys;
    for (size_t k = a; k < e; ++k) { xs.push_back(pts[k].first); ys.push_back(pts[k].second); }
    const double mx = quantile(xs, 0.5), my = quantile(ys, 0.5);
    if (!c.rt.x.empty() && mx <= c.rt.x.back()) continue;
    c.rt.x.push_back(mx);
    c.rt.y.push_back(c.rt.y.empty() ? my : std::max(my, c.rt.y.back()));
  }
  // Composition correction of the curve's residuals (ridge, lambda 1, residuals > 1 min left out).
  c.rt_corr.clear();
  if (cp.rt_correction && static_cast<int64_t>(pts.size()) >= cp.rt_corr_min_ids) {
    constexpr int D = kRtCorrFeatures;
    std::vector<double> AtA(D * D, 0.0), Atb(D, 0.0), v(D);
    for (size_t k = 0; k < pts.size(); ++k) {
      const double e = pts[k].second - c.rt.predict(pts[k].first);
      if (std::abs(e) > 1.0) continue;
      rt_corr_features(lib.sequence[pt_row[k]], v.data());
      for (int a = 0; a < D; ++a) {
        Atb[a] += v[a] * e;
        for (int b = 0; b < D; ++b) AtA[a * D + b] += v[a] * v[b];
      }
    }
    for (int a = 0; a < D; ++a) AtA[a * D + a] += 1.0;
    // Cholesky solve (AtA is symmetric positive definite after the ridge term)
    std::vector<double> L(D * D, 0.0);
    bool ok = true;
    for (int i = 0; i < D && ok; ++i)
      for (int j = 0; j <= i; ++j) {
        double sum = AtA[i * D + j];
        for (int k = 0; k < j; ++k) sum -= L[i * D + k] * L[j * D + k];
        if (i == j) { if (sum <= 0) { ok = false; break; } L[i * D + i] = std::sqrt(sum); }
        else L[i * D + j] = sum / L[j * D + j];
      }
    if (ok) {
      std::vector<double> z(D), w(D);
      for (int i = 0; i < D; ++i) { double sum = Atb[i]; for (int k = 0; k < i; ++k) sum -= L[i * D + k] * z[k]; z[i] = sum / L[i * D + i]; }
      for (int i = D - 1; i >= 0; --i) { double sum = z[i]; for (int k = i + 1; k < D; ++k) sum -= L[k * D + i] * w[k]; w[i] = sum / L[i * D + i]; }
      c.rt_corr = w;
    }
  }
  std::vector<double> res;
  const bool tol_raw = std::getenv("FASTDIA_RT_TOL_RAW");  // developer aid: window from uncorrected residuals
  for (size_t k = 0; k < pts.size(); ++k)
    res.push_back(std::abs(pts[k].second - (tol_raw ? c.rt.predict(pts[k].first) : c.predict_rt(pts[k].first, lib.sequence[pt_row[k]]))));
  c.rt_tol = std::max(cp.min_rt_tol, cp.tol_factor * quantile(res, cp.tol_quantile));
  if (std::getenv("FASTDIA_TIMING"))
    std::fprintf(stderr, "  rt fit: %zu ids, %zu knots%s, residual median %.3f q90 %.3f q95 %.3f min\n", pts.size(), c.rt.x.size(), c.rt_corr.empty() ? "" : " + composition",
                 quantile(res, 0.5), quantile(res, 0.9), quantile(res, 0.95));
  c.ppm_offset = quantile(ppm, 0.5);
  std::vector<double> dev;
  for (double e : ppm) dev.push_back(std::abs(e - c.ppm_offset));
  c.ppm_tol = std::max(cp.min_ppm_tol, cp.tol_factor * quantile(dev, cp.tol_quantile));
  c.ppm_tol = std::min(c.ppm_tol, prev.ppm_tol);  // never widen
  if (ppm1.size() >= 10) {
    c.ms1_ppm_offset = quantile(ppm1, 0.5);
    std::vector<double> dev1;
    for (double e : ppm1) dev1.push_back(std::abs(e - c.ms1_ppm_offset));
    c.ms1_ppm_tol = std::min(prev.ms1_ppm_tol, std::max(cp.min_ppm_tol, cp.tol_factor * quantile(dev1, cp.tol_quantile)));
  }
  return c;
}

}  // namespace

Calibration calibrate(const Library& lib, const DiaRun& run, const SearchParams& p, StepTimes* times) {
  const auto t0 = std::chrono::steady_clock::now();
  CalibrationParams cp = p.calibration;
  if (const char* e = std::getenv("FASTDIA_MIN_PPM")) cp.min_ppm_tol = std::atof(e);  // developer aid
  if (const char* e = std::getenv("FASTDIA_RT_CORR")) cp.rt_correction = std::atoi(e) != 0;  // developer aid
  std::vector<int64_t> targets;
  for (int64_t i = 0; i < lib.size(); ++i)
    if (!lib.decoy[i] && run.window_of(lib.mz[i]) >= 0) targets.push_back(i);
  std::mt19937_64 rng(cp.seed);
  // Fisher-Yates with our own index draw, so the order is identical on every platform.
  for (size_t k = targets.size(); k > 1; --k) std::swap(targets[k - 1], targets[rng() % k]);

  SearchParams sp = p;
  sp.selection.n_candidates = 1;  // as in calibration rounds of AlphaDIA
  sp.protein_evidence = false;     // too few IDs per protein in the calibration subsets
  sp.fdr.nonlinear = false;       // too few IDs in calibration subsets for the MLP
  sp.scoring.detection = false;   // costs time; using it in calibration gave no IDs (2026-12-17)

  Calibration cal = Calibration::initial(run, cp.initial_ppm);
  int64_t size = std::min<int64_t>(cp.start_size, targets.size());
  for (int round = 0; round < cp.max_rounds; ++round) {
    std::vector<int64_t> rows(targets.begin(), targets.begin() + size);
    for (int64_t i = 0; i < size; ++i)
      if (lib.pair[targets[i]] >= 0) rows.push_back(lib.pair[targets[i]]);
    std::sort(rows.begin(), rows.end());
    const Library sub = subset(lib, rows);
    const RunResult r = search(sub, run, cal, sp);
    const int64_t ids = r.n_ids(cp.fdr, sub);
    if (ids < cp.min_ids && size < static_cast<int64_t>(targets.size()) && size < cp.max_size) {
      size = std::min<int64_t>({size * 2, static_cast<int64_t>(targets.size()), cp.max_size});
      cal.rounds = round + 1;
      continue;
    }
    const Calibration next = fit(sub, r, cp, cal);
    const bool converged = cal.rt_tol < 1e8 && next.rt_tol > 0.8 * cal.rt_tol && next.ppm_tol > 0.8 * cal.ppm_tol;
    cal = next;
    cal.rounds = round + 1;
    if (converged) break;
  }
  // Final calibration fit on a larger random fraction of the library, scored like the main search
  // (MLP on, all candidates), so the RT model has many more IDs and knots before the single
  // main pass (Alex's question, 2026-12-16: one pass with a tighter window instead of two passes).
  double frac = cp.final_fraction;
  if (const char* e = std::getenv("FASTDIA_CAL_FRACTION")) frac = std::atof(e);  // developer aid
  if (frac > 0) {
    const int64_t m = std::min<int64_t>(targets.size(), static_cast<int64_t>(frac * targets.size()));
    std::vector<int64_t> rows(targets.begin(), targets.begin() + m);
    for (int64_t i = 0; i < m; ++i)
      if (lib.pair[targets[i]] >= 0) rows.push_back(lib.pair[targets[i]]);
    std::sort(rows.begin(), rows.end());
    const Library sub = subset(lib, rows);
    SearchParams fp = p;
    fp.second_pass = false;
    fp.protein_evidence = false;
    fp.scoring.detection = false;
    const RunResult r = search(sub, run, cal, fp);
    CalibrationParams c2 = cp;
    c2.max_knots = cp.final_knots;
    const Calibration next = fit(sub, r, c2, cal);
    if (next.n_ids >= cp.min_ids) {
      cal = next;
      cal.rounds += 1;
    }
  }
  if (times) times->calibration += seconds_since(t0);
  return cal;
}

RunResult search_run(const Library& lib, const DiaRun& run, const SearchParams& p, Calibration* cal_out,
                     StepTimes* times) {
  Calibration cal = calibrate(lib, run, p, times);
  RunResult r = search(lib, run, cal, p, times);
  bool second = p.second_pass;
  if (const char* e = std::getenv("FASTDIA_SECOND_PASS")) second = std::atoi(e) != 0;  // developer aid
  if (second) {
    // Two-pass search (as described for DIA-NN): refit RT and mass on all first-pass IDs,
    // which are many more than the calibration subset had, then search again.
    CalibrationParams cp = p.calibration;
    cp.max_knots = p.second_pass_knots;
    Calibration c2 = fit(lib, r, cp, cal);
    if (c2.n_ids >= cp.min_ids) {
      c2.rounds = cal.rounds + 1;
      cal = c2;
      if (const char* e = std::getenv("FASTDIA_RT_TOL_FACTOR")) cal.rt_tol *= std::atof(e);  // developer aid
      r = search(lib, run, cal, p, times);
    }
  }
  if (cal_out) *cal_out = cal;
  return r;
}

std::string diann_style(const std::string& seq) {
  std::string o;
  for (char c : seq) {
    if (c == 'm') o += "M(UniMod:35)";
    else if (c == 'C') o += "C(UniMod:4)";
    else o += c;
  }
  return o;
}

void write_report(const std::string& path, const Library& lib, const DiaRun& run, const RunResult& r,
                  double fdr) {
  std::ofstream o(path);
  if (!o) throw std::runtime_error("cannot write " + path);
  o.precision(8);
  o << "run\tmodified_sequence\tstripped_sequence\tcharge\tprecursor_id\tmz\tdecoy\tproteins\trt_pred_norm\trt_obs"
       "\tscore\tqvalue\tquantity\tprotein_group\tpg_qvalue\tgenes\tgg_qvalue\n";
  const GroupFdr pg = group_fdr(lib, r.score, false), gg = group_fdr(lib, r.score, true);
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (r.qvalue[i] > fdr) continue;
    const std::string mod = diann_style(lib.sequence[i]);
    std::string stripped = lib.sequence[i];
    for (char& c : stripped) if (c == 'm') c = 'M';
    o << run.name << '\t' << mod << '\t' << stripped << '\t' << int(lib.charge[i]) << '\t' << mod << int(lib.charge[i])
      << '\t' << lib.mz[i] << '\t' << int(lib.decoy[i]) << '\t';
    for (int64_t k = lib.prot_start[i]; k < lib.prot_stop[i]; ++k)
      o << (k > lib.prot_start[i] ? ";" : "") << lib.protein_names[lib.prot_ids[k]];
    o << '\t' << lib.rt[i] << '\t' << r.rt_obs[i] << '\t' << r.score[i] << '\t' << r.qvalue[i] << '\t'
      << r.quantity[i];
    const int32_t a = pg.of_row[i], b = gg.of_row[i];
    o << '\t' << (a >= 0 ? pg.name[a] : "") << '\t' << (a >= 0 ? pg.qvalue[a] : 1.f) << '\t'
      << (b >= 0 ? gg.name[b] : "") << '\t' << (b >= 0 ? gg.qvalue[b] : 1.f) << '\n';
  }
}

}  // namespace fastdia
