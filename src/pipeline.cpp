#include <cstring>
#include "fastdia/mods.hpp"
#include "fastdia/pipeline.hpp"
#include "fastdia/qc_model.hpp"
#include "fastdia/gbt.hpp"
#include "fastdia/ext_features.hpp"
#include "fastdia/progress.hpp"
#include "fastdia/protein_fdr.hpp"
#include "fastdia/experiments.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <functional>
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
    v[21] += mod_count(c);  // modifications (oxidised Met, ...)
    if (const char b = base_aa(c)) c = b;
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

namespace {

// q-values again over the precursors that keep a peak group (after competition or rescoring).
void requalify(const Library& lib, FdrResult& f) {
  std::vector<float> s2;
  std::vector<uint8_t> d2;
  std::vector<int64_t> rows;
  for (int64_t i = 0; i < lib.size(); ++i)
    if (f.best[i] >= 0) { s2.push_back(f.cand_score[f.best[i]]); d2.push_back(lib.decoy[i]); rows.push_back(i); }
  const auto q2 = qvalues(s2, d2);
  std::fill(f.qvalue.begin(), f.qvalue.end(), 1.f);
  for (size_t k = 0; k < rows.size(); ++k) f.qvalue[rows[k]] = q2[k];
}

// The target whose proteins each row uses: itself for a target, its partner for a paired decoy, and
// for an unpaired decoy a target chosen by a hash of its row, so decoys follow the targets'
// distribution of protein scores (a decoy with its own decoy proteins would always get 0).
std::vector<int64_t> protein_targets(const Library& lib) {
  std::vector<int64_t> trows;
  for (int64_t i = 0; i < lib.size(); ++i) if (!lib.decoy[i]) trows.push_back(i);
  std::vector<int64_t> t(lib.size(), -1);
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (!lib.decoy[i]) t[i] = i;
    else if (lib.pair[i] >= 0) t[i] = lib.pair[i];
    else if (!trows.empty()) t[i] = trows[((static_cast<uint64_t>(i) * 0x9E3779B97F4A7C15ull) >> 17) % trows.size()];
  }
  return t;
}

// Protein evidence: confident target precursors per protein from the first
// classification. A decoy carries its target's proteins and gets the same value, so decoys keep
// modelling false targets inside real proteins and the FDR estimate stays valid.
void protein_evidence(const Library& lib, const FdrResult& f, const std::vector<int64_t>& target,
                      const Candidates& c, Scores& s) {
  std::vector<int32_t> cnt(lib.protein_names.size(), 0);
  for (int64_t i = 0; i < lib.size(); ++i)
    if (!lib.decoy[i] && f.qvalue[i] <= 0.01f)
      for (int64_t a = lib.prot_start[i]; a < lib.prot_stop[i]; ++a) ++cnt[lib.prot_ids[a]];
  for (int64_t k = 0; k < s.n; ++k) {
    const int64_t i = c.query[k];
    const int64_t t = target[i];
    const int64_t pr = t >= 0 ? t : i;  // predicted decoys may carry decoy protein names: use the target's
    int32_t m = 0;
    for (int64_t a = lib.prot_start[pr]; a < lib.prot_stop[pr]; ++a) m = std::max(m, cnt[lib.prot_ids[a]]);
    if (t >= 0 && f.qvalue[t] <= 0.01f) m -= 1;  // leave the target itself out (for its decoy too)
    s.features[k * kNumFeatures + kProtEvidence] = std::log1p(static_cast<float>(std::max(0, m)));
  }
}

// Cascade (experiment, FASTDIA_CASCADE=1): after stage 2, the targets at q <= 1%
// are accepted, their paired decoys leave the competition (picked target-decoy: the pair is decided),
// and the decoys that scored above the accepted set's lowest score stay where they are, so they are
// still counted. The trees are then refitted on the remaining stage-2 peaks only, which rank below the
// accepted set; q-values are recomputed over the whole ranking (decoys / targets above each score).
void stage2_cascade(const Library& lib, const std::vector<int64_t>& rows, const std::vector<int64_t>& rcand,
                    const std::vector<float>& X, const std::vector<uint8_t>& y, const std::vector<int>& fold, int D,
                    float hi, FdrResult& f) {
  const float acc_q = 0.01f;
  float cut = std::numeric_limits<float>::infinity();  // lowest score of an accepted target
  std::vector<uint8_t> accepted(lib.size(), 0);
  for (int64_t i = 0; i < lib.size(); ++i)
    if (!lib.decoy[i] && f.best[i] >= 0 && f.qvalue[i] <= acc_q) {
      accepted[i] = 1;
      cut = std::min(cut, f.cand_score[f.best[i]]);
    }
  std::vector<size_t> rest;  // stage-2 rows that are refitted
  for (size_t k = 0; k < rows.size(); ++k) {
    const int64_t i = rows[k];
    if (accepted[i]) continue;
    if (lib.decoy[i] && lib.pair[i] >= 0 && accepted[lib.pair[i]]) {
      f.best[i] = -1;  // decided pair: the target won
      continue;
    }
    if (lib.decoy[i] && f.cand_score[rcand[k]] >= cut) continue;  // counted with the accepted set
    rest.push_back(k);
  }
  const int64_t m = static_cast<int64_t>(rest.size());
  int64_t npos = 0;
  std::vector<float> X2(static_cast<size_t>(m) * D);
  std::vector<uint8_t> y2(m);
  std::vector<int> fold2(m);
  for (int64_t u = 0; u < m; ++u) {
    const size_t k = rest[u];
    std::copy(X.begin() + k * D, X.begin() + (k + 1) * D, X2.begin() + u * D);
    y2[u] = y[k]; fold2[u] = fold[k]; npos += y[k];
  }
  if (npos < 200 || m - npos < 50) { requalify(lib, f); return; }
  const auto pred = gbt_cross_predict(X2, y2, fold2, m, D, 5, GbtParams{});
  // rescored rows go between the stage-1 scores (<= hi) and the accepted set (>= cut)
  double lo = std::numeric_limits<double>::infinity(), top = -lo;
  for (double v : pred) { lo = std::min(lo, v); top = std::max(top, v); }
  const double span = std::max(1e-9, top - lo), room = 0.999 * (static_cast<double>(cut) - hi - 1.0);
  for (int64_t u = 0; u < m; ++u)
    f.cand_score[rcand[rest[u]]] = static_cast<float>(hi + 1.0 + room * (pred[u] - lo) / span);
  int64_t before = 0;
  for (int64_t i = 0; i < lib.size(); ++i) before += accepted[i];
  requalify(lib, f);
  if (std::getenv("FASTDIA_TIMING")) {
    int64_t after = 0;
    for (int64_t i = 0; i < lib.size(); ++i) after += !lib.decoy[i] && f.qvalue[i] <= acc_q;
    std::fprintf(stderr, "  cascade: %lld accepted, %lld rows refitted, %lld targets at 1%% after\n",
                 (long long)before, (long long)m, (long long)after);
  }
}

constexpr double kTreeFeatures = 0.3;  // share of the scores each boosted tree sees (with the borderline model)

// Second model for the borderline peaks. The stage-2 trees learn mostly from clear decoys, not from close calls; this
// small model sees only the peaks that can still pass: every precursor whose stage-2 score is at least that of the
// k-th best decoy (one score threshold for targets and decoys alike), k = 0.3 x the targets at q <= 1 %.
// Same folds as stage 2, with the stage-2 score as an extra input. Peaks below the threshold keep their order.
void stage2_border(const Library& lib, const std::vector<int64_t>& rows, const std::vector<int64_t>& rcand,
                   const std::vector<float>& X, const std::vector<uint8_t>& y, const std::vector<int>& fold,
                   const std::vector<double>& pred, int D, int n_folds, FdrResult& f) {
  const auto t0 = std::chrono::steady_clock::now();
  int64_t n1 = 0;
  std::vector<double> dec;
  for (size_t k = 0; k < rows.size(); ++k)
    if (rcand[k] == f.best[rows[k]]) {
      if (y[k]) n1 += f.qvalue[rows[k]] <= 0.01f;
      else dec.push_back(pred[k]);
    }
  const size_t kth = static_cast<size_t>(0.3 * static_cast<double>(n1));
  if (kth < 200 || kth >= dec.size()) return;
  std::nth_element(dec.begin(), dec.begin() + kth, dec.end(), std::greater<double>());
  const double cut = dec[kth];
  std::vector<size_t> z;
  for (size_t k = 0; k < rows.size(); ++k)
    if (rcand[k] == f.best[rows[k]] && pred[k] >= cut) z.push_back(k);
  std::vector<float> Xz;
  Xz.reserve(z.size() * (D + 1));
  std::vector<uint8_t> yz;
  std::vector<int> fz;
  for (size_t k : z) {
    Xz.insert(Xz.end(), X.begin() + k * D, X.begin() + (k + 1) * D);
    Xz.push_back(static_cast<float>(pred[k]));
    yz.push_back(y[k]);
    fz.push_back(fold[k]);
  }
  GbtParams gp;
  gp.trees = 100;
  gp.max_leaves = 7;
  gp.min_leaf = 100;
  gp.feature_fraction = kTreeFeatures;
  const auto s = gbt_cross_predict(Xz, yz, fz, static_cast<int64_t>(z.size()), D + 1, n_folds, gp);
  float hi = -std::numeric_limits<float>::infinity();
  for (int64_t i = 0; i < lib.size(); ++i) if (f.best[i] >= 0) hi = std::max(hi, f.cand_score[f.best[i]]);
  const double lo = *std::min_element(s.begin(), s.end());
  for (size_t u = 0; u < z.size(); ++u) f.cand_score[rcand[z[u]]] = static_cast<float>(s[u] - lo) + hi + 1.f;
  requalify(lib, f);
  if (std::getenv("FASTDIA_TIMING"))
    std::fprintf(stderr, "  stage 2 borderline model %.1f s (%zu peaks, %zu decoys)\n", seconds_since(t0), z.size(), kth);
}

// Stage 2 (accept low scores first, clean up later): the best peaks of targets and
// decoys down to q = st2_q are rescored by boosted trees trained on just those, 5-fold cross-validated
// by target/decoy pair, with the stage-1 score as one input. They rank above all other peaks; q-values
// are recomputed over everything, so the FDR stays decoys / targets.
void stage2(const Library& lib, const DiaRun& run, const Queries& q, const Candidates& c, const Scores& s,
            const ScoringParams& sc, bool ext, double st2_q, int top_n, bool borderline, FdrResult& f) {
  std::vector<int> fs;
  for (int a = 0; a < kNumFeatures; ++a) if (is_classifier_feature(a)) fs.push_back(a);
  std::vector<int64_t> rows, rcand;  // precursor and candidate of each stage-2 row
  // Experiment FASTDIA_ST2_TOP=N : each kept precursor brings its N best
  // stage-1 candidates, all get the extended scores, the trees train on the stage-1 winners only and
  // then pick each precursor's peak (DIA-NN 1.7.12 scores every peak with its full score set).
  if (const char* e = std::getenv("FASTDIA_ST2_TOP")) top_n = std::atoi(e);  // developer aid
  top_n = std::max(1, top_n);
  if (top_n > 1) {
    std::vector<std::vector<int64_t>> cand_of(lib.size());
    for (int64_t k = 0; k < s.n; ++k) {
      const int64_t i = c.query[k];
      if (f.best[i] >= 0 && f.qvalue[i] <= st2_q) cand_of[i].push_back(k);
    }
    for (int64_t i = 0; i < lib.size(); ++i) {
      auto& v = cand_of[i];
      if (v.empty()) continue;
      std::stable_sort(v.begin(), v.end(), [&](int64_t a, int64_t b) {
        if ((a == f.best[i]) != (b == f.best[i])) return a == f.best[i];
        return f.cand_score[a] > f.cand_score[b];
      });
      for (size_t z = 0; z < v.size() && z < static_cast<size_t>(top_n); ++z) { rows.push_back(i); rcand.push_back(v[z]); }
    }
  } else {
    for (int64_t i = 0; i < lib.size(); ++i)
      if (f.best[i] >= 0 && f.qvalue[i] <= st2_q) { rows.push_back(i); rcand.push_back(f.best[i]); }
  }
  std::vector<uint8_t> train(rows.size());
  for (size_t k = 0; k < rows.size(); ++k) train[k] = rcand[k] == f.best[rows[k]];
  // speed experiments: folds, trees and learning rate of the stage-2 trees
  int n_folds = 5;
  if (const char* e = std::getenv("FASTDIA_ST2_FOLDS")) n_folds = std::max(2, std::atoi(e));
  GbtParams gp;
  if (borderline) gp.feature_fraction = kTreeFeatures;
  if (const char* e = std::getenv("FASTDIA_ST2_TREES")) gp.trees = std::max(1, std::atoi(e));
  if (const char* e = std::getenv("FASTDIA_ST2_LR")) gp.learning_rate = std::atof(e);
  std::vector<float> E;
  std::vector<int> ecols;  // extended features used: the scalar ones (FASTDIA_EXT=1: all)
  if (ext) {
    int mode = 2;
    if (const char* e = std::getenv("FASTDIA_EXT")) mode = std::atoi(e);
    for (int a = 0; a < ext_feature_count(); ++a) {
      const std::string nm = ext_feature_name(a);
      const bool vec = nm.rfind("e_corr", 0) == 0 || nm.rfind("e_sig", 0) == 0 || nm.rfind("e_ref", 0) == 0 ||
                       nm.rfind("e_acc", 0) == 0 || nm.rfind("e_shape", 0) == 0 || nm.rfind("e_aa_", 0) == 0;
      if (mode == 1 || !vec) ecols.push_back(a);
    }
    std::vector<float> all;
    ext_features(run.ms2, run.has_ms1() ? &run.ms1 : nullptr, q, c, sc, lib.sequence, rcand, all);
    const int NA = ext_feature_count();
    E.resize(rcand.size() * ecols.size());
    for (size_t z = 0; z < rcand.size(); ++z)
      for (size_t a = 0; a < ecols.size(); ++a) E[z * ecols.size() + a] = all[z * NA + ecols[a]];
  }
  const int NF = static_cast<int>(fs.size()), NE = static_cast<int>(ecols.size());
  const int D = NF + 1 + NE;
  std::vector<float> X(rows.size() * D);
  std::vector<uint8_t> y(rows.size());
  std::vector<int> fold(rows.size());
  int64_t npos = 0;
  for (size_t k = 0; k < rows.size(); ++k) {
    const int64_t i = rows[k], ck = rcand[k];
    for (int a = 0; a < NF; ++a) X[k * D + a] = s.at(ck, fs[a]);
    X[k * D + NF] = f.cand_score[ck];
    for (int a = 0; a < NE; ++a) X[k * D + NF + 1 + a] = E[k * NE + a];
    y[k] = !lib.decoy[i];
    npos += y[k] && train[k];
    const int64_t key = lib.pair[i] >= 0 ? std::min(i, lib.pair[i]) : i;
    fold[k] = static_cast<int>((static_cast<uint64_t>(key) * 0x9E3779B97F4A7C15ull >> 33) % n_folds);
  }
  if (npos < 200 || static_cast<int64_t>(rows.size()) - npos < 50) return;
  const auto tg = std::chrono::steady_clock::now();
  const auto pred = gbt_cross_predict(X, y, fold, static_cast<int64_t>(rows.size()), D, n_folds, gp,
                                      top_n > 1 ? &train : nullptr);
  if (std::getenv("FASTDIA_TIMING"))
    std::fprintf(stderr, "  stage 2 trees %.1f s (%zu rows x %d)\n", seconds_since(tg), rows.size(), D);
  if (top_n > 1) {  // each precursor's peak = its candidate with the highest stage-2 score
    std::vector<double> bestp(lib.size(), -std::numeric_limits<double>::infinity());
    int64_t moved = 0;
    for (size_t k = 0; k < rows.size(); ++k)
      if (pred[k] > bestp[rows[k]]) { bestp[rows[k]] = pred[k]; f.best[rows[k]] = rcand[k]; }
    for (size_t k = 0; k < rows.size(); ++k) moved += !train[k] && rcand[k] == f.best[rows[k]];
    if (std::getenv("FASTDIA_TIMING")) std::fprintf(stderr, "  stage 2 top-%d: %lld precursors changed peak\n", top_n, (long long)moved);
  }
  float lo = std::numeric_limits<float>::infinity(), hi = -lo;
  for (size_t k = 0; k < rows.size(); ++k) lo = std::min(lo, static_cast<float>(pred[k]));
  for (int64_t i = 0; i < lib.size(); ++i) if (f.best[i] >= 0) hi = std::max(hi, f.cand_score[f.best[i]]);
  for (size_t k = 0; k < rows.size(); ++k)  // shift above every stage-1 score
    if (rcand[k] == f.best[rows[k]]) f.cand_score[rcand[k]] = static_cast<float>(pred[k]) - lo + hi + 1.f;
  requalify(lib, f);
  if (borderline) stage2_border(lib, rows, rcand, X, y, fold, pred, D, n_folds, f);
  if (env_flag("FASTDIA_CASCADE") && top_n == 1) stage2_cascade(lib, rows, rcand, X, y, fold, D, hi, f);
}

}  // namespace

RunResult search(const Library& lib, const DiaRun& run, const Calibration& cal, const SearchParams& p,
                 StepTimes* times) {
  const auto t0 = std::chrono::steady_clock::now();
  const QueryArrays qa = make_queries(lib, run, cal);
  const Queries q = qa.view(lib);

  // FASTDIA_* overrides below are developer aids for experiments (docs/architecture.md)
  bool prot_ev = p.protein_evidence;
  if (const char* e = std::getenv("FASTDIA_PROT_EVIDENCE")) prot_ev = std::atoi(e) != 0;
  FeatureSwitches fsw = p.features;
  auto env_bool = [](const char* name, bool& v) { if (const char* e = std::getenv(name)) v = std::atoi(e) != 0; };
  env_bool("FASTDIA_PROT_EXPECT", fsw.protein_expectation);
  env_bool("FASTDIA_MATCHED", fsw.matched_filter);
  env_bool("FASTDIA_LADDER", fsw.ladder);
  env_bool("FASTDIA_RATIO_DEV", fsw.ratio_dev);
  env_bool("FASTDIA_WIDTH", fsw.width);
  env_bool("FASTDIA_S1_REF", fsw.s1_ref);
  env_bool("FASTDIA_TIGHT", fsw.tight);
  set_feature_switches(fsw);
  SelectionParams sp = p.selection;
  if (const char* e = std::getenv("FASTDIA_N_CAND")) sp.n_candidates = std::atoi(e);
  if (const char* e = std::getenv("FASTDIA_TOPF")) sp.top_f = std::atoi(e);  // library must hold that many
  sp.ppm = cal.ppm_tol;
  sp.ppm_offset = cal.ppm_offset;
  ScoringParams sc = p.scoring;
  sc.ppm = cal.ppm_tol;
  sc.ppm_offset = cal.ppm_offset;
  sc.top_f = sp.top_f;
  sc.ms1_ppm = cal.ms1_ppm_tol;
  sc.ms1_ppm_offset = cal.ms1_ppm_offset;
  if (const char* e = std::getenv("FASTDIA_HALF_WIDTH")) sc.half_width = std::atoi(e);
  if (const char* e = std::getenv("FASTDIA_DECONVOLVE")) sc.deconvolve = std::atoi(e) != 0;

  // ---- steps 7-8: candidates and scores (or the score cache, one file per library size)
  RunResult r;
  auto t = std::chrono::steady_clock::now();
  const char* cache_env = std::getenv("FASTDIA_SCORE_CACHE");
  const std::string cache = cache_env ? std::string(cache_env) + "." + std::to_string(lib.size()) : std::string();
  if (!cache_env || !load_score_cache(cache, lib.size(), sp.top_f, r.candidates, r.scores)) {
    r.candidates = select_candidates(run.ms2, q, sp);
    if (times) times->selection += seconds_since(t);
    t = std::chrono::steady_clock::now();
    r.scores = score_candidates(run.ms2, run.has_ms1() ? &run.ms1 : nullptr, q, r.candidates, sc);
    if (times) times->scoring += seconds_since(t);
    if (cache_env) save_score_cache(cache, lib.size(), sp.top_f, r.candidates, r.scores);
  } else if (times) {
    times->scoring += seconds_since(t);
  }
  if (fsw.ladder) ladder_features(lib, q, r.candidates, sc.top_f, r.scores);
  if (fsw.matched_filter) {
    const auto tm = std::chrono::steady_clock::now();
    matched_filter_features(run.ms2, run.has_ms1() ? &run.ms1 : nullptr, q, r.candidates, sc, r.scores);
    if (std::getenv("FASTDIA_TIMING")) std::fprintf(stderr, "  matched filter %.1f s\n", seconds_since(tm));
  }

  // ---- step 9: classification, competition, protein evidence, stage 2
  t = std::chrono::steady_clock::now();
  FdrParams fp = p.fdr;
  if (const char* e = std::getenv("FASTDIA_NN_SEED")) fp.seed = std::strtoull(e, nullptr, 10);
  if (const char* e = std::getenv("FASTDIA_NN_ROUNDS")) fp.nn_rounds = std::atoi(e);
  if (const char* e = std::getenv("FASTDIA_NN_ENSEMBLE")) fp.nn_ensemble = std::atoi(e);
  if (const char* e = std::getenv("FASTDIA_NN_LR")) fp.nn_lr = std::atof(e);
  if (const char* e = std::getenv("FASTDIA_NN_EPOCHS")) fp.nn_epochs = std::atoi(e);
  if (const char* e = std::getenv("FASTDIA_NN_TRAIN_Q")) fp.nn_train_q = std::atof(e);
  CompetitionParams comp = p.competition;
  if (const char* e = std::getenv("FASTDIA_COMP_APEX")) comp.max_apex_dist = std::atoi(e);
  const char* trace_path = std::getenv("FASTDIA_DUMP_TRACE");
  SearchTrace trace;
  auto classify_and_compete = [&]() {
    FdrResult f = classify(r.scores, r.candidates, lib.size(), lib.decoy.data(), fp, lib.pair.data());
    if (trace_path) { trace.best_pre = f.best; trace.q_pre = f.qvalue; trace.score_pre = f.cand_score; }
    if (comp.enabled) {
      r.n_competed = compete(lib, qa, r.candidates, comp, sc.top_f, f.best, f.cand_score, f.qvalue);
      requalify(lib, f);
    }
    return f;
  };
  const auto tc = std::chrono::steady_clock::now();
  FdrResult f;
  if (p.qc_model) {
    // HeLa QC mode: one frozen network, no per-run training
    for (int ft : p.qc_model->features)
      if (!is_classifier_feature(ft) && ft != kSelectionScore)
        throw std::runtime_error(std::string("QC model needs feature ") + feature_name(ft) +
                                 ", which this search does not compute (switched off)");
    f = qc_classify(*p.qc_model, r.scores, r.candidates, lib.size(), lib.decoy.data());
    if (trace_path) { trace.best_pre = f.best; trace.q_pre = f.qvalue; trace.score_pre = f.cand_score; }
    if (comp.enabled) {
      r.n_competed = compete(lib, qa, r.candidates, comp, sc.top_f, f.best, f.cand_score, f.qvalue);
      requalify(lib, f);
    }
    prot_ev = false;
  } else {
    f = classify_and_compete();
  }
  if (std::getenv("FASTDIA_TIMING"))
    std::fprintf(stderr, "  classification %.1f s (%lld candidates)\n", seconds_since(tc), (long long)r.scores.n);
  if (prot_ev) {
    const std::vector<int64_t> target = protein_targets(lib);
    protein_evidence(lib, f, target, r.candidates, r.scores);
    if (fsw.protein_expectation) expected_protein_features(lib, f, target, r.candidates, r.scores);
    if (fsw.ratio_dev) ratio_dev_features(lib, q, f, r.candidates, r.scores);
    if (fsw.width) width_dev_features(lib, f, r.candidates, r.scores);
    f = classify_and_compete();
  }
  double st2_q = p.qc_model ? 0.0 : p.stage2_q;
  if (const char* e = std::getenv("FASTDIA_STAGE2_Q"); e && !p.qc_model) st2_q = std::atof(e);  // 0 = off
  if (trace_path) {
    trace.best_post = f.best;
    trace.q_post = f.qvalue;
    trace.stage2.assign(lib.size(), 0);
    for (int64_t i = 0; i < lib.size(); ++i) trace.stage2[i] = st2_q > 0 && f.best[i] >= 0 && f.qvalue[i] <= st2_q;
  }
  if (st2_q > 0) {
    bool ext = p.ext_features;
    if (const char* e = std::getenv("FASTDIA_EXT")) ext = std::atoi(e) != 0;  // 1 all, 2 compact (default)
    stage2(lib, run, q, r.candidates, r.scores, sc, ext, st2_q, p.stage2_top, p.borderline, f);
  }
  if (times) times->fdr += seconds_since(t);
  if (trace_path) dump_trace(trace_path, lib, run, r.candidates, r.scores, trace, f);
  if (const char* d = std::getenv("FASTDIA_DUMP_FEATURES")) dump_features(d, lib, run, cal, r.candidates, r.scores, f);
  if (!p.dump_features.empty()) dump_features(p.dump_features, lib, run, cal, r.candidates, r.scores, f);
  if (const char* d = std::getenv("FASTDIA_DUMP_EXT")) dump_ext(d, lib, run, q, r.candidates, r.scores, sc, f);

  // ---- step 10: report values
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
  sp.scoring.detection = false;   // costs time; using it in calibration gave no IDs
  sp.dump_features.clear();
  sp.qc_model = nullptr;          // calibration subsets use the linear discriminant (features differ there)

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
  // main pass (one pass with a tighter window instead of two passes).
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
    fp.qc_model = nullptr;
    fp.dump_features.clear();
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
  progress::stage("calibrating");
  Calibration cal = calibrate(lib, run, p, times);
  progress::stage("searching the whole library");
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

std::string diann_style(const std::string& seq) { return unimod_sequence(seq); }

void write_report(const std::string& path, const Library& lib, const DiaRun& run, const RunResult& r,
                  double fdr) {
  std::ofstream o(path);
  if (!o) throw std::runtime_error("cannot write " + path);
  o.precision(8);
  o << "run\tmodified_sequence\tstripped_sequence\tcharge\tprecursor_id\tmz\tdecoy\tproteins\trt_pred_norm\trt_obs"
       "\tscore\tqvalue\tquantity\tprotein_group\tpg_qvalue\tgenes\tgg_qvalue\n";
  const GroupFdr pg = group_fdr(lib, r.score, false, &r.qvalue), gg = group_fdr(lib, r.score, true, &r.qvalue);
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (r.qvalue[i] > fdr) continue;
    const std::string mod = diann_style(lib.sequence[i]);
    const std::string stripped = unmodified_sequence(lib.sequence[i]);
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
