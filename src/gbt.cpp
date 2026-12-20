#include "fastdia/gbt.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#ifdef _OPENMP
#include <omp.h>
#endif


namespace fastdia {

namespace {

// Leaf-wise growth (best gain first) on binned features, second-order (Newton) leaf values.
struct Binned {
  std::vector<uint8_t> code;               // n x d
  std::vector<std::vector<float>> cuts;    // per feature: upper edge of each bin (size nb - 1)
};

Binned bin_features(const std::vector<float>& X, int64_t n, int d, int bins, int nthreads) {
  (void)nthreads;  // used only with OpenMP
  Binned b;
  b.code.resize(static_cast<size_t>(n) * d);
  b.cuts.resize(d);
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1) if (nthreads > 1)
  for (int f = 0; f < d; ++f) {
    std::vector<float> col(n);
    for (int64_t i = 0; i < n; ++i) col[i] = std::isfinite(X[i * d + f]) ? X[i * d + f] : 0.f;
    std::vector<float> s = col;
    std::sort(s.begin(), s.end());
    s.erase(std::unique(s.begin(), s.end()), s.end());
    std::vector<float>& cut = b.cuts[f];
    if (static_cast<int>(s.size()) <= bins) {
      for (size_t k = 0; k + 1 < s.size(); ++k) cut.push_back(0.5f * (s[k] + s[k + 1]));
    } else {
      for (int k = 1; k < bins; ++k) {
        const float v = s[static_cast<size_t>(static_cast<double>(k) * s.size() / bins)];
        if (cut.empty() || v > cut.back()) cut.push_back(v);
      }
    }
    for (int64_t i = 0; i < n; ++i)
      b.code[i * d + f] = static_cast<uint8_t>(std::upper_bound(cut.begin(), cut.end(), col[i]) - cut.begin());
  }
  return b;
}

struct Split { double gain = 0; int feature = -1; int bin = -1; };

constexpr int kBins = 256;
// Below this many row x feature cells a histogram is built on one thread (thread start-up costs more).
constexpr int64_t kParallelCells = 1 << 15;

}  // namespace

// Threads split the features of each histogram; every bin still sums its rows in row order, so the
// trees are the same for any number of threads (and the same as the earlier single-threaded code).
void Gbt::fit(const std::vector<float>& X, const std::vector<uint8_t>& y, int64_t n, int d, const GbtParams& p) {
  d_ = d;
  lr_ = p.learning_rate;
  trees_.clear();
  #ifdef _OPENMP
  const int nthreads = p.threads > 0 ? p.threads : omp_get_max_threads();
#else
  const int nthreads = 1;
#endif
  const Binned B = bin_features(X, n, d, std::min(p.bins, 255), nthreads);
  double npos = 0;
  for (int64_t i = 0; i < n; ++i) npos += y[i];
  const double nneg = n - npos;
  std::vector<double> w(n, 1.0);
  if (p.balanced && npos > 0 && nneg > 0)
    for (int64_t i = 0; i < n; ++i) w[i] = y[i] ? 0.5 * n / npos : 0.5 * n / nneg;
  double sw = 0, swy = 0;
  for (int64_t i = 0; i < n; ++i) { sw += w[i]; swy += w[i] * y[i]; }
  const double pr = std::clamp(swy / std::max(sw, 1e-12), 1e-6, 1 - 1e-6);
  base_ = std::log(pr / (1 - pr));
  std::vector<double> F(n, base_), g(n), h(n);
  // column-major copy of the bin codes: a feature's histogram then reads one contiguous column
  std::vector<uint8_t> col(B.code.size());
#pragma omp parallel for num_threads(nthreads) schedule(static) if (nthreads > 1 && n * d >= kParallelCells)
  for (int f = 0; f < d; ++f)
    for (int64_t i = 0; i < n; ++i) col[static_cast<size_t>(f) * n + i] = B.code[i * d + f];
  std::vector<double> lg, lh;   // g and h of the leaf's rows, in row order
  std::vector<Split> fbest(d);  // best split per feature
  struct Leaf { int node; std::vector<int64_t> rows; double G = 0, H = 0; Split best; };

  auto find_split = [&](Leaf& L) {
    const int64_t m = static_cast<int64_t>(L.rows.size());
    L.G = 0; L.H = 0;
    lg.resize(m); lh.resize(m);
    for (int64_t k = 0; k < m; ++k) { const int64_t i = L.rows[k]; lg[k] = g[i]; lh[k] = h[i]; L.G += lg[k]; L.H += lh[k]; }
    L.best = Split{};
    if (m < 2 * p.min_leaf) return;
    const double parent = L.G * L.G / (L.H + p.l2);
    // locals for the clauses (MSVC's OpenMP cannot read lambda captures there)
    const int nth = nthreads;
    const bool par = nth > 1 && m * d >= kParallelCells;
    (void)par;  // used only with OpenMP
#pragma omp parallel num_threads(nth) if (par)
    {
      double hg[kBins], hh[kBins];
      int hc[kBins];
#pragma omp for schedule(dynamic, 1)
      for (int f = 0; f < d; ++f) {
        fbest[f] = Split{};
        const int nb = static_cast<int>(B.cuts[f].size()) + 1;
        if (nb < 2) continue;
        std::fill(hg, hg + nb, 0.0);
        std::fill(hh, hh + nb, 0.0);
        std::fill(hc, hc + nb, 0);
        const uint8_t* code = &col[static_cast<size_t>(f) * n];
        for (int64_t k = 0; k < m; ++k) { const int c = code[L.rows[k]]; hg[c] += lg[k]; hh[c] += lh[k]; ++hc[c]; }
        double gl = 0, hl = 0;
        int cl = 0;
        for (int c = 0; c + 1 < nb; ++c) {
          gl += hg[c]; hl += hh[c]; cl += hc[c];
          const int cr = static_cast<int>(m) - cl;
          if (cl < p.min_leaf || cr < p.min_leaf) continue;
          const double gr = L.G - gl, hr = L.H - hl;
          const double gain = gl * gl / (hl + p.l2) + gr * gr / (hr + p.l2) - parent;
          if (gain > fbest[f].gain) fbest[f] = Split{gain, f, c};
        }
      }
    }
    for (int f = 0; f < d; ++f)  // same tie-break as one loop over the features: first best wins
      if (fbest[f].gain > L.best.gain) L.best = fbest[f];
  };

  for (int t = 0; t < p.trees; ++t) {
#pragma omp parallel for num_threads(nthreads) schedule(static) if (nthreads > 1 && n >= kParallelCells)
    for (int64_t i = 0; i < n; ++i) {
      const double q = 1.0 / (1.0 + std::exp(-F[i]));
      g[i] = w[i] * (q - y[i]);
      h[i] = w[i] * std::max(q * (1 - q), 1e-12);
    }
    std::vector<Node> nodes(1);
    std::vector<Leaf> leaves(1);
    leaves[0].node = 0;
    leaves[0].rows.resize(n);
    std::iota(leaves[0].rows.begin(), leaves[0].rows.end(), int64_t{0});
    find_split(leaves[0]);
    while (static_cast<int>(leaves.size()) < p.max_leaves) {
      int bi = -1;
      for (size_t k = 0; k < leaves.size(); ++k)
        if (leaves[k].best.feature >= 0 && (bi < 0 || leaves[k].best.gain > leaves[bi].best.gain)) bi = static_cast<int>(k);
      if (bi < 0 || leaves[bi].best.gain <= 1e-9) break;
      Leaf L = std::move(leaves[bi]);
      const int f = L.best.feature, c = L.best.bin;
      Node& nd = nodes[L.node];
      nd.feature = f;
      nd.threshold = B.cuts[f][c];  // go left if x <= threshold (bin <= c)
      nd.left = static_cast<int>(nodes.size());
      nd.right = static_cast<int>(nodes.size() + 1);
      nodes.emplace_back();
      nodes.emplace_back();
      Leaf a, b;
      a.node = nodes[L.node].left;
      b.node = nodes[L.node].right;
      for (int64_t i : L.rows) (B.code[i * d + f] <= c ? a.rows : b.rows).push_back(i);
      find_split(a);
      find_split(b);
      leaves[bi] = std::move(a);
      leaves.push_back(std::move(b));
    }
    for (auto& L : leaves) {
      if (L.rows.empty()) continue;
      double G = 0, H = 0;
      for (int64_t i : L.rows) { G += g[i]; H += h[i]; }
      const double v = -G / (H + p.l2);
      nodes[L.node].value = v;
      for (int64_t i : L.rows) F[i] += p.learning_rate * v;
    }
    trees_.push_back(std::move(nodes));
  }
}

double Gbt::predict(const float* x) const {
  double s = base_;
  for (const auto& t : trees_) {
    int k = 0;
    while (t[k].feature >= 0) {
      const float v = std::isfinite(x[t[k].feature]) ? x[t[k].feature] : 0.f;
      k = v <= t[k].threshold ? t[k].left : t[k].right;
    }
    s += lr_ * t[k].value;
  }
  return s;
}

std::vector<double> gbt_cross_predict(const std::vector<float>& X, const std::vector<uint8_t>& y,
                                      const std::vector<int>& fold, int64_t n, int d, int k, const GbtParams& p,
                                      const std::vector<uint8_t>* train) {
  std::vector<double> out(n, 0.0);
  // The folds are fitted side by side; threads left over (more threads than folds) go to the
  // histograms inside each fit. The result does not depend on the thread count.
#ifdef _OPENMP
  const int T = p.threads > 0 ? p.threads : omp_get_max_threads();
  const int outer = std::max(1, std::min(k, T));
  GbtParams pf = p;
  pf.threads = std::max(1, T / outer);
  const int levels = omp_get_max_active_levels();
  if (pf.threads > 1) omp_set_max_active_levels(std::max(levels, 2));
#else
  const GbtParams& pf = p;
#endif
#pragma omp parallel for num_threads(outer) schedule(dynamic, 1)
  for (int f = 0; f < k; ++f) {
    std::vector<float> Xt;
    std::vector<uint8_t> yt;
    for (int64_t i = 0; i < n; ++i)
      if (fold[i] != f && (!train || (*train)[i])) { Xt.insert(Xt.end(), X.begin() + i * d, X.begin() + (i + 1) * d); yt.push_back(y[i]); }
    Gbt m;
    m.fit(Xt, yt, static_cast<int64_t>(yt.size()), d, pf);
    for (int64_t i = 0; i < n; ++i)
      if (fold[i] == f) out[i] = m.predict(&X[i * d]);
  }
#ifdef _OPENMP
  omp_set_max_active_levels(levels);
#endif
  return out;
}

}  // namespace fastdia
