#include "fastdia/gbt.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace fastdia {

namespace {

// Leaf-wise growth (best gain first) on binned features, second-order (Newton) leaf values.
struct Binned {
  std::vector<uint8_t> code;               // n x d
  std::vector<std::vector<float>> cuts;    // per feature: upper edge of each bin (size nb - 1)
};

Binned bin_features(const std::vector<float>& X, int64_t n, int d, int bins) {
  Binned b;
  b.code.resize(static_cast<size_t>(n) * d);
  b.cuts.resize(d);
  std::vector<float> col(n);
  for (int f = 0; f < d; ++f) {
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

}  // namespace

void Gbt::fit(const std::vector<float>& X, const std::vector<uint8_t>& y, int64_t n, int d, const GbtParams& p) {
  d_ = d;
  lr_ = p.learning_rate;
  trees_.clear();
  const Binned B = bin_features(X, n, d, std::min(p.bins, 255));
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
  std::vector<int> leaf_of(n);
  const int NB = 256;
  for (int t = 0; t < p.trees; ++t) {
    for (int64_t i = 0; i < n; ++i) {
      const double q = 1.0 / (1.0 + std::exp(-F[i]));
      g[i] = w[i] * (q - y[i]);
      h[i] = w[i] * std::max(q * (1 - q), 1e-12);
    }
    std::vector<Node> nodes(1);
    std::fill(leaf_of.begin(), leaf_of.end(), 0);
    struct Leaf { int node; std::vector<int64_t> rows; double G = 0, H = 0; Split best; };
    std::vector<Leaf> leaves(1);
    leaves[0].node = 0;
    leaves[0].rows.resize(n);
    std::iota(leaves[0].rows.begin(), leaves[0].rows.end(), int64_t{0});
    auto find_split = [&](Leaf& L) {
      L.G = 0; L.H = 0;
      for (int64_t i : L.rows) { L.G += g[i]; L.H += h[i]; }
      L.best = Split{};
      if (static_cast<int>(L.rows.size()) < 2 * p.min_leaf) return;
      const double parent = L.G * L.G / (L.H + p.l2);
      std::vector<double> hg(NB), hh(NB);
      std::vector<int> hc(NB);
      for (int f = 0; f < d; ++f) {
        const int nb = static_cast<int>(B.cuts[f].size()) + 1;
        if (nb < 2) continue;
        std::fill(hg.begin(), hg.begin() + nb, 0.0);
        std::fill(hh.begin(), hh.begin() + nb, 0.0);
        std::fill(hc.begin(), hc.begin() + nb, 0);
        for (int64_t i : L.rows) { const int c = B.code[i * d + f]; hg[c] += g[i]; hh[c] += h[i]; ++hc[c]; }
        double gl = 0, hl = 0;
        int cl = 0;
        for (int c = 0; c + 1 < nb; ++c) {
          gl += hg[c]; hl += hh[c]; cl += hc[c];
          const int cr = static_cast<int>(L.rows.size()) - cl;
          if (cl < p.min_leaf || cr < p.min_leaf) continue;
          const double gr = L.G - gl, hr = L.H - hl;
          const double gain = gl * gl / (hl + p.l2) + gr * gr / (hr + p.l2) - parent;
          if (gain > L.best.gain) L.best = Split{gain, f, c};
        }
      }
    };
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
#pragma omp parallel for schedule(dynamic, 1)
  for (int f = 0; f < k; ++f) {
    std::vector<float> Xt;
    std::vector<uint8_t> yt;
    for (int64_t i = 0; i < n; ++i)
      if (fold[i] != f && (!train || (*train)[i])) { Xt.insert(Xt.end(), X.begin() + i * d, X.begin() + (i + 1) * d); yt.push_back(y[i]); }
    Gbt m;
    m.fit(Xt, yt, static_cast<int64_t>(yt.size()), d, p);
    for (int64_t i = 0; i < n; ++i)
      if (fold[i] == f) out[i] = m.predict(&X[i * d]);
  }
  return out;
}

}  // namespace fastdia
