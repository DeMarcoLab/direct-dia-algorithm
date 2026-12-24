// Gradient-boosted decision trees for binary classification (logistic loss), histogram based.
// Written fresh for fastdia (no library): used as a final rescoring stage on the borderline
// peaks (docs/how-it-works.md, step 9). Histograms are built on all threads (split
// by feature), with the same result for any thread count.
#pragma once
#include <cstdint>
#include <vector>

namespace fastdia {

struct GbtParams {
  int trees = 300;
  double learning_rate = 0.05;
  int max_leaves = 31;
  int min_leaf = 20;
  double l2 = 1.0;
  int bins = 255;
  bool balanced = true;  // weight classes to equal total weight
  double feature_fraction = 1.0;  // share of the features each tree may use (a fixed draw per tree number)
  int threads = 0;       // threads for one fit (0 = all); does not change the result
};

class Gbt {
 public:
  // X: n x d row-major, y: 0/1.
  void fit(const std::vector<float>& X, const std::vector<uint8_t>& y, int64_t n, int d, const GbtParams& p);
  // Raw score (log-odds) for one row of d features.
  double predict(const float* x) const;

 private:
  struct Node { int feature = -1; float threshold = 0; int left = -1, right = -1; double value = 0; };
  std::vector<std::vector<Node>> trees_;
  double base_ = 0;
  double lr_ = 0.05;
  int d_ = 0;
};

// Cross-validated scores: each row is predicted by a model trained without its fold.
// fold: per row, 0..k-1.
std::vector<double> gbt_cross_predict(const std::vector<float>& X, const std::vector<uint8_t>& y,
                                      const std::vector<int>& fold, int64_t n, int d, int k, const GbtParams& p,
                                      const std::vector<uint8_t>* train = nullptr);  // train: rows used for fitting (null = all)

}  // namespace fastdia
