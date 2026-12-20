// HeLa QC mode (docs/goals.md R7a, docs/reports/proposal-pretrained-hela-model.md): a frozen scoring network,
// trained offline by tools/qc/train_qc_model.py on DIA-NN/Spectronaut results of earlier QC runs, scores the
// candidates of a fixed panel library instead of the per-run classifiers. Written fresh for fastdia.
//
// The .fdqc file is plain text, so it is portable and can be read and diffed:
//   fastdia-qc-model 1
//   info <key>=<value>                    (any number: label, training runs, labels, entrapment result, ...)
//   features <n>
//   <feature name> <mean> <sd>            (n lines; names as in feature_name(), standardised as (x - mean) / sd)
//   layers <L>
//   layer <in> <out> <relu|linear>        (then out x in weights, row-major, then out biases)
//   ...
//   reference <n>
//   <metric> <median> <mad>               (QC metrics of the training runs, for z-scores in the QC report)
//   end
// The last layer has one output: the log-odds that the candidate is a true peak group.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "fastdia/fdr.hpp"
#include "fastdia/scoring.hpp"
#include "fastdia/selection.hpp"

namespace fastdia {

struct QcLayer {
  int in = 0, out = 0;
  bool relu = true;
  std::vector<float> w;  // out x in, row-major
  std::vector<float> b;  // out
};

struct QcReference {
  std::string metric;
  double median = 0, mad = 0;  // of the training runs; z = (x - median) / (1.4826 mad)
};

struct QcModel {
  std::vector<int> features;    // Feature ids, in input order
  std::vector<float> mean, sd;  // per input
  std::vector<QcLayer> layers;
  std::vector<std::string> info;  // "key=value"
  std::vector<QcReference> reference;

  std::string info_value(const std::string& key) const;  // "" if absent
  // Log-odds for one candidate; row = kNumFeatures values (one row of Scores::features).
  double logit(const float* row) const;
  // Throws std::runtime_error if the layer shapes or feature list are inconsistent.
  void check() const;
};

// Feature id for a name from feature_name(), -1 if unknown.
int feature_by_name(const std::string& name);

// Features a QC model may use: those computed before any q-value exists. Excluded are the signed mass
// errors (calibration only) and the scores search() derives from a first classification (protein evidence,
// expected protein intensity, MS2/MS1 ratio and width deviations), because the QC mode classifies once.
bool qc_feature_allowed(int f);
std::vector<int> qc_feature_default();  // all allowed features that are classifier inputs by default

QcModel load_qc_model(const std::string& path);
void save_qc_model(const std::string& path, const QcModel& m);

// Scores every candidate with the frozen model, keeps each precursor's best candidate and computes
// target-decoy q-values over those (decoys go through the same model: docs/goals.md G2, R10).
FdrResult qc_classify(const QcModel& m, const Scores& s, const Candidates& c, int64_t n_queries,
                      const uint8_t* query_is_decoy);

}  // namespace fastdia
