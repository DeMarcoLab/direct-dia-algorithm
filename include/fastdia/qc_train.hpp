// Trains the HeLa QC model (docs/qc-training.md): builds the panel from the search reports of earlier runs, extracts
// labelled candidates from every run, trains the network, tests it on held-out runs and records the normal range of
// the QC metrics. Written fresh for fastdia.
#pragma once
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "fastdia/library.hpp"
#include "fastdia/pipeline.hpp"
#include "fastdia/qc.hpp"
#include "fastdia/qc_model.hpp"

namespace fastdia {

// ---- search reports ----------------------------------------------------------------
// Target precursors at q <= q_max from DIA-NN, Spectronaut or fastdia reports (.tsv, .csv).
struct Labels {
  std::vector<std::string> id;  // DIA-NN Precursor.Id style
  // run name -> one list per report that covers the run: (index into id, observed RT in minutes)
  std::map<std::string, std::vector<std::vector<std::pair<int32_t, float>>>> runs;
};
Labels read_labels(const std::vector<std::string>& reports, double q_max);

// "a/b/HeLa_01.mzML" -> "HeLa_01": the name that links a run to its rows in the reports.
std::string qc_run_name(const std::string& path);

// ---- the network -------------------------------------------------------------------
struct TrainingRows {
  int d = 0;              // features per row
  std::vector<float> x;   // rows x d
  std::vector<uint8_t> y; // 1 = right peak group, 0 = wrong
  int64_t size() const { return static_cast<int64_t>(y.size()); }
};

// d-64-32-1 perceptron (ReLU), logistic loss with both classes weighted equally, Adam. The columns of `train` are the
// features qc_feature_default(); it is standardised in place, and columns that never vary are left out of the model.
// `test` (may be empty) only gives the test loss in the log. The result does not depend on the number of threads.
QcModel train_qc_network(TrainingRows& train, const TrainingRows& test, int epochs, uint64_t seed);

// Median and MAD of every monitored metric over the given runs (at least 3), with a floor on the MAD so that
// near-identical runs do not flag tiny differences.
std::vector<QcReference> qc_reference(const std::vector<std::vector<std::pair<std::string, double>>>& runs);

// ---- everything --------------------------------------------------------------------
struct QcTrainParams {
  std::vector<std::string> runs, reports;
  std::string entrapment_fasta;  // proteins that cannot be in the sample; "" = no check of the real FDR
  std::string out_dir, label, version;
  std::vector<std::string> test_runs, reference_runs;  // names or wildcards; empty = a random test_frac, all training runs
  bool any_report = false;  // positives: reported by any report instead of by all that cover the run
  double label_q = 0.01, min_frac = 0.5, test_frac = 0.1;
  double rt_tol = 0.3;      // minutes between a candidate and the reported RT
  int epochs = 20;
  uint64_t seed = 1;
  int job = 0, jobs = 1;    // with jobs > 1: only extract the runs k with k % jobs == job, then stop
  SearchParams search;
};

struct QcTestRun {
  std::string run;
  int64_t precursors = 0, reported = 0;  // found by the model; labelled precursors that are in the panel
  double entrapment_fdp = 0;             // real share of false precursors, estimated; NaN without entrapment
};

struct QcTrainResult {
  QcModel model;
  std::vector<QcTestRun> test;
  int extracted = 0;  // runs that were searched; the others were reused from an earlier call
};

// Writes panel.fdlib, model.fdqc and test.tsv in out_dir. Extracted runs are kept in out_dir/runs and reused as long as
// the panel, the labels and the settings that they depend on stay the same.
QcTrainResult qc_train(const Library& lib, const QcTrainParams& p);

}  // namespace fastdia
