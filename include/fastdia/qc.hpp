// HeLa QC mode: the panel library and the run's QC metrics. Written fresh for fastdia.
#pragma once
#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "fastdia/library.hpp"
#include "fastdia/pipeline.hpp"
#include "fastdia/qc_model.hpp"
#include "fastdia/run.hpp"

namespace fastdia {

// One row of a TSV/CSV; fields may be quoted.
std::vector<std::string> split_row(const std::string& line, char sep);

// ---- panel library -----------------------------------------------------------------
// The precursors to keep (DIA-NN Precursor.Id, e.g. "PEPTM(UniMod:35)IDEK2") and, optionally, an empirical
// retention time for each (any scale that is monotonic in elution order, e.g. the median DIA-NN iRT over
// the training runs; NaN = keep the predicted RT).
struct PanelSpec {
  std::vector<std::string> precursor_id;
  std::vector<double> rt;  // empty, or parallel to precursor_id
};

// Reads a TSV/CSV with a Precursor.Id column and an optional iRT (or RT) column.
PanelSpec read_panel(const std::string& path);

struct PanelStats {
  int64_t asked = 0, found = 0, decoys = 0, unpaired_decoys_dropped = 0, rt_replaced = 0;
  double rt_slope = 0, rt_intercept = 0;  // library RT = intercept + slope * panel RT
};

// Keeps the panel's targets and their decoy partners. With panel RTs, a robust linear map from panel RT to
// library RT is fitted on the kept targets and replaces their predicted RT; each decoy takes its target's
// new RT, so targets and decoys keep the same RT information. Fragment intensities stay predicted
// for both. Decoys without a partner are dropped (they would keep a predicted RT the targets no longer have).
Library panel_library(const Library& lib, const PanelSpec& panel, PanelStats* stats = nullptr);

// ---- QC metrics --------------------------------------------------------------------
struct RawStats {
  int64_t n_ms1 = 0, n_ms2 = 0;
  double tic_ms1 = 0, tic_ms2 = 0;  // summed intensity
  double rt_first = 0, rt_last = 0; // minutes
};
RawStats raw_stats(const RawRun& raw);

// Named values, in report order (precursors, peptides, protein_groups, genes, mass errors, RT, peak width,
// signal, ...); see docs/usage.md for the list.
std::vector<std::pair<std::string, double>> qc_metrics(const Library& lib, const DiaRun& run, const Calibration& cal,
                                                       const RunResult& r, const RawStats& raw, double fdr);

// JSON report: metrics, timings, the model's reference (median, MAD) and z-scores, and flags for
// |z| > z_flag. Returns the number of flags.
int write_qc_json(const std::string& path, const std::string& run_name, const std::string& file,
                  const std::string& model_path, const QcModel* model,
                  const std::vector<std::pair<std::string, double>>& metrics,
                  const std::vector<std::pair<std::string, double>>& timing_s, double z_flag = 3.0);

}  // namespace fastdia
