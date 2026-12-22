// Step 2 inside fastdia: AlphaPeptDeep's pre-trained MS2 and RT models, run by a C++ forward pass.
//
// AlphaPeptDeep (MannLabs, Apache-2.0; Zeng et al., Nat Commun 13, 7238, 2022) publishes pre-trained
// PyTorch models. tools/apd_weights.py converts the released weights (pretrained_models_v3.zip) into one
// .fdmodel file; this module reimplements the models' inference (no training):
//   MS2 ("ModelMS2Bert"): residue embedding + modification-composition features + sinusoidal positions,
//        charge / NCE / instrument features, a 4-layer BERT encoder (256 wide, 8 heads), a linear
//        decoder to b+, b++, y+, y++ intensities per backbone bond.
//   RT ("ModelRT_LSTM"): residue one-hot + modification features, 1-D convolutions (kernels 3/5/7),
//        a 2-layer bidirectional LSTM, attention-weighted sum, linear decoder -> normalised RT.
// The architecture follows peptdeep 1.5.1 (peptdeep/model/building_block.py, ms2.py, rt.py); see NOTICE.
// Results match peptdeep to float rounding (tools/apd_check.py).
#pragma once
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "fastdia/library.hpp"

namespace fastdia {

struct ApdScratch;  // work buffers of one thread
struct ApdWeights;  // tensors of the .fdmodel file

class ApdModel {
 public:
  explicit ApdModel(const std::string& path);
  ~ApdModel();
  ApdModel(const ApdModel&) = delete;
  ApdModel& operator=(const ApdModel&) = delete;

  // AlphaPeptDeep's instrument groups: QE (also Exploris, Exploris480, QE+, QEHF, QEHFX), Lumos (also
  // Astral, Fusion, Eclipse, unknown names), timsTOF, SciexTOF, ThermoTOF. Returns the model's index
  // and puts the group name in `group` if given.
  static int instrument_index(const std::string& name, std::string* group = nullptr);

  // Normalised RT (AlphaPeptDeep's scale, ~0-1 over a gradient; clipped at 0) for sequences in fastdia
  // notation (upper-case residues, 'm' = oxidised Met, C = carbamidomethyl Cys). Runs on all threads.
  std::vector<float> predict_rt(const std::vector<std::string>& seqs) const;

  // Fragment intensities for one batch of peptides of the SAME length L: out[b] gets (L-1) x 4 values,
  // row j = bond after residue j+1, columns b+ (b_{j+1}), b++ , y+ (y_{L-1-j}), y++. Scaled so the
  // peptide's largest value is 1; values below 1e-4 set to 0 (as peptdeep does). Single-threaded:
  // call it from several threads on different batches.
  void predict_ms2_batch(const std::vector<const std::string*>& seqs, const std::vector<int>& charges,
                         double nce, int instrument, std::vector<std::vector<float>>& out) const;

  // The same with the caller's buffers, reused from batch to batch (one ApdScratch per thread).
  void predict_ms2_batch(const std::vector<const std::string*>& seqs, const std::vector<int>& charges,
                         double nce, int instrument, std::vector<std::vector<float>>& out, ApdScratch& buf) const;

  // The matrix kernel picked for this CPU: "AVX-512", "AVX2" or "portable".
  static const char* kernel();

  // "key=value" lines from the model file (source, sha256, license).
  const std::vector<std::string>& info() const;

 private:
  std::unique_ptr<ApdWeights> w_;
};

// Default model file: $FASTDIA_MODEL_DIR/alphapeptdeep-v3.fdmodel, else ~/.fastdia/models/... (made by
// tools/apd_weights.py) if it exists, else the copy installed with the binary (<prefix>/share/fastdia/models/
// or models/ next to the binary, as in the release packages), else the ~/.fastdia path (for the error message).
std::string default_apd_model_path();

// Fills rt and the fragment table of `lib` with AlphaPeptDeep predictions. Keeps, per precursor, the
// `max_fragments` most intense b/y ions that pass the FragmentParams filters (0 = all); step 4
// (flatten) normalises them. RT is predicted once per sequence and stored on AlphaPeptDeep's
// normalised scale (fastdia calibrates RT per run).
class ApdPredictor : public Predictor {
 public:
  ApdPredictor(const ApdModel& model, double nce, const std::string& instrument, int max_fragments = 12);
  void predict(Library& lib, const FragmentParams& fp) const override;
  // How the next predict() shows up in the progress lines: a name such as "targets", and its share of the whole job.
  void set_step(const std::string& name, double from, double to) { step_ = ", " + name; from_ = from; to_ = to; }
  std::string description() const;  // e.g. "AlphaPeptDeep pretrained v3 in fastdia, nce 28, QE"

 private:
  const ApdModel& m_;
  double nce_;
  std::string group_;  // before instrument_: the constructor fills it while computing instrument_
  int instrument_;
  int max_fragments_;
  std::string step_;
  double from_ = 0, to_ = 1;
};

// Shuffled decoy proteome, identical to tools/diann_library.py decoy_fasta(): residues shuffled inside
// each tryptic segment (K/R kept at its end) with Python's random.Random(seed).shuffle, so the C++ and
// Python routes give the same decoys. A segment that occurs in several proteins gets the same decoy in all. Accessions get a DECOY_ prefix (first token only).
std::vector<Protein> shuffled_decoy_proteins(const std::vector<Protein>& proteins, uint32_t seed = 20261216);

}  // namespace fastdia
