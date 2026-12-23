// Library-to-spectrum matching network (branch-optim, tools/match/): the C++ side.
//
//   extract   for every candidate peak of a run, the raw signal at the library's predicted fragment m/z, next to
//             what the library predicts (relative intensities, RT, which ion each fragment is). No hand-made score is
//             written, and nothing that names the peptide: no sequence, no m/z, no protein.
//   report    puts the network's scores through fastdia's own competition, target-decoy q-values and report.
//
// Files written by extract, for a prefix P:
//   P.x.bin     one MatchSignal per row (the network's input)
//   P.rows.bin  one MatchRow per row (bookkeeping: never shown to the network, except rt_err and charge)
//   P.json      sizes, calibration and library counts
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "fastdia/pipeline.hpp"

namespace fastdia {

constexpr int kMatchFrag = 12;    // fragment channels
constexpr int kMatchMs1 = 3;      // MS1 isotope channels (M0, M1, M2)
constexpr int kMatchChan = kMatchFrag + kMatchMs1;
constexpr int kMatchHalf = 10;    // cycles each side of the apex
constexpr int kMatchT = 2 * kMatchHalf + 1;
constexpr int kMatchFormat = 2;   // 1 had no ion numbers and no length (they read as 0)

// Channels 0-11: library fragments, most intense first; 12-14: MS1 isotopes.
struct MatchSignal {
  uint16_t intensity[kMatchChan][kMatchT];  // round(1600 * log2(1 + intensity))
  uint16_t predicted[kMatchChan];           // relative predicted intensity x 65535 (isotopes: averagine-like)
  int8_t ppm[kMatchChan][kMatchT];          // mass error / tolerance x 127, after the run's calibration
  uint8_t kind[kMatchChan];                 // low 2 bits: 0 absent, 1 b ion, 2 y ion, 3 MS1 isotope; high 6: ion number
  uint8_t charge[kMatchChan];
  uint8_t length;                           // residues of the peptide; with the ion number it places a fragment
  uint8_t pad[4];
};
static_assert(sizeof(MatchSignal) == 1010, "MatchSignal is read by tools/match/match_data.py");

struct MatchRow {
  int64_t lib_row;
  uint64_t peptide;     // hash of the unmodified sequence (I = L)
  uint32_t fold;        // hash of its last 7 residues: peptides that share their y ions share it
  int32_t apex, window;
  float rt, rt_err;     // minutes; rt_err = observed - predicted
  float label_rt;       // RT another tool reported for this precursor in this run, NaN if none
  float selection, quantity;
  uint8_t decoy, entrapment, rank, charge, n_fragments, n_matched, pad[10];
};
static_assert(sizeof(MatchRow) == 64, "MatchRow is read by tools/match/match_data.py");

struct MatchExtractParams {
  int n_candidates = 3;
  int min_matched = 3;            // fragments with signal at the apex +- 1; the same for targets and decoys
  std::string labels;             // TSV: precursor_id, rt (minutes); "" = none
  std::vector<std::string> entrapment_accessions;
  bool train = false;             // only labelled precursors and a sample of decoys
  int64_t decoys_random = 20000;  // train: decoy precursors drawn at random ...
  int64_t decoys_hard = 20000;    // ... and those with the best candidate-selection scores
  int64_t unlabelled = 0;         // train: targets nobody reported, half at random and half from the best; they carry
                                  // no label and serve only the pretraining without labels
  uint64_t seed = 1;
};

// Calibrates the run (as fastdia search does), finds candidates and writes the three files. Returns rows written.
int64_t match_extract(const Library& lib, const DiaRun& run, const SearchParams& sp, const MatchExtractParams& p,
                      const std::string& prefix);

// scores: one float32 per row of P.rows.bin. Writes a normal fastdia report.
RunResult match_report(const Library& lib, const std::string& prefix, const std::string& scores,
                       const std::string& run_name, const std::string& report, double fdr);

// The library's target peptides as sorted 64-bit MatchRow::peptide hashes, to tell which peptides of one species'
// library also occur in another's. Returns how many.
int64_t match_peptides(const Library& lib, const std::string& path);

uint64_t match_hash(const std::string& s);  // FNV-1a with a final mix

}  // namespace fastdia
