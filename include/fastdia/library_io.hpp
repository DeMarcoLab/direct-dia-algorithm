// Step 2 (real predictions): import a predicted spectral library made by DIA-NN (or any
// tool writing the same columns), and a fast binary cache of a fastdia Library.
#pragma once
#include <cstdint>
#include <string>

#include "fastdia/library.hpp"

namespace fastdia {

struct ImportParams {
  int min_charge = 1, max_charge = 10;
  double min_mz = 0, max_mz = 1e9;         // precursor m/z
  FragmentParams fragments;                 // fragments outside these limits are dropped
  int max_var_mods = 100;                   // drop precursors with more oxidised Met
};

struct ImportStats {
  int64_t rows = 0, precursors = 0, skipped_mods = 0, skipped_filters = 0, library_decoys = 0;
  std::string columns;  // the columns that were recognised, for the log
};

// Reads a long-format library table (one row per fragment), tab- or comma-separated.
// Recognised column names (first match wins):
//   modified sequence  Modified.Sequence, ModifiedPeptide, FullUniModPeptideName, ModifiedPeptideSequence
//   charge             Precursor.Charge, PrecursorCharge
//   RT                 RT, Tr_recalibrated, iRT, NormalizedRetentionTime, RetentionTime
//   proteins           Protein.Ids, ProteinId, Protein.Group, ProteinGroup, ProteinName, UniprotID
//   fragment m/z       Product.Mz, ProductMz, FragmentMz
//   intensity          Relative.Intensity, LibraryIntensity, RelativeIntensity
//   fragment type      Fragment.Type, FragmentType          (b or y)
//   fragment number    Fragment.Series.Number, FragmentSeriesNumber, FragmentNumber
//   fragment charge    Fragment.Charge, FragmentCharge
//   loss (optional)    Fragment.Loss.Type, FragmentLossType (only "noloss" or empty is kept)
//   decoy (optional)   Decoy, decoy                          (library decoys are dropped)
// Modifications: any in fastdia's UniMod list (mods.hpp), written as (UniMod:N), [+mass], a name or a
// Spectronaut label, after the residue, or before the first residue for N-terminal ones. A C without a
// modification is plain cysteine. Precursors with a modification not in the list are skipped.
// Library RTs are min-max scaled to [0, 1]; precursor m/z is recomputed. The result has
// targets only, in the same state as after steps 1-2: call add_decoys and flatten next.
Library read_library_table(const std::string& path, const ImportParams& p, ImportStats* stats = nullptr);

// Parses one DIA-NN modified sequence into fastdia's one-letter form; false if a
// modification is not supported.
bool parse_modified_sequence(const std::string& in, std::string& out);

// Writes the targets of a library as a DIA-NN-style table (the columns read_library_table
// reads first), e.g. to test the import path or to give the stand-in library to DIA-NN.
void write_library_table(const std::string& path, const Library& lib);

// Writes the target precursors of a digested library (step 1 output, no fragments yet) as a table
// with Modified.Sequence, Stripped.Sequence, Precursor.Charge, Precursor.Mz and Protein.Ids, so an
// external predictor (tools/alphapeptdeep_library.py) predicts exactly fastdia's precursors.
void write_precursor_table(const std::string& path, const Library& lib);

// Binary cache (.fdlib): the whole Library after steps 1-4, loaded in seconds.
void save_library(const std::string& path, const Library& lib);
Library load_library(const std::string& path);

}  // namespace fastdia
