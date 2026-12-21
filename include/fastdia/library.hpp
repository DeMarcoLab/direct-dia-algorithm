// Steps 1-4: the search space. A Library is a flat, structure-of-arrays table of
// precursors and their fragments; every later step reads it by row index.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace fastdia {

// Residues: one char per residue everywhere. Upper-case letters are unmodified residues, except
//   'C' = carbamidomethylated cysteine (C + 57.0215) and 'm' = oxidised methionine (M + 15.9949);
// any other modified residue (including N- and C-terminal modifications, which ride on the terminal residue)
// has its own code, see mods.hpp.
double residue_mass(char aa);  // returns < 0 for unknown residues

struct Protein {
  std::string accession;
  std::string sequence;
  std::string gene;  // GN= of a UniProt header, "" if none
};

struct Library {
  // --- precursors (one row each) ---
  std::vector<std::string> sequence;  // modified sequence, see residue_mass
  std::vector<int8_t> charge;
  std::vector<double> mz;
  std::vector<float> rt;              // predicted, normalised to [0, 1] of the gradient
  std::vector<uint8_t> decoy;         // 1 = decoy
  std::vector<int64_t> pair;          // row of the target/decoy partner, -1 if none
  std::vector<int64_t> prot_start;    // proteins of row i: prot_ids[prot_start[i] .. prot_stop[i])
  std::vector<int64_t> prot_stop;
  std::vector<uint32_t> prot_ids;     // index into protein_names
  std::vector<std::string> protein_names;
  std::vector<std::string> gene_names;  // parallel to protein_names ("" = unknown), or empty

  // --- fragments of row i: [frag_start[i], frag_stop[i]) ---
  std::vector<int64_t> frag_start;
  std::vector<int64_t> frag_stop;
  std::vector<float> frag_mz;
  std::vector<float> frag_int;        // relative, highest = 1 after step 4
  std::vector<uint8_t> frag_type;     // 'b' or 'y'
  std::vector<uint8_t> frag_num;      // ion number (b3 = 3)
  std::vector<uint8_t> frag_charge;

  // --- provenance (saved in .fdlib): "key=value" lines, e.g. source, digest settings,
  // decoy method, label. Lets a saved library be reused safely (steps 1-4 skipped).
  std::vector<std::string> info;
  std::string info_value(const std::string& key) const;  // "" if absent
  void set_info(const std::string& key, const std::string& value);

  int64_t size() const { return static_cast<int64_t>(mz.size()); }
  int64_t n_targets() const;
  void check() const;  // throws std::logic_error if arrays are inconsistent
};

// ---- Step 1: in-silico digestion -------------------------------------------------
// Defaults follow Spectronaut's (2026-12-21, Alex): length 7-52, Carbamidomethyl (C) fixed, Acetyl (Protein N-term)
// and Oxidation (M) variable, up to 5 variable modifications, N-terminal Met removed or kept.
struct DigestParams {
  int missed_cleavages = 1;
  int min_length = 7;
  int max_length = 52;
  int min_charge = 2;
  int max_charge = 3;
  double min_mz = 400.0;
  double max_mz = 1200.0;
  int max_var_mods = 5;      // variable modifications per peptide
  bool cut_before_p = false; // trypsin rule: no cleavage before P unless true
  bool met_excision = true;  // proteins starting with M also give peptides without it (protein N-terminal)
  // modification names (mods.hpp: labels such as "Oxidation (M)" or keys such as "Oxidation@M")
  std::vector<std::string> fixed_mods = {"Carbamidomethyl@C"};
  std::vector<std::string> var_mods = {"Acetyl@Protein_N-term", "Oxidation@M"};
  int max_variants = 4096;   // per peptide, to bound the combinations of many variable sites
};

std::vector<Protein> read_fasta(const std::string& path);
std::vector<Protein> parse_fasta(const std::string& text);
// UniProt accession of a FASTA token: "sp|P12345|NAME_HUMAN" -> "P12345"; other tokens unchanged.
std::string uniprot_accession(const std::string& token);
// Fills lib.gene_names from the FASTA's GN= fields, matching protein names by full token or
// UniProt accession. Returns how many library proteins got a gene name.
int64_t annotate_genes(Library& lib, const std::vector<Protein>& proteins);

// Produces target precursors only, with empty rt/fragments (filled by step 2).
Library digest(const std::vector<Protein>& proteins, const DigestParams& p);

double precursor_mz(const std::string& seq, int charge);

// ---- Step 2: prediction ------------------------------------------------------------
// A Predictor fills rt and the fragment table. The built-in HeuristicPredictor is a
// stand-in so the pipeline runs end to end; it is meant to be replaced by a real
// deep-learning predictor or by importing a predicted library (see docs/architecture.md).
struct FragmentParams {
  double min_mz = 200.0;
  double max_mz = 1800.0;
  int min_ion_number = 3;    // drop b1/b2/y1/y2, as both DIA-NN and AlphaDIA do
  int max_fragment_charge = 2;
};

class Predictor {
 public:
  virtual ~Predictor() = default;
  virtual void predict(Library& lib, const FragmentParams& fp) const = 0;
};

class HeuristicPredictor : public Predictor {
 public:
  void predict(Library& lib, const FragmentParams& fp) const override;
};

// Theoretical b/y ions for one sequence (no intensities), used by steps 2 and 3.
void fragment_ions(const std::string& seq, int precursor_charge, const FragmentParams& fp,
                   std::vector<float>& mz, std::vector<uint8_t>& type, std::vector<uint8_t>& num,
                   std::vector<uint8_t>& charge);

// ---- Step 3: decoys -------------------------------------------------------------------
// One decoy per target, by the residue-mutation scheme described for DIA-NN
// (Demichev et al., Nat Methods 2020): the 2nd and the 2nd-to-last residues are swapped
// using GAVLIFMPWSCTYHKRQEND -> LLLVVLLLLTSSSSLLNDQE. The decoy keeps the target's RT and
// fragment intensities, and gets recomputed precursor and fragment m/z.
std::string mutate_decoy(const std::string& target);
void add_decoys(Library& lib, const FragmentParams& fp);

// Alternative step 3: decoys predicted by DIA-NN from a shuffled FASTA (tools/diann_library.py
// --decoys predicted). `decoys` holds those predictions as targets; they are appended as decoys. Each is
// paired with a target of the same composition and charge (shuffling inside tryptic segments keeps both)
// and takes that target's proteins, so protein/gene-level picked FDR sees a decoy for every group.
// Decoys without a partner are kept, unpaired and without proteins. Returns the number paired.
// Entrapment on a HeLa run: 1.3 % real precursor FDR at 1 %, against 2.0 % with add_decoys
// (docs/reports/fastdia-id-gap.md).
int64_t add_predicted_decoys(Library& lib, const Library& decoys);

// ---- Step 4: flatten + index ------------------------------------------------------------
struct FlattenParams {
  int top_k = 12;
  float min_rel_intensity = 0.01f;
};
// Sorts fragments of every precursor by intensity (highest first), keeps the top k,
// normalises them to max 1 and sorts precursors by m/z (pairs are re-linked).
void flatten(Library& lib, const FlattenParams& p);

// Keeps only the given rows (in the given order); fixes up pair links (-1 if the
// partner is dropped). Used for calibration subsets and the scout/expand proposal.
Library subset(const Library& lib, const std::vector<int64_t>& rows);

}  // namespace fastdia
