// Modifications: the built-in UniMod list (from AlphaBase), choosing fixed and variable modifications by name,
// and the one-char residue codes that carry them through the library.
//
// fastdia keeps one char per residue everywhere. Plain upper-case letters are unmodified residues, except
// 'C' (carbamidomethylated cysteine) and 'm' (oxidised methionine), kept from fastdia's first library format.
// Every other combination of residue + residue modification + N-terminal modification + C-terminal
// modification gets its own code (bytes 0x80-0xFE, then unused lower-case letters) the first time it is
// seen. Saved libraries store the codes they use (residue-code-XX info lines) and are remapped on load.
#pragma once
#include <string>
#include <vector>

namespace fastdia {

enum class ModPos : unsigned char { Residue, PeptideN, ProteinN, PeptideC, ProteinC };

struct ModDef {
  std::string name;         // UniMod / AlphaBase name, e.g. "Acetyl"
  std::string site;         // AlphaBase site, e.g. "K", "Protein_N-term", "Q^Any_N-term"
  int unimod = -1;          // UniMod accession (-1 if none)
  double mass = 0;          // monoisotopic mass change
  std::string composition;  // elements, e.g. "H(2)C(2)O(1)" (AlphaPeptDeep's input)
  bool common = false;      // listed first in the interface
  ModPos pos = ModPos::Residue;
  char aa = 0;              // residue it sits on (Residue), or the terminal residue it needs (0 = any)
  std::string key() const { return name + "@" + site; }
  std::string label() const;  // Spectronaut-style: "Oxidation (M)", "Acetyl (Protein N-term)"
};

const std::vector<ModDef>& mod_table();
int find_mod(const std::string& key_or_label);  // index into mod_table(), -1 if unknown
// "Carbamidomethyl (C), Phospho (STY)" -> indices. Separators: comma or semicolon. "none" or "" -> {}.
// A label may list several residues, "Phospho (STY)". Also accepts AlphaBase keys "Phospho@S".
// Throws std::runtime_error naming an unknown modification.
std::vector<int> parse_mod_list(const std::string& list);
std::string mod_list_label(const std::vector<int>& mods);  // "Carbamidomethyl (C); Oxidation (M)"

// One residue with its modifications (indices into mod_table(), -1 = none).
struct Residue {
  char aa = 0;
  int rmod = -1, nmod = -1, cmod = -1;
  bool operator<(const Residue& o) const;
};

char residue_code(const Residue& r);  // registers new combinations; throws if the codes run out
Residue residue_of(char code);        // aa == 0 for an unknown code
char base_aa(char code);              // 'm' -> 'M'; 0 for an unknown code
// Modifications on the residue, CAM on 'C' not counted (it is the fixed default): used as a feature and to
// apply --var-mods to imported libraries.
int mod_count(char code);
double code_mass(char code);          // residue + its modifications; < 0 if unknown

std::string unmodified_sequence(const std::string& seq);
// DIA-NN-style: (UniMod:1)AC(UniMod:4)M(UniMod:35)K; a C-terminal modification goes after the last residue.
std::string unimod_sequence(const std::string& seq);

// Pairing key for a target and its shuffled decoy: the residues with their residue modifications (sorted),
// and the terminal modifications, independent of which residue carries them.
std::string composition_key(const std::string& seq);

// Saved libraries: info lines for the non-built-in codes used in seqs, and remapping on load.
std::vector<std::pair<std::string, std::string>> residue_code_info(const std::vector<std::string>& seqs);
void remap_residue_codes(std::vector<std::string>& seqs, const std::vector<std::string>& info);

// Element-count vector of a modification over the given element names (AlphaPeptDeep's mod_elements);
// elements not in the list are added to the last entry ('?').
std::vector<float> mod_element_counts(int mod, const std::vector<std::string>& elements);

}  // namespace fastdia
