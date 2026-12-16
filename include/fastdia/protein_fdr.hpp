// Protein-group and gene-level FDR (picked target-decoy, Savitski et al. 2015). Written fresh for fastdia.
//
// A precursor's protein group is the set of library proteins it maps to (as in DIA-NN's Protein.Ids, no
// parsimony); its gene group is the set of their gene names (the accession where a gene is unknown).
// Each group is scored by its best precursor. Decoy precursors carry their target's proteins, so every
// group has a target and a decoy score: only the higher of the two is kept ("picked"), and q-values are
// decoys / targets over the picked list. This keeps the decoy count honest at the protein level, where a
// plain union of precursor-level IDs is not controlled (docs/fastdia-id-gap.md).
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "fastdia/library.hpp"

namespace fastdia {

struct GroupFdr {
  std::vector<std::string> name;  // per group, e.g. "P12345;P67890" or "GAPDH"
  std::vector<float> qvalue;      // per group (picked q-value, 1 if the group was never seen)
  std::vector<int32_t> of_row;    // per library row: group index, -1 if the row maps to no protein
  int64_t n_at(double fdr) const;  // target groups with q <= fdr
};

// score: per library row, higher is better (-inf or NaN = no peak group).
// genes = false: protein groups; true: gene groups.
GroupFdr group_fdr(const Library& lib, const std::vector<float>& score, bool genes);

// Target groups with group q <= fdr that also have a target precursor with precursor q <= fdr
// (the same double filter as DIA-NN's PG.Q.Value + Q.Value).
int64_t n_reported(const GroupFdr& g, const Library& lib, const std::vector<float>& precursor_q, double fdr);

}  // namespace fastdia
