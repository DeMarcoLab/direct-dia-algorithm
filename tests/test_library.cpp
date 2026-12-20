#include <algorithm>
#include <set>

#include "check.hpp"
#include "fastdia/library.hpp"

using namespace fastdia;

TEST(precursor_mz_matches_known_values) {
  // PEPTIDE monoisotopic neutral mass 799.35997
  CHECK_NEAR(precursor_mz("PEPTIDE", 1), 800.36724, 2e-4);
  CHECK_NEAR(precursor_mz("PEPTIDE", 2), 400.68726, 2e-4);
  // fixed carbamidomethyl C and oxidised M
  CHECK_NEAR(precursor_mz("C", 1) - precursor_mz("A", 1), 160.03065 - 71.03711, 1e-4);
  CHECK_NEAR(precursor_mz("m", 1) - precursor_mz("M", 1), 15.99491, 1e-4);
}

TEST(fragment_ions_b_and_y) {
  FragmentParams fp;
  fp.min_ion_number = 1;
  fp.min_mz = 0;
  std::vector<float> mz;
  std::vector<uint8_t> type, num, ch;
  fragment_ions("PEPTIDE", 2, fp, mz, type, num, ch);
  bool y1 = false, b2 = false;
  for (size_t k = 0; k < mz.size(); ++k) {
    if (type[k] == 'y' && num[k] == 1 && ch[k] == 1) { CHECK_NEAR(mz[k], 148.06043, 1e-3); y1 = true; }
    if (type[k] == 'b' && num[k] == 2 && ch[k] == 1) { CHECK_NEAR(mz[k], 227.10263, 1e-3); b2 = true; }
  }
  CHECK(y1);
  CHECK(b2);
}

TEST(fasta_parsing) {
  const auto p = parse_fasta(">sp|P1|A desc\nMKAAA\r\nKR\n\n>P2\nGGG\n");
  CHECK(p.size() == 2);
  CHECK(p[0].accession == "sp|P1|A");
  CHECK(p[0].sequence == "MKAAAKR");
  CHECK(p[1].sequence == "GGG");
}

TEST(tryptic_digest_rules) {
  DigestParams dp;
  dp.min_length = 2; dp.max_length = 50; dp.missed_cleavages = 1; dp.max_var_mods = 0;
  dp.min_charge = 1; dp.max_charge = 1; dp.min_mz = 0; dp.max_mz = 1e9;
  const auto lib = digest({{"P1", "AAKPBBGGRCCCKDD", ""}, {"P2", "CCCKEEE", ""}}, dp);
  std::set<std::string> s(lib.sequence.begin(), lib.sequence.end());
  // K before P is not cleaved; B is not an amino acid so AAKPBBGGR is dropped
  CHECK(!s.count("AAK"));
  CHECK(s.count("CCCK"));
  CHECK(s.count("DD"));
  CHECK(s.count("CCCKDD"));   // one missed cleavage
  CHECK(!s.count("AAKPBBGGR"));
  // CCCK is shared by both proteins
  for (int64_t i = 0; i < lib.size(); ++i)
    if (lib.sequence[i] == "CCCK") CHECK(lib.prot_stop[i] - lib.prot_start[i] == 2);
}

TEST(oxidation_variants_and_charges) {
  DigestParams dp;
  dp.min_length = 4; dp.max_var_mods = 1; dp.min_charge = 2; dp.max_charge = 3;
  dp.min_mz = 0; dp.max_mz = 1e9;
  const auto lib = digest({{"P", "MAMAK", ""}}, dp);
  std::set<std::string> s(lib.sequence.begin(), lib.sequence.end());
  CHECK(s.count("MAMAK") && s.count("mAMAK") && s.count("MAmAK") && !s.count("mAmAK"));
  CHECK(lib.size() == 6);
}

TEST(decoy_mutation_scheme) {
  // E -> D at positions 2 and len-1 (GAVLIFMPWSCTYHKRQEND -> LLLVVLLLLTSSSSLLNDQE)
  CHECK(mutate_decoy("PEPTIDEK") == "PDPTIDDK");
  CHECK(mutate_decoy("AGK") == "ALK");
}

TEST(decoys_flatten_and_subset) {
  DigestParams dp;
  const auto prot = std::vector<Protein>{{"P", "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQCPFDEHVKLVNELTEFAK", ""}};
  auto lib = digest(prot, dp);
  const int64_t nt = lib.size();
  CHECK(nt > 0);
  FragmentParams fp;
  HeuristicPredictor().predict(lib, fp);
  add_decoys(lib, fp);
  lib.check();
  CHECK(lib.size() == 2 * nt);
  flatten(lib, FlattenParams{});
  lib.check();
  for (int64_t i = 0; i < lib.size(); ++i) {
    CHECK(lib.pair[i] >= 0 && lib.pair[lib.pair[i]] == i);
    CHECK(lib.decoy[i] != lib.decoy[lib.pair[i]]);
    CHECK(lib.rt[i] == lib.rt[lib.pair[i]]);
    CHECK(lib.frag_stop[i] - lib.frag_start[i] <= 12);
    if (lib.frag_stop[i] > lib.frag_start[i]) CHECK(lib.frag_int[lib.frag_start[i]] == 1.f);
    for (int64_t f = lib.frag_start[i] + 1; f < lib.frag_stop[i]; ++f) CHECK(lib.frag_int[f] <= lib.frag_int[f - 1]);
    if (i) CHECK(lib.mz[i] >= lib.mz[i - 1]);
  }
  const auto sub = subset(lib, {0, 1});
  sub.check();
  CHECK(sub.size() == 2);
}
