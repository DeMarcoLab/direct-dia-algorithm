// Protein-group / gene-level FDR (picked target-decoy) and gene names.
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <limits>

#include "check.hpp"
#include "fastdia/library.hpp"
#include "fastdia/library_io.hpp"
#include "fastdia/protein_fdr.hpp"

using namespace fastdia;

namespace {
// Minimal library: rows given as (protein index list, decoy); fragments are not needed here.
Library toy(const std::vector<std::pair<std::vector<uint32_t>, int>>& rows, const std::vector<std::string>& prots) {
  Library lib;
  lib.protein_names = prots;
  for (const auto& r : rows) {
    lib.sequence.push_back("PEPTIDEK"); lib.charge.push_back(2); lib.mz.push_back(500); lib.rt.push_back(0.5f);
    lib.decoy.push_back(static_cast<uint8_t>(r.second)); lib.pair.push_back(-1);
    lib.prot_start.push_back(static_cast<int64_t>(lib.prot_ids.size()));
    for (uint32_t p : r.first) lib.prot_ids.push_back(p);
    lib.prot_stop.push_back(static_cast<int64_t>(lib.prot_ids.size()));
    lib.frag_start.push_back(0); lib.frag_stop.push_back(0);
  }
  return lib;
}
}  // namespace

TEST(fasta_gene_names_and_uniprot_accession) {
  const auto p = parse_fasta(">sp|P12345|GAPDH_HUMAN Glyceraldehyde OS=Homo sapiens GN=GAPDH PE=1\nMK\n>P2 no gene\nAA\n");
  CHECK(p.size() == 2);
  CHECK(p[0].gene == "GAPDH");
  CHECK(p[1].gene.empty());
  CHECK(uniprot_accession("sp|P12345|GAPDH_HUMAN") == "P12345");
  CHECK(uniprot_accession("P2") == "P2");
  Library lib = toy({{{0}, 0}, {{1}, 0}}, {"P12345", "P2"});
  CHECK(annotate_genes(lib, p) == 1);
  CHECK(lib.gene_names[0] == "GAPDH");
  CHECK(lib.gene_names[1].empty());
}

TEST(picked_group_fdr) {
  // 4 groups; per group one target and one decoy precursor (decoys carry the target's proteins).
  // G0: target 10 vs decoy 1  -> target kept
  // G1: target  9 vs decoy 2  -> target kept
  // G2: target  3 vs decoy 8  -> decoy kept (the target is never reported)
  // G3: target  7, no decoy peak group
  // Picked list by score: T10 T9 D8 T7 -> q(T10)=q(T9)=0, q(T7)=1/3.
  Library lib = toy({{{0}, 0}, {{0}, 1}, {{1}, 0}, {{1}, 1}, {{2}, 0}, {{2}, 1}, {{3}, 0}, {{3}, 1}},
                    {"A", "B", "C", "D"});
  const float ninf = -std::numeric_limits<float>::infinity();
  const std::vector<float> score = {10, 1, 9, 2, 3, 8, 7, ninf};
  const GroupFdr g = group_fdr(lib, score, false);
  CHECK(g.name.size() == 4);
  CHECK_NEAR(g.qvalue[g.of_row[0]], 0.0, 1e-6);
  CHECK_NEAR(g.qvalue[g.of_row[2]], 0.0, 1e-6);
  CHECK_NEAR(g.qvalue[g.of_row[4]], 1.0, 1e-6);  // lost to its decoy
  CHECK_NEAR(g.qvalue[g.of_row[6]], 1.0 / 3.0, 1e-6);
  CHECK(g.n_at(0.01) == 2);
  const std::vector<float> prec_q = {0.001f, 1, 0.5f, 1, 0.001f, 1, 0.001f, 1};
  CHECK(n_reported(g, lib, prec_q, 0.01) == 1);  // G1 passes at group level but has no precursor at 1 %
}

TEST(gene_groups_merge_isoforms) {
  // Two isoforms of one gene are one gene group but two protein groups; a shared precursor
  // (both isoforms) forms its own protein group "A;A-2" and the same gene group.
  Library lib = toy({{{0}, 0}, {{1}, 0}, {{0, 1}, 0}, {{2}, 0}}, {"A", "A-2", "B"});
  lib.gene_names = {"GENEA", "GENEA", ""};
  const std::vector<float> score = {5, 4, 3, 2};
  const GroupFdr pg = group_fdr(lib, score, false), gg = group_fdr(lib, score, true);
  CHECK(pg.name.size() == 4);
  CHECK(gg.name.size() == 2);
  CHECK(gg.name[gg.of_row[0]] == "GENEA");
  CHECK(gg.of_row[0] == gg.of_row[2]);
  CHECK(gg.name[gg.of_row[3]] == "B");  // unknown gene -> accession
}

// FDLIB002 files (no gene names) must still load; FDLIB003 round-trips gene names.
TEST(fdlib_gene_names_roundtrip_and_v2) {
  const std::string v3 = "test_genes_v3.fdlib", v2 = "test_genes_v2.fdlib";
  Library lib = toy({{{0}, 0}}, {"P1"});
  lib.frag_stop = {1}; lib.frag_mz = {500.f}; lib.frag_int = {1.f}; lib.frag_type = {'y'}; lib.frag_num = {4};
  lib.frag_charge = {1};
  lib.gene_names = {"GENE1"};
  save_library(v3, lib);
  CHECK(load_library(v3).gene_names == lib.gene_names);
  std::ifstream in(v3, std::ios::binary);
  std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  in.close();
  const size_t genes_bytes = 8 + 4 + std::string("GENE1").size();  // count + one string
  std::string old = std::string("FDLIB002") + bytes.substr(8, bytes.size() - 8 - genes_bytes);
  std::ofstream(v2, std::ios::binary) << old;
  const Library back = load_library(v2);
  CHECK(back.gene_names.empty());
  CHECK(back.protein_names == lib.protein_names);
  std::remove(v3.c_str());
  std::remove(v2.c_str());
}

TEST(predicted_decoys_pair_by_composition) {
  Library lib = toy({{{0}, 0}, {{1}, 0}}, {"A", "B"});
  lib.sequence = {"PEPTIDEK", "AAAGGGK"};
  Library dec = toy({{{0}, 0}, {{0}, 0}}, {"DECOY_X"});
  dec.sequence = {"GAGAGAK", "TPEDIEPK"};  // same compositions as the two targets, other order
  dec.rt = {0.1f, 0.9f};
  CHECK(add_predicted_decoys(lib, dec) == 2);
  CHECK(lib.size() == 4);
  CHECK(lib.decoy[2] == 1 && lib.decoy[3] == 1);
  CHECK(lib.pair[0] == 3 && lib.pair[3] == 0);  // PEPTIDEK <-> TPEDIEPK
  CHECK(lib.pair[1] == 2 && lib.pair[2] == 1);
  CHECK_NEAR(lib.rt[3], 0.9, 1e-6);              // decoys keep their own predicted RT
  CHECK(lib.prot_ids[lib.prot_start[3]] == 0);   // and take their target's proteins
  lib.check();
}
