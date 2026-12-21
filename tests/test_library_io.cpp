#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <string>

#include "check.hpp"
#include "fastdia/mods.hpp"
#include "fastdia/library_io.hpp"

using namespace fastdia;

TEST(parse_diann_modified_sequences) {
  std::string s;
  CHECK(parse_modified_sequence("PEPTM(UniMod:35)IDEC(UniMod:4)K", s) && s == "PEPTmIDECK");
  CHECK(parse_modified_sequence("_AAAK_", s) && s == "AAAK");
  CHECK(parse_modified_sequence("AM[Oxidation (M)]K", s) && s == "AmK");
  CHECK(parse_modified_sequence("(UniMod:1)AAAK", s) && unimod_sequence(s) == "(UniMod:1)AAAK");  // N-term acetyl
  CHECK(parse_modified_sequence("_[Acetyl (Protein N-term)]AAS[Phospho (STY)]K_", s) &&
        unimod_sequence(s) == "(UniMod:1)AAS(UniMod:21)K");
  CHECK(parse_modified_sequence("ACK", s) && unimod_sequence(s) == "ACK");  // plain cysteine
  CHECK(!parse_modified_sequence("AAS(UniMod:99999)K", s));  // not in the modification list
  CHECK(!parse_modified_sequence("AABK", s));                 // unknown residue
}

TEST(import_diann_style_table_and_cache) {
  const std::string path = "fastdia_test_lib.tsv", cache = "fastdia_test_lib.fdlib";
  {
    std::ofstream f(path);
    f << "Precursor.Id\tModified.Sequence\tPrecursor.Charge\tPrecursor.Mz\tRT\tProtein.Ids\tProduct.Mz\t"
         "Relative.Intensity\tFragment.Type\tFragment.Series.Number\tFragment.Charge\tFragment.Loss.Type\tDecoy\n";
    // LVNELTEFAK 2+ : three y ions, one with a water loss (dropped), one y2 (below min ion number, dropped)
    f << "LVNELTEFAK2\tLVNELTEFAK\t2\t582.32\t50.0\tP1\t937.4625\t1.0\ty\t8\t1\tnoloss\t0\n";
    f << "LVNELTEFAK2\tLVNELTEFAK\t2\t582.32\t50.0\tP1\t823.4196\t0.6\ty\t7\t1\tnoloss\t0\n";
    f << "LVNELTEFAK2\tLVNELTEFAK\t2\t582.32\t50.0\tP1\t805.409\t0.3\ty\t7\t1\tH2O\t0\n";
    f << "LVNELTEFAK2\tLVNELTEFAK\t2\t582.32\t50.0\tP1\t218.15\t0.9\ty\t2\t1\tnoloss\t0\n";
    f << "M(UniMod:35)C(UniMod:4)AAAK2\tM(UniMod:35)C(UniMod:4)AAAK\t2\t340.0\t10.0\tP1;P2\t500.0\t1.0\tb\t4\t1\tnoloss\t0\n";
    f << "(UniMod:99999)AAAK2\t(UniMod:99999)AAAK\t2\t300.0\t20.0\tP3\t400.0\t1.0\ty\t3\t1\tnoloss\t0\n";
    f << "DDDDK2\tDDDDK\t2\t300.0\t30.0\tP4\t400.0\t1.0\ty\t3\t1\tnoloss\t1\n";
  }
  ImportParams ip;
  ImportStats st;
  Library lib = read_library_table(path, ip, &st);
  CHECK(lib.size() == 2);
  CHECK(st.skipped_mods == 1);
  CHECK(st.library_decoys == 1);
  CHECK(lib.sequence[0] == "LVNELTEFAK");
  CHECK(lib.frag_stop[0] - lib.frag_start[0] == 2);
  CHECK(lib.sequence[1] == "mCAAAK");
  CHECK(lib.prot_stop[1] - lib.prot_start[1] == 2);
  CHECK(lib.protein_names.size() == 2);
  CHECK_NEAR(lib.rt[0], 1.0, 1e-6);
  CHECK_NEAR(lib.rt[1], 0.0, 1e-6);
  CHECK_NEAR(lib.mz[0], precursor_mz("LVNELTEFAK", 2), 1e-9);

  add_decoys(lib, ip.fragments);
  flatten(lib, FlattenParams{});
  lib.set_info("label", "HeLa");
  lib.set_info("min-length", "7");
  lib.set_info("label", "HeLa 2");  // overwrites, does not append
  save_library(cache, lib);
  const Library back = load_library(cache);
  CHECK(back.info.size() == 2);
  CHECK(back.info_value("label") == "HeLa 2");
  CHECK(back.info_value("min-length") == "7");
  CHECK(back.info_value("missing").empty());
  CHECK(back.size() == lib.size());
  CHECK(back.sequence == lib.sequence);
  CHECK(back.frag_mz == lib.frag_mz);
  CHECK(back.pair == lib.pair);
  CHECK(back.protein_names == lib.protein_names);
  std::remove(path.c_str());
  std::remove(cache.c_str());
}

// Files written before provenance was added (FDLIB001) must still load, with empty info.
TEST(fdlib_version1_still_loads) {
  const std::string v2 = "test_v1_tmp.fdlib", v1 = "test_v1_tmp_old.fdlib";
  Library lib;
  lib.sequence = {"PEPTIDEK"}; lib.charge = {2}; lib.mz = {precursor_mz("PEPTIDEK", 2)}; lib.rt = {0.5f};
  lib.decoy = {0}; lib.pair = {-1}; lib.prot_start = {0}; lib.prot_stop = {1}; lib.prot_ids = {0};
  lib.protein_names = {"P1"}; lib.frag_start = {0}; lib.frag_stop = {1}; lib.frag_mz = {500.f};
  lib.frag_int = {1.f}; lib.frag_type = {'y'}; lib.frag_num = {4}; lib.frag_charge = {1};
  lib.set_info("label", "x");
  save_library(v2, lib);
  // Rewrite as version 1: old magic, no info block (one empty-vector count of 8 bytes).
  std::ifstream in(v2, std::ios::binary);
  std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  in.close();
  uint64_t n_info = 0;
  std::memcpy(&n_info, bytes.data() + 8, sizeof n_info);
  CHECK(n_info == 1);
  // skip the info block: count (8 bytes) + one string (4-byte length + "label=x")
  const size_t info_bytes = 8 + 4 + std::string("label=x").size();
  std::string old = std::string("FDLIB001") + bytes.substr(8 + info_bytes);
  std::ofstream(v1, std::ios::binary) << old;
  const Library back = load_library(v1);
  CHECK(back.info.empty());
  CHECK(back.sequence == lib.sequence);
  CHECK(back.frag_mz == lib.frag_mz);
  std::remove(v2.c_str());
  std::remove(v1.c_str());
}

TEST(import_rejects_missing_columns) {
  const std::string path = "fastdia_bad_lib.tsv";
  { std::ofstream f(path); f << "Foo\tBar\n1\t2\n"; }
  bool threw = false;
  try { read_library_table(path, ImportParams{}); } catch (const std::exception& e) {
    threw = std::string(e.what()).find("lacks columns") != std::string::npos;
  }
  CHECK(threw);
  std::remove(path.c_str());
}

// fastdia digest: the step 1 precursor table handed to an external predictor (AlphaPeptDeep).
TEST(write_precursor_table_for_external_predictor) {
  Library lib;
  lib.protein_names = {"P1", "P2"};
  auto add = [&](const std::string& seq, int z, double mz, bool decoy, std::vector<uint32_t> prots) {
    lib.sequence.push_back(seq); lib.charge.push_back(static_cast<int8_t>(z)); lib.mz.push_back(mz);
    lib.rt.push_back(0.f); lib.decoy.push_back(decoy ? 1 : 0); lib.pair.push_back(-1);
    lib.prot_start.push_back(static_cast<int64_t>(lib.prot_ids.size()));
    lib.prot_ids.insert(lib.prot_ids.end(), prots.begin(), prots.end());
    lib.prot_stop.push_back(static_cast<int64_t>(lib.prot_ids.size()));
    lib.frag_start.push_back(0); lib.frag_stop.push_back(0);
  };
  add("mCAAAK", 2, 340.0, false, {0, 1});
  add("DDDDK", 2, 300.0, true, {0});  // decoys are not written
  const std::string path = "fastdia_test_precursors.tsv";
  write_precursor_table(path, lib);
  std::ifstream f(path);
  std::string header, row, extra;
  std::getline(f, header);
  std::getline(f, row);
  CHECK(header == "Modified.Sequence\tStripped.Sequence\tPrecursor.Charge\tPrecursor.Mz\tProtein.Ids");
  CHECK(row.rfind("M(UniMod:35)C(UniMod:4)AAAK\tMCAAAK\t2\t340\tP1;P2", 0) == 0);
  CHECK(!std::getline(f, extra));
  f.close();
  std::remove(path.c_str());
}
