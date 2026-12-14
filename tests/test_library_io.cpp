#include <cstdio>
#include <fstream>

#include "check.hpp"
#include "fastdia/library_io.hpp"

using namespace fastdia;

TEST(parse_diann_modified_sequences) {
  std::string s;
  CHECK(parse_modified_sequence("PEPTM(UniMod:35)IDEC(UniMod:4)K", s) && s == "PEPTmIDECK");
  CHECK(parse_modified_sequence("_AAAK_", s) && s == "AAAK");
  CHECK(parse_modified_sequence("AM[Oxidation (M)]K", s) && s == "AmK");
  CHECK(!parse_modified_sequence("(UniMod:1)AAAK", s));       // N-term acetyl: not supported
  CHECK(!parse_modified_sequence("AAS(UniMod:21)K", s));      // phospho: not supported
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
    f << "(UniMod:1)AAAK2\t(UniMod:1)AAAK\t2\t300.0\t20.0\tP3\t400.0\t1.0\ty\t3\t1\tnoloss\t0\n";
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
  save_library(cache, lib);
  const Library back = load_library(cache);
  CHECK(back.size() == lib.size());
  CHECK(back.sequence == lib.sequence);
  CHECK(back.frag_mz == lib.frag_mz);
  CHECK(back.pair == lib.pair);
  CHECK(back.protein_names == lib.protein_names);
  std::remove(path.c_str());
  std::remove(cache.c_str());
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
