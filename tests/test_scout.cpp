#include <map>
#include <set>

#include "check.hpp"
#include "fastdia/scout.hpp"
#include "fastdia/synthetic.hpp"

using namespace fastdia;

TEST(detectability_rules) {
  // missed cleavage, Met, N-terminal Q and odd length all lower the score
  CHECK(detectability("LVNELTEFAK") > detectability("LVNEKTEFAK"));
  CHECK(detectability("LVNELTEFAK") > detectability("LVNEMTEFAK"));
  CHECK(detectability("LVNELTEFAK") > detectability("QVNELTEFAK"));
  CHECK(detectability("LVNELTEFAK") > detectability("LVNELTEFAKLVNELTEFAKLVNELTEFAK"));
}

// tools/diann_scout.py ports detectability() and scout_rows() to drive DIA-NN; its self-test
// checks the same FASTA against the same list, so the two cannot drift apart.
TEST(scout_rows_golden_list_shared_with_python) {
  const auto prot = parse_fasta(
      ">sp|A1|A1_HUMAN\nMAGLLEDSTVKVLPEAGSFAEKAQETLNVRSAGDLFTIHERWQLPLDGSSNIAPSK\n"
      ">sp|A2|A2_HUMAN\nTTAVLGNEDKLAPYTESGLVNASRFIVGDHQPSAEKLLSGWTIDNPAAAPEFLK\n"
      ">sp|B1|B1_HUMAN\nQWERTYIPASDFGHKLCVNSTEAPLLDGRVVESIGDPTAAWNNLLYKMMPQSTR\n"
      ">sp|D1|D1_HUMAN\nGGYTPLSDAVIEKNNPLQDTWSAEFRYLLGHVESPTAMDKSPLVTAGHEDILR\n");
  DigestParams dp;  // the digest tools/diann_scout.py's golden list was made with (before the Spectronaut defaults)
  dp.max_length = 30; dp.max_var_mods = 1; dp.var_mods = {"Oxidation (M)"}; dp.met_excision = false;
  Library lib = digest(prot, dp);
  add_decoys(lib, FragmentParams{});
  std::set<std::string> got;
  for (int64_t r : scout_rows(lib, 2))
    if (!lib.decoy[r]) got.insert(unmodified(lib.sequence[r]));
  const std::set<std::string> want{"FIVGDHQPSAEK", "GGYTPLSDAVIEK", "LAPYTESGLVNASR", "LCVNSTEAPLLDGR",
                                   "SAGDLFTIHER",  "SPLVTAGHEDILR", "TYIPASDFGHK",    "VLPEAGSFAEK"};
  CHECK(got == want);
}

TEST(scout_rows_top_n_per_protein) {
  DigestParams dp;
  FragmentParams fp;
  Library lib = digest(random_proteome(50, 300, 3), dp);
  HeuristicPredictor().predict(lib, fp);
  add_decoys(lib, fp);
  flatten(lib, FlattenParams{});
  for (int n : {1, 2, 3, 5}) {
    const Library s = subset(lib, scout_rows(lib, n));
    std::map<uint32_t, std::set<std::string>> per;
    for (int64_t i = 0; i < s.size(); ++i) {
      if (s.decoy[i]) { CHECK(s.pair[i] >= 0); continue; }  // every decoy keeps its target
      CHECK(s.prot_stop[i] - s.prot_start[i] == 1);         // proteotypic only
      per[s.prot_ids[s.prot_start[i]]].insert(unmodified(s.sequence[i]));
    }
    for (const auto& kv : per) CHECK(static_cast<int>(kv.second.size()) <= n);
    CHECK(s.n_targets() * 2 == s.size());
  }
}

TEST(scout_search_end_to_end) {
  DigestParams dp;
  FragmentParams fp;
  const auto proteome = random_proteome(400, 350, 11);
  Library targets = digest(proteome, dp);
  HeuristicPredictor().predict(targets, fp);
  SimParams sim;
  sim.protein_fraction = 0.4;  // 40 % of proteins in the sample,
  sim.present_fraction = 0.5;  // half of their precursors detectable
  const DiaRun run = index_run(simulate_run(targets, sim, nullptr), IndexParams{});
  Library lib = targets;
  add_decoys(lib, fp);
  flatten(lib, FlattenParams{});
  SearchParams sp;
  sp.stage2_q = 0;  // slow, and the same for both searches; end_to_end_synthetic covers it
  const RunResult full = search_run(lib, run, sp);
  ScoutParams sc;
  sc.top_n = 3;
  const ScoutResult r = scout_search(lib, run, sp, sc);
  const int64_t ids_full = full.n_ids(0.01, lib), ids_scout = r.expand.n_ids(0.01, r.expand_lib);
  std::cerr << "  full: " << ids_full << " IDs; scout top-3: " << r.scout_lib.n_targets() << " scout targets, "
            << r.n_seen << "/" << r.n_proteins << " proteins seen, expand " << r.expand_lib.n_targets()
            << " targets, " << ids_scout << " IDs\n";
  CHECK(r.scout_lib.size() < lib.size() / 3);
  CHECK(r.n_seen < r.n_proteins * 0.6);   // mostly the 40 % of proteins in the sample
  CHECK(r.expand_lib.size() < lib.size() * 0.6);
  CHECK(ids_scout > ids_full * 0.9);
}

TEST(scout_gate_is_symmetric) {
  // two proteins; protein 0 passes only through its decoy, protein 1 through its target
  Library l;
  l.protein_names = {"A", "B"};
  for (int i = 0; i < 4; ++i) {
    l.sequence.push_back("PEPTIDEK"); l.charge.push_back(2); l.mz.push_back(500); l.rt.push_back(0.5f);
    l.decoy.push_back(i % 2); l.pair.push_back(i ^ 1);
    l.prot_start.push_back(static_cast<int64_t>(l.prot_ids.size()));
    l.prot_ids.push_back(static_cast<uint32_t>(i / 2));
    l.prot_stop.push_back(static_cast<int64_t>(l.prot_ids.size()));
    l.frag_start.push_back(0); l.frag_stop.push_back(0);
  }
  RunResult r;
  r.qvalue = {0.5f, 0.01f, 0.02f, 0.5f};  // rows: A target, A decoy, B target, B decoy
  std::vector<uint8_t> seen(2, 0);
  const int64_t decoy_only = mark_seen(l, r, 0.05, seen);
  CHECK(seen[0] == 1 && seen[1] == 1);
  CHECK(decoy_only == 1);
  const auto rows = expand_rows(l, seen);
  CHECK(rows.size() == 4);  // both proteins enter with their targets and decoys
}
