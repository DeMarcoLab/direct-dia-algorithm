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
