// Library-to-spectrum matching network, C++ side: extraction, labels, sampling and the way back to a report.
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "check.hpp"
#include "fastdia/match_io.hpp"
#include "fastdia/mods.hpp"
#include "fastdia/synthetic.hpp"

using namespace fastdia;

namespace {

template <class T>
std::vector<T> read_all(const std::string& path) {
  std::ifstream in(path, std::ios::binary | std::ios::ate);
  std::vector<T> v(static_cast<size_t>(in.tellg()) / sizeof(T));
  in.seekg(0);
  in.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(T)));
  return v;
}

}  // namespace

TEST(match_extract_and_report) {
  DigestParams dp;
  dp.max_length = 30; dp.var_mods = {}; dp.met_excision = false;
  Library lib = digest(random_proteome(150, 350, 11), dp);
  FragmentParams fp;
  HeuristicPredictor().predict(lib, fp);
  SimParams sim;
  std::vector<uint8_t> present;
  const RawRun raw = simulate_run(lib, sim, &present);
  std::unordered_map<std::string, bool> truth;
  for (int64_t i = 0; i < lib.size(); ++i) truth[lib.sequence[i] + std::to_string(lib.charge[i])] = present[i] != 0;
  add_decoys(lib, fp);
  flatten(lib, FlattenParams{});
  const DiaRun run = index_run(raw, IndexParams{});

  // labels: every third present precursor, all "reported" at minute 10
  const std::string prefix = "test_match_tmp";
  int64_t n_lab = 0;
  {
    std::ofstream o(prefix + ".labels.tsv");
    o << "precursor_id\trt\n";
    for (int64_t i = 0; i < lib.size(); i += 3)
      if (!lib.decoy[i] && truth[lib.sequence[i] + std::to_string(lib.charge[i])]) {
        o << diann_style(lib.sequence[i]) << int(lib.charge[i]) << "\t10\n";
        ++n_lab;
      }
  }
  MatchExtractParams p;
  p.labels = prefix + ".labels.tsv";
  const int64_t n = match_extract(lib, run, SearchParams{}, p, prefix);
  const auto rows = read_all<MatchRow>(prefix + ".rows.bin");
  const auto xs = read_all<MatchSignal>(prefix + ".x.bin");
  CHECK(static_cast<int64_t>(rows.size()) == n && xs.size() == rows.size());
  CHECK(n_lab > 50);
  int64_t labelled = 0;
  bool ok = true;
  for (size_t k = 0; k < rows.size(); ++k) {
    const MatchRow& r = rows[k];
    labelled += !std::isnan(r.label_rt) && r.rank == 0;
    ok = ok && r.n_matched >= p.min_matched && lib.decoy[r.lib_row] == r.decoy && xs[k].predicted[0] == 65535 &&
         (std::isnan(r.label_rt) || (r.label_rt == 10.f && !r.decoy));
    for (int j = 0; j < r.n_fragments; ++j) {  // every channel knows which ion it is
      const int64_t f = lib.frag_start[r.lib_row] + j;
      ok = ok && xs[k].kind[j] >> 2 == lib.frag_num[f] && (xs[k].kind[j] & 3) == (lib.frag_type[f] == 'b' ? 1 : 2);
    }
    ok = ok && xs[k].length == unmodified_sequence(lib.sequence[r.lib_row]).size();
  }
  CHECK(ok);
  CHECK(labelled > n_lab / 2);
  {  // the stored signal is the run's own XIC at the apex
    const MatchRow& r = rows[0];
    CHECK_NEAR(r.rt, run.rt_of_cycle(r.apex), 1e-4);
    int64_t with_signal = 0;
    for (int j = 0; j < kMatchFrag; ++j) with_signal += xs[0].intensity[j][kMatchHalf] > 0;
    CHECK(with_signal > 0);
  }
  // report from the selection scores: q-values come out and every reported peak is one of the rows
  {
    std::vector<float> s;
    for (const auto& r : rows) s.push_back(r.selection);
    std::ofstream(prefix + ".s.bin", std::ios::binary).write(reinterpret_cast<const char*>(s.data()), static_cast<std::streamsize>(s.size() * 4));
    const RunResult rr = match_report(lib, prefix, prefix + ".s.bin", "sim", prefix + ".tsv", 0.01);
    int64_t reported = 0, in_rows = 0;
    for (int64_t i = 0; i < lib.size(); ++i) {
      if (lib.decoy[i] || rr.qvalue[i] > 0.01f) continue;
      ++reported;
      const MatchRow& m = rows[rr.best[i]];
      in_rows += m.lib_row == i && std::abs(m.rt - rr.rt_obs[i]) < 1e-4;
    }
    CHECK(reported > 100);
    CHECK(in_rows == reported);
  }
  // training mode: labelled targets and the asked number of decoy precursors only
  p.train = true; p.decoys_random = 50; p.decoys_hard = 40;
  match_extract(lib, run, SearchParams{}, p, prefix);
  std::unordered_map<int64_t, int> dec;
  ok = true;
  const auto labelled_only = read_all<MatchRow>(prefix + ".rows.bin");
  for (const auto& r : labelled_only) {
    if (r.decoy) dec[r.lib_row]++;
    else ok = ok && !std::isnan(r.label_rt);
  }
  {  // unreported targets for the pretraining come on top; the labelled examples and the decoys stay the same
    p.unlabelled = 60;
    match_extract(lib, run, SearchParams{}, p, prefix);
    std::unordered_map<int64_t, int> extra;
    size_t same = 0;
    for (const auto& r : read_all<MatchRow>(prefix + ".rows.bin")) {
      if (!r.decoy && std::isnan(r.label_rt)) { extra[r.lib_row]++; continue; }
      ok = ok && same < labelled_only.size() && labelled_only[same].lib_row == r.lib_row && labelled_only[same].apex == r.apex;
      ++same;
    }
    CHECK(same == labelled_only.size());
    CHECK(!extra.empty() && extra.size() <= 60);
    p.unlabelled = 0;
  }
  CHECK(ok);
  CHECK(!dec.empty() && dec.size() <= 90);
  CHECK(match_peptides(lib, prefix + ".pep.bin") == static_cast<int64_t>(read_all<uint64_t>(prefix + ".pep.bin").size()));
  // peptides with the same last 7 residues share a fold; I and L are the same
  CHECK(match_hash("PEPTIDE") != match_hash("PEPTIDK"));
  for (const char* e : {".labels.tsv", ".rows.bin", ".x.bin", ".json", ".s.bin", ".tsv", ".pep.bin"}) std::remove((prefix + e).c_str());
}
