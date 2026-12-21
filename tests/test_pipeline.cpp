#include <chrono>
#include <string>
#include <unordered_map>
#include <iostream>

#include "check.hpp"
#include "fastdia/pipeline.hpp"
#include "fastdia/synthetic.hpp"

using namespace fastdia;

TEST(qvalues_simple) {
  // scores: T T D T D  -> FDR at each cut: 0,0,1/2,1/3,2/3 ; q = running min from the bottom
  const auto q = qvalues({5, 4, 3, 2, 1}, {0, 0, 1, 0, 1});
  CHECK_NEAR(q[0], 0.0, 1e-6);
  CHECK_NEAR(q[1], 0.0, 1e-6);
  CHECK_NEAR(q[3], 1.0 / 3, 1e-6);
}

TEST(rt_model_interpolates_and_extrapolates) {
  RtModel m{{0.0, 0.5, 1.0}, {0.0, 10.0, 30.0}};
  CHECK_NEAR(m.predict(0.25), 5.0, 1e-9);
  CHECK_NEAR(m.predict(0.75), 20.0, 1e-9);
  CHECK_NEAR(m.predict(1.1), 34.0, 1e-9);
}

TEST(end_to_end_synthetic) {
  // fastdia's digest before the Spectronaut defaults (length 7-30, only Met-ox, at most 1): the bounds below
  // were set on it. With up to 5 Met-ox and N-terminal acetyl the synthetic run has more absent near-twins
  // of present peptides that only differ in an unfragmented modification (see the comment at the end).
  DigestParams dp;
  dp.max_length = 30; dp.max_var_mods = 1; dp.var_mods = {"Oxidation (M)"}; dp.met_excision = false;
  auto lib = digest(random_proteome(400, 350, 11), dp);
  FragmentParams fp;
  HeuristicPredictor().predict(lib, fp);
  SimParams sim;
  std::vector<uint8_t> present;
  const RawRun raw = simulate_run(lib, sim, &present);  // simulate on targets, before decoys
  add_decoys(lib, fp);
  present.resize(lib.size(), 0);
  // flatten reorders rows: carry the truth along through the sequence+charge key
  std::vector<std::string> key(lib.size());
  for (int64_t i = 0; i < lib.size(); ++i) key[i] = lib.sequence[i] + "/" + std::to_string(lib.charge[i]) + (lib.decoy[i] ? "D" : "");
  std::unordered_map<std::string, uint8_t> truth;
  for (int64_t i = 0; i < lib.size(); ++i) truth[key[i]] = present[i];
  flatten(lib, FlattenParams{});

  const DiaRun run = index_run(raw, IndexParams{});
  SearchParams sp;
  Calibration cal;
  StepTimes t;
  const RunResult r = search_run(lib, run, sp, &cal, &t);

  int64_t n_present = 0, tp = 0, fp_ = 0, decoys = 0, indist = 0;
  for (int64_t i = 0; i < lib.size(); ++i) {
    const bool is_present = truth[lib.sequence[i] + "/" + std::to_string(lib.charge[i]) + (lib.decoy[i] ? "D" : "")];
    if (is_present && run.window_of(lib.mz[i]) >= 0) ++n_present;
    if (r.qvalue[i] > 0.01) continue;
    if (lib.decoy[i]) ++decoys;
    else if (is_present) ++tp;
    else {
      ++fp_;
      // A false ID is "indistinguishable without MS1" if a present target in the same
      // window has (within 10 ppm) every one of its top fragments, e.g. Met vs Met-ox
      // when the oxidised Met is in no top fragment. Only MS1 features can split these.
      const int w = run.window_of(lib.mz[i]);
      const int64_t nf = std::min<int64_t>(12, lib.frag_stop[i] - lib.frag_start[i]);
      for (int64_t j = 0; j < lib.size(); ++j) {
        if (j == i || lib.decoy[j] || run.window_of(lib.mz[j]) != w) continue;
        if (!truth[lib.sequence[j] + "/" + std::to_string(lib.charge[j])]) continue;
        int shared = 0;
        for (int64_t a = lib.frag_start[i]; a < lib.frag_start[i] + nf; ++a)
          for (int64_t b = lib.frag_start[j]; b < lib.frag_stop[j]; ++b)
            if (std::abs(lib.frag_mz[a] - lib.frag_mz[b]) < lib.frag_mz[a] * 1e-5) { ++shared; break; }
        if (shared == nf) { ++indist; break; }
      }
    }
  }
  const double recall = double(tp) / std::max<int64_t>(1, n_present);
  const double false_frac = double(fp_) / std::max<int64_t>(1, tp + fp_);
  const double false_frac_ms2 = double(fp_ - indist) / std::max<int64_t>(1, tp + fp_);
  std::cerr << "  library " << lib.size() << " precursors, present " << n_present << ", IDs@1% " << tp + fp_
            << " (true " << tp << ", false " << fp_ << " of which " << indist
            << " indistinguishable without MS1, decoys " << decoys << ")\n"
            << "  recall " << recall << ", false-target fraction " << false_frac << " (" << false_frac_ms2
            << " excluding MS2-indistinguishable)\n"
            << "  calibration: rounds " << cal.rounds << ", ids " << cal.n_ids << ", ppm offset " << cal.ppm_offset
            << ", ppm tol " << cal.ppm_tol << ", rt tol " << cal.rt_tol << " min\n"
            << "  time: calibration " << t.calibration << " s, selection " << t.selection << " s, scoring "
            << t.scoring << " s, fdr " << t.fdr << " s\n";
  CHECK_NEAR(cal.ppm_offset, sim.ppm_offset, 1.5);
  CHECK(cal.rt_tol < 3.0);
  CHECK(recall > 0.6);
  // Decoy-estimated FDR is 1 %, but the true false-target rate here is ~2-4 %: absent
  // Met/Met-ox variants of present peptides share most fragments and RT. MS1 features and
  // better shared-signal competition are the planned fix; these bounds are regression guards
  // at today's level and should be tightened as that lands.
  CHECK(false_frac_ms2 < 0.03);
  CHECK(false_frac < 0.05);
}
