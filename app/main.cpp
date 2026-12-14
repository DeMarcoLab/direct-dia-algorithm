// fastdia command line. Run `fastdia help` for the options; docs/usage.md explains them.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>

#include "fastdia/mzml.hpp"
#include "fastdia/pipeline.hpp"
#include "fastdia/scout.hpp"
#include "fastdia/synthetic.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace fastdia;
using Clock = std::chrono::steady_clock;

namespace {

const char* kUsage = R"(fastdia 0.0.1 - library-free (direct-DIA) search

usage:
  fastdia search   --fasta FILE --run FILE.mzML [--run FILE2.mzML ...] [options]
  fastdia bench    [--proteins N] [--protein-fraction F] [--present F] [--scout-top N] [options]
  fastdia simulate --proteins N --out-mzml FILE --out-fasta FILE [--protein-fraction F] [--present F]

simulation: --protein-fraction = share of proteins in the sample (default 1),
            --present = share of their precursors that elute (default 0.3)
  fastdia version | help

search / bench options:
  --out FILE            report (default report.tsv; one file for all runs)
  --threads N           worker threads (default: all cores)
  --fdr Q               precursor q-value cut-off for the report (default 0.01)
  --scout-top N         scout-then-expand: search the top N peptides per protein first,
                        then all peptides of the proteins found (N = 2, 3, 4, 5, ...).
                        0 or absent = normal search of the whole library.
  --missed-cleavages N  (default 1)       --min-length N / --max-length N  (7 / 30)
  --min-charge N        (default 2)       --max-charge N                   (3)
  --min-mz X            (default 400)     --max-mz X                       (1200)
  --var-mods N          max oxidised Met per peptide (default 1)
  --top-fragments N     fragments per precursor (default 12)
)";

double secs(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

using Args = std::multimap<std::string, std::string>;

Args parse_args(int argc, char** argv, int from) {
  Args a;
  for (int i = from; i < argc; ++i) {
    std::string k = argv[i];
    if (k.rfind("--", 0) != 0) throw std::runtime_error("unexpected argument: " + k);
    std::string v = (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0) ? argv[++i] : "1";
    a.emplace(k.substr(2), v);
  }
  static const std::set<std::string> known = {
      "fasta", "run", "out", "threads", "fdr", "scout-top", "missed-cleavages", "min-length", "max-length",
      "min-charge", "max-charge", "min-mz", "max-mz", "var-mods", "top-fragments", "proteins", "present",
      "out-mzml", "out-fasta", "protein-fraction"};
  for (const auto& kv : a)
    if (!known.count(kv.first)) throw std::runtime_error("unknown option --" + kv.first + " (see fastdia help)");
  return a;
}

std::string get(const Args& a, const std::string& k, const std::string& d) {
  const auto it = a.find(k);
  return it == a.end() ? d : it->second;
}

void set_threads(const Args& a) {
#ifdef _OPENMP
  if (a.count("threads")) omp_set_num_threads(std::stoi(get(a, "threads", "1")));
  std::cerr << "threads: " << omp_get_max_threads() << "\n";
#else
  (void)a;
  std::cerr << "threads: 1 (built without OpenMP)\n";
#endif
}

DigestParams digest_params(const Args& a) {
  DigestParams dp;
  dp.missed_cleavages = std::stoi(get(a, "missed-cleavages", std::to_string(dp.missed_cleavages)));
  dp.min_length = std::stoi(get(a, "min-length", std::to_string(dp.min_length)));
  dp.max_length = std::stoi(get(a, "max-length", std::to_string(dp.max_length)));
  dp.min_charge = std::stoi(get(a, "min-charge", std::to_string(dp.min_charge)));
  dp.max_charge = std::stoi(get(a, "max-charge", std::to_string(dp.max_charge)));
  dp.min_mz = std::stod(get(a, "min-mz", std::to_string(dp.min_mz)));
  dp.max_mz = std::stod(get(a, "max-mz", std::to_string(dp.max_mz)));
  dp.max_var_mods = std::stoi(get(a, "var-mods", std::to_string(dp.max_var_mods)));
  return dp;
}

SearchParams search_params(const Args& a) {
  SearchParams sp;
  sp.selection.top_f = std::stoi(get(a, "top-fragments", std::to_string(sp.selection.top_f)));
  sp.report_fdr = std::stod(get(a, "fdr", "0.01"));
  return sp;
}

Library build_library(const std::vector<Protein>& proteins, const Args& a) {
  const auto t0 = Clock::now();
  FragmentParams fp;
  Library lib = digest(proteins, digest_params(a));  // step 1
  HeuristicPredictor().predict(lib, fp);              // step 2 (stand-in, see docs/architecture.md)
  add_decoys(lib, fp);                                // step 3
  FlattenParams flat;
  flat.top_k = std::stoi(get(a, "top-fragments", "12"));
  flatten(lib, flat);                                 // step 4
  std::cerr << "steps 1-4 library: " << lib.n_targets() << " target precursors + decoys (" << secs(t0) << " s)\n";
  return lib;
}

// One run: normal search or scout-then-expand. Returns the library the result refers to.
void run_one(const Library& lib, const DiaRun& run, const SearchParams& sp, int scout_top, Library& lib_out,
             RunResult& res_out) {
  const auto t0 = Clock::now();
  if (scout_top > 0) {
    ScoutParams sc;
    sc.top_n = scout_top;
    ScoutResult r = scout_search(lib, run, sp, sc);
    std::cerr << "  scout (top " << scout_top << "/protein): " << r.scout_lib.n_targets() << " targets, "
              << r.n_seen << " of " << r.n_proteins << " proteins seen (" << r.t_scout << " s)\n"
              << "  expand: " << r.expand_lib.n_targets() << " targets (" << r.t_expand << " s)\n";
    lib_out = std::move(r.expand_lib);
    res_out = std::move(r.expand);
  } else {
    Calibration cal;
    StepTimes t;
    res_out = search_run(lib, run, sp, &cal, &t);
    lib_out = lib;
    std::cerr << "  calibration " << t.calibration << " s (ppm offset " << cal.ppm_offset << ", ppm tol "
              << cal.ppm_tol << ", rt tol " << cal.rt_tol << " min); selection " << t.selection << " s; scoring "
              << t.scoring << " s; fdr " << t.fdr << " s\n";
  }
  std::cerr << "  " << res_out.n_ids(0.01, lib_out) << " precursors at 1% FDR, search " << secs(t0) << " s\n";
}

int search_cmd(const Args& a) {
  set_threads(a);
  if (!a.count("fasta") || !a.count("run")) throw std::runtime_error("search needs --fasta and --run");
  const auto t_all = Clock::now();
  const Library lib = build_library(read_fasta(get(a, "fasta", "")), a);
  const SearchParams sp = search_params(a);
  const int scout_top = std::stoi(get(a, "scout-top", "0"));
  const std::string out = get(a, "out", "report.tsv");
  std::ofstream(out).close();  // truncate; runs are appended below
  bool first = true;
  const auto runs = a.equal_range("run");
  for (auto it = runs.first; it != runs.second; ++it) {
    auto t0 = Clock::now();
    const RawRun raw = read_run(it->second);
    const DiaRun run = index_run(raw, IndexParams{});
    std::cerr << run.name << ": " << raw.n_spectra() << " spectra, " << run.n_windows() << " windows x "
              << run.n_cycles() << " cycles (read + index " << secs(t0) << " s)\n";
    Library used;
    RunResult r;
    run_one(lib, run, sp, scout_top, used, r);
    const std::string tmp = out + ".part";
    write_report(tmp, used, run, r, sp.report_fdr);
    std::ifstream in(tmp);
    std::ofstream o(out, std::ios::app);
    std::string line;
    bool header = true;
    while (std::getline(in, line)) {
      if (header && !first) { header = false; continue; }
      header = false;
      o << line << '\n';
    }
    in.close();
    std::remove(tmp.c_str());
    first = false;
  }
  std::cerr << "report: " << out << " (total " << secs(t_all) << " s)\n";
  return 0;
}

int bench(const Args& a) {
  set_threads(a);
  const int n_prot = std::stoi(get(a, "proteins", "2000"));
  SimParams sim;
  sim.present_fraction = std::stod(get(a, "present", "0.3"));
  sim.protein_fraction = std::stod(get(a, "protein-fraction", "1"));
  auto t0 = Clock::now();
  const auto proteome = random_proteome(n_prot, 350, 11);
  Library targets = digest(proteome, digest_params(a));
  HeuristicPredictor().predict(targets, FragmentParams{});
  const RawRun raw = simulate_run(targets, sim, nullptr);
  std::cerr << "simulated run: " << raw.n_spectra() << " spectra, " << raw.mz.size() << " peaks (" << secs(t0) << " s)\n";
  const Library lib = build_library(proteome, a);
  t0 = Clock::now();
  const DiaRun run = index_run(raw, IndexParams{});
  std::cerr << "step 5 index: " << run.n_windows() << " windows x " << run.n_cycles() << " cycles (" << secs(t0) << " s)\n";
  Library used;
  RunResult r;
  run_one(lib, run, search_params(a), std::stoi(get(a, "scout-top", "0")), used, r);
  return 0;
}

int simulate_cmd(const Args& a) {
  if (!a.count("out-mzml") || !a.count("out-fasta")) throw std::runtime_error("simulate needs --out-mzml and --out-fasta");
  const int n_prot = std::stoi(get(a, "proteins", "500"));
  SimParams sim;
  sim.present_fraction = std::stod(get(a, "present", "0.3"));
  sim.protein_fraction = std::stod(get(a, "protein-fraction", "1"));
  const auto proteome = random_proteome(n_prot, 350, 11);
  Library targets = digest(proteome, digest_params(a));
  HeuristicPredictor().predict(targets, FragmentParams{});
  RawRun raw = simulate_run(targets, sim, nullptr);
  raw.name = "synthetic";
  write_mzml(get(a, "out-mzml", ""), raw, true);
  std::ofstream f(get(a, "out-fasta", ""));
  for (const auto& p : proteome) {
    f << '>' << p.accession << '\n';
    for (size_t i = 0; i < p.sequence.size(); i += 60) f << p.sequence.substr(i, 60) << '\n';
  }
  std::cerr << "wrote " << raw.n_spectra() << " spectra and " << proteome.size() << " proteins\n";
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) { std::cerr << kUsage; return 2; }
  try {
    const std::string cmd = argv[1];
    if (cmd == "help" || cmd == "--help" || cmd == "-h") { std::cout << kUsage; return 0; }
    if (cmd == "version" || cmd == "--version") { std::cout << "fastdia 0.0.1\n"; return 0; }
    const Args a = parse_args(argc, argv, 2);
    if (cmd == "search") return search_cmd(a);
    if (cmd == "bench") return bench(a);
    if (cmd == "simulate") return simulate_cmd(a);
    std::cerr << kUsage;
    return 2;
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }
}
