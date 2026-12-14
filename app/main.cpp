// fastdia command line.
//   fastdia bench  [--proteins N] [--threads T] [--present F]   synthetic end-to-end timing
//   fastdia search --fasta F --run R [--out report.tsv]          real data (raw reader: planned)
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>

#include "fastdia/pipeline.hpp"
#include "fastdia/synthetic.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace fastdia;
using Clock = std::chrono::steady_clock;

namespace {

double secs(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

std::map<std::string, std::string> parse_args(int argc, char** argv, int from) {
  std::map<std::string, std::string> a;
  for (int i = from; i < argc; ++i) {
    std::string k = argv[i];
    if (k.rfind("--", 0) != 0) throw std::runtime_error("unexpected argument: " + k);
    a[k.substr(2)] = (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0) ? argv[++i] : "1";
  }
  return a;
}

std::string get(const std::map<std::string, std::string>& a, const std::string& k, const std::string& d) {
  const auto it = a.find(k);
  return it == a.end() ? d : it->second;
}

void set_threads(const std::map<std::string, std::string>& a) {
#ifdef _OPENMP
  if (a.count("threads")) omp_set_num_threads(std::stoi(a.at("threads")));
  std::cerr << "threads: " << omp_get_max_threads() << "\n";
#else
  (void)a;
  std::cerr << "threads: 1 (built without OpenMP)\n";
#endif
}

Library build_library(const std::vector<Protein>& proteins, bool with_decoys, double* t_out) {
  const auto t0 = Clock::now();
  DigestParams dp;
  FragmentParams fp;
  Library lib = digest(proteins, dp);                 // step 1
  HeuristicPredictor().predict(lib, fp);              // step 2 (stand-in)
  if (with_decoys) add_decoys(lib, fp);               // step 3
  flatten(lib, FlattenParams{});                      // step 4
  if (t_out) *t_out = secs(t0);
  return lib;
}

int bench(const std::map<std::string, std::string>& a) {
  set_threads(a);
  const int n_prot = std::stoi(get(a, "proteins", "2000"));
  SimParams sim;
  sim.present_fraction = std::stod(get(a, "present", "0.3"));
  auto t0 = Clock::now();
  Library targets = digest(random_proteome(n_prot, 350, 11), DigestParams{});
  HeuristicPredictor().predict(targets, FragmentParams{});
  const RawRun raw = simulate_run(targets, sim, nullptr);
  std::cerr << "simulated run: " << raw.n_spectra() << " spectra, " << raw.mz.size() << " peaks ("
            << secs(t0) << " s)\n";
  double t_lib = 0;
  const Library lib = build_library(random_proteome(n_prot, 350, 11), true, &t_lib);
  std::cerr << "steps 1-4 library: " << lib.size() << " precursors incl. decoys (" << t_lib << " s)\n";
  t0 = Clock::now();
  const DiaRun run = index_run(raw, IndexParams{});
  std::cerr << "step 5 index: " << run.n_windows() << " windows x " << run.n_cycles() << " cycles ("
            << secs(t0) << " s)\n";
  SearchParams sp;
  Calibration cal;
  StepTimes t;
  const RunResult r = search_run(lib, run, sp, &cal, &t);
  std::cerr << "step 6 calibration: " << t.calibration << " s (rounds " << cal.rounds << ", ppm offset "
            << cal.ppm_offset << ", ppm tol " << cal.ppm_tol << ", rt tol " << cal.rt_tol << " min)\n"
            << "step 7 selection:   " << t.selection << " s (all calls, incl. calibration)\n"
            << "step 8 scoring:     " << t.scoring << " s\n"
            << "step 9 fdr:         " << t.fdr << " s\n"
            << "precursors at 1% FDR: " << r.n_ids(0.01, lib) << "\n";
  return 0;
}

int search_cmd(const std::map<std::string, std::string>& a) {
  set_threads(a);
  if (!a.count("fasta") || !a.count("run")) throw std::runtime_error("search needs --fasta and --run");
  double t_lib = 0;
  const Library lib = build_library(read_fasta(a.at("fasta")), true, &t_lib);
  std::cerr << "library: " << lib.size() << " precursors (" << t_lib << " s)\n";
  const RawRun raw = read_run(a.at("run"));
  const DiaRun run = index_run(raw, IndexParams{});
  SearchParams sp;
  const RunResult r = search_run(lib, run, sp);
  write_report(get(a, "out", "report.tsv"), lib, run, r, sp.report_fdr);
  return 0;
}

void usage() {
  std::cerr << "usage:\n"
               "  fastdia bench  [--proteins N] [--threads T] [--present F]\n"
               "  fastdia search --fasta F --run R [--out report.tsv] [--threads T]\n";
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) { usage(); return 2; }
  try {
    const std::string cmd = argv[1];
    const auto a = parse_args(argc, argv, 2);
    if (cmd == "bench") return bench(a);
    if (cmd == "search") return search_cmd(a);
    if (cmd == "--version" || cmd == "version") { std::cout << "fastdia 0.0.1\n"; return 0; }
    usage();
    return 2;
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }
}
