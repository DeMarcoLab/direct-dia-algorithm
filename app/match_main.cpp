// fastdia-match: the C++ side of the library-to-spectrum matching network (tools/match/, docs/match-network.md).
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>

#include "fastdia/library_io.hpp"
#include "fastdia/match_io.hpp"
#include "fastdia/protein_fdr.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace fastdia;

namespace {

const char* kUsage = R"(fastdia-match - raw signal in, scores back out, for the matching network (tools/match/match.py runs it)

  fastdia-match extract --lib FILE.fdlib --run FILE.mzML --out PREFIX [--labels FILE.tsv]
                        [--entrapment-fasta FILE] [--train 1 --decoys-random N --decoys-hard N --unlabelled N --seed N]
                        [--candidates N] [--min-matched N] [--threads N]
      writes PREFIX.x.bin (raw signal next to the prediction), PREFIX.rows.bin and PREFIX.json
  fastdia-match report  --lib FILE.fdlib --in PREFIX --scores FILE --run-name NAME --out REPORT.tsv [--fdr Q]
      writes a normal fastdia report
  fastdia-match peptides --lib FILE.fdlib --out FILE.bin
      hashes of the library's target peptides
)";

using Args = std::map<std::string, std::string>;

Args parse(int argc, char** argv) {
  static const std::set<std::string> known = {"lib", "run", "out", "labels", "entrapment-fasta", "train", "decoys-random",
                                              "decoys-hard", "unlabelled", "seed", "candidates", "min-matched", "threads", "in",
                                              "scores", "run-name", "fdr"};
  Args a;
  for (int i = 2; i < argc; i += 2) {
    const std::string k = argv[i];
    if (k.rfind("--", 0) != 0 || !known.count(k.substr(2))) throw std::runtime_error("unknown option " + k);
    if (i + 1 >= argc) throw std::runtime_error(k + " needs a value");
    a[k.substr(2)] = argv[i + 1];
  }
  return a;
}

std::string need(const Args& a, const std::string& k) {
  const auto it = a.find(k);
  if (it == a.end()) throw std::runtime_error("--" + k + " is missing");
  return it->second;
}

std::string get(const Args& a, const std::string& k, const std::string& d) {
  const auto it = a.find(k);
  return it == a.end() ? d : it->second;
}

int extract_cmd(const Args& a) {
  const auto t0 = std::chrono::steady_clock::now();
  const Library lib = load_library(need(a, "lib"));
  MatchExtractParams p;
  p.labels = get(a, "labels", "");
  p.train = get(a, "train", "0") != "0";
  p.decoys_random = std::stoll(get(a, "decoys-random", std::to_string(p.decoys_random)));
  p.decoys_hard = std::stoll(get(a, "decoys-hard", std::to_string(p.decoys_hard)));
  p.unlabelled = std::stoll(get(a, "unlabelled", "0"));
  p.seed = std::stoull(get(a, "seed", "1"));
  p.n_candidates = std::stoi(get(a, "candidates", std::to_string(p.n_candidates)));
  p.min_matched = std::stoi(get(a, "min-matched", std::to_string(p.min_matched)));
  if (p.train && p.labels.empty()) throw std::runtime_error("--train needs --labels");
  if (a.count("entrapment-fasta"))
    for (const auto& pr : read_fasta(need(a, "entrapment-fasta"))) p.entrapment_accessions.push_back(uniprot_accession(pr.accession));
  const DiaRun run = index_run(read_run(need(a, "run")), IndexParams{});
  const int64_t n = match_extract(lib, run, SearchParams{}, p, need(a, "out"));
  std::cerr << n << " candidate peaks written to " << need(a, "out") << " ("
            << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s)\n";
  return 0;
}

int report_cmd(const Args& a) {
  const Library lib = load_library(need(a, "lib"));
  const double fdr = std::stod(get(a, "fdr", "0.01"));
  const RunResult r = match_report(lib, need(a, "in"), need(a, "scores"), need(a, "run-name"), need(a, "out"), fdr);
  const GroupFdr pg = group_fdr(lib, r.score, false, &r.qvalue);
  // one line of JSON for tools/match/match.py
  std::cout << "{\"precursors\": " << r.n_ids(fdr, lib) << ", \"protein_groups\": " << n_reported(pg, lib, r.qvalue, fdr)
            << ", \"lost_to_competition\": " << r.n_competed << "}\n";
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  try {
    const std::string cmd = argc > 1 ? argv[1] : "help";
    if (cmd != "extract" && cmd != "report" && cmd != "peptides") {
      std::cout << kUsage;
      return cmd == "help" || cmd == "--help" ? 0 : 2;
    }
    const Args a = parse(argc, argv);
#ifdef _OPENMP
    if (a.count("threads")) omp_set_num_threads(std::stoi(need(a, "threads")));
#endif
    if (cmd == "peptides") {
      std::cerr << match_peptides(load_library(need(a, "lib")), need(a, "out")) << " target peptides\n";
      return 0;
    }
    return cmd == "extract" ? extract_cmd(a) : report_cmd(a);
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }
}
