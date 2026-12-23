// fastdia command line. Run `fastdia help` for the options; docs/usage.md explains them.
#include <cctype>
#include <chrono>
#include <ctime>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>

#include "fastdia/apd.hpp"
#include "fastdia/convert.hpp"
#include "fastdia/library_io.hpp"
#include "fastdia/mods.hpp"
#include "fastdia/mzml.hpp"
#include "fastdia/thermo_raw.hpp"
#include "fastdia/pipeline.hpp"
#include "fastdia/platform.hpp"
#include "fastdia/progress.hpp"
#include "fastdia/protein_fdr.hpp"
#include "fastdia/qc.hpp"
#include "fastdia/qc_model.hpp"
#include "fastdia/qc_train.hpp"
#include "fastdia/scout.hpp"
#include "fastdia/synthetic.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace fastdia;
using Clock = std::chrono::steady_clock;

namespace {

#ifndef FASTDIA_VERSION
#define FASTDIA_VERSION "0.0.0-dev"  // set by CMake from project(VERSION)
#endif

const char* kUsage = "fastdia " FASTDIA_VERSION R"( - library-free (direct-DIA) search

usage:
  fastdia search     (--lib LIBRARY | --fasta FILE) --run FILE [--run FILE2 ...] [options]
  fastdia import-lib --lib LIBRARY.tsv --out-lib FILE.fdlib [--label NAME] [--predictor TEXT] [filters]
  fastdia predict-lib --fasta FILE --out-lib FILE.fdlib [--model FILE] [--instrument NAME] [--nce X]
                     [--decoys predicted|mutated] [--label NAME] [--threads N] [digest options]
                     steps 1-4 in fastdia, spectra and RT from AlphaPeptDeep's pre-trained models
  fastdia digest     --fasta FILE --out PRECURSORS.tsv [digest options]   (step 1 only, for an external predictor)
  fastdia lib-info   FILE.fdlib
  fastdia convert    --raw FILE|FOLDER [--raw ...] [--out-dir DIR] [--overwrite] [--threads N]
                     Thermo .raw to indexed mzML, for other programs (search reads .raw files directly)
  fastdia mods       [--all]   the modifications fastdia knows (common ones, or all of UniMod), as a table
  fastdia qc         --lib PANEL.fdlib --model MODEL.fdqc --run FILE.mzML [--run ...] [--qc-json FILE] [options]
  fastdia qc-train   --lib FULL.fdlib --run FILE|FOLDER [--run ...] --labels REPORT.tsv [--labels ...] --out-dir DIR
                     [--entrapment FILE.fasta] [options]
  fastdia subset-lib --lib FILE.fdlib --keep PANEL.tsv --out-lib PANEL.fdlib [--label NAME]
  fastdia bench    [--proteins N] [--protein-fraction F] [--present F] [--scout-top N] [options]
  fastdia simulate --proteins N --out-mzml FILE --out-fasta FILE [--out-lib FILE.tsv] [--protein-fraction F] [--present F]

simulation: --protein-fraction = share of proteins in the sample (default 1),
            --present = share of their precursors that elute (default 0.3),
            --seed N = noise and presence draw (default 7; another N = another run of the same proteome)
  fastdia version | help

progress: search, qc and predict-lib report what they are doing, how far they are and the time left in lines
          starting with "progress:"; every step also gets a line with the time since the start, such as
          "[0:38] 4,536,924 target precursors generated". FASTDIA_PROGRESS=N (environment) sets the seconds between two updates
          (default 30; 0 = none).

library:
  --lib FILE            predicted spectral library: a DIA-NN-style table (.tsv/.csv, e.g. a DIA-NN
                        library converted to TSV, see docs/usage.md) or a fastdia .fdlib made by
                        import-lib. Without --lib, the FASTA is digested and the built-in stand-in
                        predictor is used (for testing only).
  --decoy-lib FILE      with a --lib table (search, import-lib): decoys predicted by DIA-NN from a shuffled
                        FASTA (tools/diann_library.py --decoys predicted) instead of mutated targets
  --fasta FILE          with --lib (search, import-lib): gene names from the FASTA's GN= fields, for the
                        gene-level FDR (a DIA-NN table's Genes column is used too, when it pairs up)
  --out-lib FILE        import-lib: where to write the .fdlib (fast to load, decoys included)
  --save-lib FILE       search: also save the library built in steps 1-4 as an .fdlib, so the next
                        search with the same FASTA/library and settings starts from it (--lib FILE)
  --label NAME          a name stored in the .fdlib (e.g. "HeLa"); shown by lib-info
  --predictor TEXT      import-lib: which predictor made the table (stored in the .fdlib, e.g.
                        "AlphaPeptDeep 1.5.1 pretrained, nce 28, QE"); default "imported table"
  --out FILE            digest: the precursor table to write
  --model FILE          predict-lib: AlphaPeptDeep weights converted by tools/apd_weights.py (default
                        $FASTDIA_MODEL_DIR or ~/.fastdia/models/alphapeptdeep-v3.fdmodel, else the copy
                        that the release packages install with fastdia, docs/install.md)
  --instrument NAME     predict-lib: instrument for the MS2 model, as AlphaPeptDeep groups them (default
                        Lumos; Exploris/Exploris480/QEHF -> QE, Astral/Eclipse/Fusion -> Lumos, timsTOF,
                        SciexTOF, ThermoTOF; other names -> Lumos)
  --nce X               predict-lib: normalised collision energy (default 30, as AlphaPeptDeep)
  --decoys MODE         predict-lib: predicted (default: a shuffled copy of the FASTA, predicted by the
                        same model) or mutated (DIA-NN-style residue mutation)

  An .fdlib holds steps 1-4 done (digest, prediction, decoys, flattened fragments) plus how it was
  made. It does not depend on the gradient: retention times are relative and are calibrated per
  run, so one .fdlib serves every gradient length and every run of that FASTA.

HeLa QC mode (docs/qc-mode.md):
  qc                    searches a fixed panel library with a frozen network trained on earlier runs
                        (qc-train), instead of training classifiers on each run, and writes a QC report.
  --model FILE          the frozen network (.fdqc). Without it, qc uses the normal per-run classifiers
  --qc-json FILE        QC report (default: <run name>.qc.json next to --out); metrics, timings, z-scores
                        against the training runs and flags
  --set-reference       store the metrics of these runs in the model as the normal range (at least 3 good runs)
  qc-train              makes the panel and the network from earlier runs and their search results
                        (docs/qc-training.md). Run it again to continue; finished runs are reused.
  --labels FILE         DIA-NN, Spectronaut or fastdia report (.tsv, .csv) of the runs; repeat for more.
                        A precursor counts when every report that covers the run has it
  --any-label           ... when any report has it
  --entrapment FILE     FASTA of proteins in the library that cannot be in the sample (e.g. Arabidopsis), to
                        measure the real error rate on the test runs
  --test-runs NAME      runs kept out of the training (wildcards allowed; default: a random 10%)
  --reference-runs NAME runs that define the normal range (wildcards allowed; default: all training runs)
  --min-frac F          a precursor joins the panel when it is in this share of the training runs (0.5)
  --epochs N            passes over the training data (20)
  --job K/N             prepare only every Nth run, starting at run K (0 to N-1): N computers or cluster jobs share
                        the work. Then run once without --job
  subset-lib            keeps the precursors listed in --keep (Precursor.Id, optional iRT column with
                        empirical RTs) and their decoys; the panel RTs replace the predicted ones

search / bench options:
  --run FILE            a run: .mzML, or Thermo .raw read directly (needs the fastdia-raw helper that the
                        release packages include; docs/usage.md section 3). Repeat for several runs
  --out FILE            report (default report.tsv; one file for all runs)
  --threads N           worker threads (default: all cores)
  --fdr Q               precursor q-value cut-off for the report (default 0.01)
  --scout-top N         scout-then-expand: search the top N peptides per protein first,
                        then all peptides of the proteins found (N = 2, 3, 4, 5, ...).
                        0 or absent = normal search of the whole library.
  --scout-q Q           scout gate: precursor q-value that marks a protein as seen (default 0.05).
                        Targets and decoys pass the same gate; with several runs the seen
                        proteins are pooled over all runs before the expand search.
  --missed-cleavages N  (default 1)       --min-length N / --max-length N  (7 / 52)
  --min-charge N        (default 2)       --max-charge N                   (3)
  --min-mz X            (default 400)     --max-mz X                       (1200)
  --fixed-mods LIST     fixed modifications, comma-separated names as listed by `fastdia mods`
                        (default: Carbamidomethyl (C); none = no fixed modification).
                        Phospho (STY) stands for Phospho on S, T and Y.
  --variable-mods LIST  variable modifications (default: Acetyl (Protein N-term), Oxidation (M))
  --var-mods N          max variable modifications per peptide (default 5)
  --no-met-excision     do not also digest proteins without their initiator Met (default: both, as Spectronaut)
                        Defaults follow Spectronaut's. Modifications: any UniMod entry (AlphaBase's table);
                        AlphaPeptDeep predicts them from their elemental composition.
  --top-fragments N     fragments per precursor (default 12)
  --second-pass         after the search, refit RT/mass on all IDs and search again: a few percent
                        more IDs, slower. Default: one pass, with RT
                        fitted beforehand on a random 10% of the library.
  --no-deconvolve       skip the local deconvolution of overlapping precursors: faster, fewer IDs
  --no-protein-evidence skip the classification with the protein-evidence score (confident
                        precursors of the same protein, like DIA-NN's default q-value refinement):
                        faster, ~6% fewer IDs
  --no-stage2           skip the final boosted-tree rescoring of the top-3 peaks of precursors kept to q 0.8
                        (faster, fewer IDs).
  --no-protein-expectation  skip the expected-protein-intensity scores
  --no-matched-filter       skip the MS1+MS2 matched-filter scores
  --no-ladder               skip the b/y ladder-continuity scores
  --no-ratio-dev            skip the MS2/MS1 ratio against its expected value
                        (each: faster, a few percent fewer IDs)
  --no-detection-features  skip the one-scan-peak scores (seen/missed likelihood, claim rarity, window share)
  --no-ext-features        skip the DIA-NN 1.7.12-style extended scores in stage 2 (~4% fewer IDs)
)";

double secs(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }
std::string fixed1(double v) {
  char buf[32];
  std::snprintf(buf, sizeof buf, "%.1f", v);
  return buf;
}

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
      "fixed-mods", "variable-mods", "no-met-excision", "all",
      "out-mzml", "out-fasta", "protein-fraction", "lib", "out-lib", "scout-q", "save-lib", "label", "decoy-lib",
      "second-pass", "predictor", "no-deconvolve", "no-protein-evidence", "no-stage2", "no-detection-features", "no-ext-features",
      "no-protein-expectation", "no-matched-filter", "no-ladder", "no-ratio-dev", "model", "instrument", "nce",
      "decoys", "in", "raw", "out-dir", "overwrite", "qc-json", "set-reference", "keep", "seed", "labels",
      "any-label", "entrapment", "test-runs", "reference-runs", "min-frac", "epochs", "job"};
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
  progress::Log() << "threads: " << omp_get_max_threads();
#else
  (void)a;
  progress::Log() << "threads: 1 (built without OpenMP)";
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
  if (a.count("fixed-mods")) dp.fixed_mods = {get(a, "fixed-mods", "")};
  if (a.count("variable-mods")) dp.var_mods = {get(a, "variable-mods", "")};
  dp.met_excision = get(a, "no-met-excision", "0") == "0";
  for (const auto* l : {&dp.fixed_mods, &dp.var_mods})
    for (const auto& x : *l) parse_mod_list(x);  // unknown names stop here, before any work
  return dp;
}

SearchParams search_params(const Args& a) {
  SearchParams sp;
  sp.selection.top_f = std::stoi(get(a, "top-fragments", std::to_string(sp.selection.top_f)));
  sp.report_fdr = std::stod(get(a, "fdr", "0.01"));
  sp.second_pass = get(a, "second-pass", "0") != "0";
  sp.scoring.deconvolve = get(a, "no-deconvolve", "0") == "0";
  sp.protein_evidence = get(a, "no-protein-evidence", "0") == "0";
  if (get(a, "no-stage2", "0") != "0") sp.stage2_q = 0;
  sp.scoring.detection = get(a, "no-detection-features", "0") == "0";
  sp.ext_features = get(a, "no-ext-features", "0") == "0";
  sp.features.protein_expectation = get(a, "no-protein-expectation", "0") == "0";
  sp.features.matched_filter = get(a, "no-matched-filter", "0") == "0";
  sp.features.ladder = get(a, "no-ladder", "0") == "0";
  sp.features.ratio_dev = get(a, "no-ratio-dev", "0") == "0";
  return sp;
}

const char* const kDigestKeys[] = {"missed-cleavages", "min-length", "max-length", "min-charge",
                                   "max-charge", "min-mz", "max-mz", "var-mods", "top-fragments"};

std::string mods_label(const std::vector<std::string>& names) {
  std::vector<int> k;
  for (const auto& n : names)
    for (int i : parse_mod_list(n)) k.push_back(i);
  return mod_list_label(k);
}

std::string now_utc() {
  const std::time_t t = std::time(nullptr);
  char buf[32];
  std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%SZ", std::gmtime(&t));
  return buf;
}

// Records how a library was made, so a saved .fdlib can be checked before reuse.
void stamp_library(Library& lib, const Args& a, const std::string& source, const std::string& predictor,
                   bool digested = true) {
  const DigestParams dp = digest_params(a);
  lib.set_info("fastdia", FASTDIA_VERSION);
  lib.set_info("created", now_utc());
  lib.set_info("source", source);
  lib.set_info("predictor", predictor);
  if (lib.info_value("decoys").empty()) lib.set_info("decoys", "mutation, Demichev 2020 (fastdia add_decoys v1)");
  lib.set_info("missed-cleavages", std::to_string(dp.missed_cleavages));
  lib.set_info("min-length", std::to_string(dp.min_length));
  lib.set_info("max-length", std::to_string(dp.max_length));
  lib.set_info("min-charge", std::to_string(dp.min_charge));
  lib.set_info("max-charge", std::to_string(dp.max_charge));
  lib.set_info("min-mz", get(a, "min-mz", "400"));
  lib.set_info("max-mz", get(a, "max-mz", "1200"));
  lib.set_info("var-mods", std::to_string(dp.max_var_mods));
  if (digested) {  // an imported table brings its own modifications
    lib.set_info("fixed-mods", mods_label(dp.fixed_mods));
    lib.set_info("variable-mods", mods_label(dp.var_mods));
    lib.set_info("met-excision", dp.met_excision ? "yes" : "no");
  }
  lib.set_info("top-fragments", get(a, "top-fragments", "12"));
  if (a.count("label")) lib.set_info("label", get(a, "label", ""));
}

// A saved library keeps the settings it was made with. Warn when the command line asks
// for different ones, because they cannot be applied without rebuilding steps 1-4.
void check_saved_settings(const Library& lib, const Args& a, const std::string& path) {
  if (lib.info.empty()) {
    progress::Log() << "(no provenance stored: " << path << " was saved by an older fastdia)";
    return;
  }
  int n = 0;
  for (const char* k : kDigestKeys) {
    if (!a.count(k)) continue;
    const std::string saved = lib.info_value(k), asked = get(a, k, "");
    if (saved.empty() || saved == asked) continue;
    bool same = false;
    try { same = std::stod(saved) == std::stod(asked); } catch (const std::exception&) {}
    if (same) continue;
    progress::Log() << "warning: --" << k << " " << asked << " ignored, this library was built with " << saved;
    ++n;
  }
  if (n) progress::Log() << "to apply new settings, rebuild the library (search --fasta/--lib TABLE --save-lib)";
}

void print_info(const Library& lib, std::ostream& os, const std::string& indent) {
  for (const auto& line : lib.info) os << indent << line << "\n";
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
  stamp_library(lib, a, get(a, "fasta", ""), "built-in stand-in (HeuristicPredictor)");
  progress::Log() << "steps 1-4 library: " << lib.n_targets() << " target precursors + decoys (" << fixed1(secs(t0)) << " s)";
  return lib;
}

std::string file_name(const std::string& path) { return path.substr(path.find_last_of("/\\") + 1); }

// Progress lines for a list of runs: which one is being searched, and the time left from the runs already done.
void show_run(size_t k, size_t n, const std::string& path, Clock::time_point t0, const std::string& pass = "") {
  const double left = k > 0 ? secs(t0) / static_cast<double>(k) * static_cast<double>(n - k) : -1;
  progress::context(pass + "run " + std::to_string(k + 1) + " of " + std::to_string(n) + " (" + file_name(path) + ")",
                    n > 1 ? static_cast<double>(k) / static_cast<double>(n) : -1, left);
  progress::stage("reading " + pass + "run " + std::to_string(k + 1) + " of " + std::to_string(n) + ": " + file_name(path) +
                  (left >= 0 ? " (about " + progress::duration(left) + " left for all runs)" : ""), "reading");
}

// One run: normal search or scout-then-expand. Returns the library the result refers to.
void run_one(const Library& lib, const DiaRun& run, const SearchParams& sp, int scout_top, double scout_q,
             Library& lib_out, RunResult& res_out) {
  const auto t0 = Clock::now();
  if (scout_top > 0) {
    ScoutParams sc;
    sc.top_n = scout_top;
    sc.protein_q = scout_q;
    ScoutResult r = scout_search(lib, run, sp, sc);
    progress::Log() << "scout (top " << scout_top << "/protein): " << r.scout_lib.n_targets() << " targets, "
              << r.n_seen << " of " << r.n_proteins << " proteins seen, " << r.n_seen_by_decoy
              << " of them only through a decoy (" << fixed1(r.t_scout) << " s)\n"
              << "  expand: " << r.expand_lib.n_targets() << " targets (" << fixed1(r.t_expand) << " s)";
    lib_out = std::move(r.expand_lib);
    res_out = std::move(r.expand);
  } else {
    Calibration cal;
    StepTimes t;
    res_out = search_run(lib, run, sp, &cal, &t);
    lib_out = lib;
    progress::Log() << "calibration " << fixed1(t.calibration) << " s (ppm offset " << cal.ppm_offset << ", ppm tol "
              << cal.ppm_tol << ", MS1 ppm offset " << cal.ms1_ppm_offset << " tol " << cal.ms1_ppm_tol << ", rt tol " << cal.rt_tol << " min); selection " << fixed1(t.selection) << " s; scoring "
              << fixed1(t.scoring) << " s; fdr " << fixed1(t.fdr) << " s";
  }
  progress::Log() << progress::count(res_out.n_ids(0.01, lib_out)) << " precursors at 1% FDR, search " << fixed1(secs(t0)) << " s";
}

bool ends_with(const std::string& s, const std::string& e) {
  return s.size() >= e.size() && s.compare(s.size() - e.size(), e.size(), e) == 0;
}

// Library from --lib: .fdlib is loaded as is; a table is imported, decoys added, flattened.
Library library_from_file(const std::string& path, const Args& a) {
  const auto t0 = Clock::now();
  if (ends_with(path, ".fdlib")) {
    progress::stage("loading the library");
    Library lib = load_library(path);
    const std::string label = lib.info_value("label");
    progress::Log() << "library " << path << (label.empty() ? "" : " [" + label + "]") << ": " << progress::count(lib.n_targets())
              << " target precursors + decoys, steps 1-4 reused (" << fixed1(secs(t0)) << " s)";
    check_saved_settings(lib, a, path);
    return lib;
  }
  if (ends_with(path, ".speclib") || ends_with(path, ".parquet"))
    throw std::runtime_error("fastdia reads libraries as TSV or .fdlib; convert " + path +
                             " first with tools/fastdia_run.py (see docs/usage.md)");
  const DigestParams dp = digest_params(a);
  ImportParams ip;
  ip.min_charge = dp.min_charge; ip.max_charge = dp.max_charge;
  ip.min_mz = dp.min_mz; ip.max_mz = dp.max_mz; ip.max_var_mods = dp.max_var_mods;
  ImportStats st;
  Library lib = read_library_table(path, ip, &st);
  progress::Log() << "library " << path << ": " << st.rows << " rows, " << st.precursors << " precursors kept, "
            << st.skipped_mods << " skipped (unsupported mods), " << st.skipped_filters << " outside charge/m/z/mod limits, "
            << st.library_decoys << " library decoy rows ignored\n  columns used: " << st.columns;
  if (a.count("decoy-lib")) {
    ImportStats sd;
    const Library dec = read_library_table(get(a, "decoy-lib", ""), ip, &sd);
    const int64_t paired = add_predicted_decoys(lib, dec);
    progress::Log() << "predicted decoys from " << get(a, "decoy-lib", "") << ": " << dec.size() << " precursors, "
              << paired << " paired with a target of the same composition and charge";
    lib.set_info("decoys", "predicted (" + get(a, "decoy-lib", "") + ")");
  } else {
    add_decoys(lib, ip.fragments);
  }
  FlattenParams flat;
  flat.top_k = std::stoi(get(a, "top-fragments", "12"));
  flatten(lib, flat);
  stamp_library(lib, a, path, get(a, "predictor", "imported table"), false);
  progress::Log() << lib.n_targets() << " targets + decoys ready (" << fixed1(secs(t0)) << " s)";
  return lib;
}

// With --lib, gene names come from the library table (Genes column) or from --fasta (GN=), if given.
void add_genes(Library& lib, const Args& a) {
  if (!a.count("fasta")) return;
  const int64_t n = annotate_genes(lib, read_fasta(get(a, "fasta", "")));
  progress::Log() << "gene names from " << get(a, "fasta", "") << ": " << n << " of " << lib.protein_names.size()
            << " proteins";
}

int import_cmd(const Args& a) {
  if (!a.count("lib") || !a.count("out-lib")) throw std::runtime_error("import-lib needs --lib and --out-lib");
  Library lib = library_from_file(get(a, "lib", ""), a);
  add_genes(lib, a);
  if (a.count("label")) lib.set_info("label", get(a, "label", ""));
  save_library(get(a, "out-lib", ""), lib);
  std::cerr << "wrote " << get(a, "out-lib", "") << "\n";
  return 0;
}

// Step 1 only: the target precursors fastdia would search, for a predictor outside the binary
// (tools/alphapeptdeep_library.py). Steps 3-4 then run in import-lib as for any other library.
int digest_cmd(const Args& a) {
  if (!a.count("fasta") || !a.count("out")) throw std::runtime_error("digest needs --fasta and --out");
  const auto t0 = Clock::now();
  const Library lib = digest(read_fasta(get(a, "fasta", "")), digest_params(a));
  write_precursor_table(get(a, "out", ""), lib);
  std::cerr << "digest: " << lib.n_targets() << " target precursors from " << lib.protein_names.size()
            << " proteins -> " << get(a, "out", "") << " (" << fixed1(secs(t0)) << " s)\n";
  return 0;
}

// Steps 1-4 with AlphaPeptDeep's pre-trained models run inside fastdia: digest,
// predict targets, predict the shuffled decoy proteome with the same model, flatten, save.
int predict_lib_cmd(const Args& a) {
  if (!a.count("fasta") || !a.count("out-lib")) throw std::runtime_error("predict-lib needs --fasta and --out-lib");
  set_threads(a);
  const auto t0 = Clock::now();
  const std::string model_path = get(a, "model", default_apd_model_path());
  const ApdModel model(model_path);
  const int top_k = std::stoi(get(a, "top-fragments", "12"));
  ApdPredictor pred(model, std::stod(get(a, "nce", "30")), get(a, "instrument", "Lumos"), top_k);
  const std::string decoys = get(a, "decoys", "predicted");
  if (decoys != "predicted" && decoys != "mutated") throw std::runtime_error("--decoys must be predicted or mutated");
  progress::stage("loading FASTA " + get(a, "fasta", ""));
  const auto proteins = read_fasta(get(a, "fasta", ""));
  std::set<std::string> genes;
  for (const auto& p : proteins)
    if (!p.gene.empty()) genes.insert(p.gene);
  progress::Log() << progress::count(static_cast<int64_t>(proteins.size())) << " proteins and "
                  << progress::count(static_cast<int64_t>(genes.size())) << " genes in the FASTA";
  const DigestParams dp = digest_params(a);
  FragmentParams fp;
  int64_t unreviewed = 0;  // entrapment proteins (tools/entrapment.py) are written as tr| too
  for (const auto& p : proteins)
    unreviewed += p.accession.rfind("tr|", 0) == 0 && p.accession.find("ENTRAP_") == std::string::npos;
  if (2 * unreviewed > static_cast<int64_t>(proteins.size()))
    progress::Log() << "note: " << progress::count(unreviewed) << " of " << progress::count(static_cast<int64_t>(proteins.size()))
              << " proteins are unreviewed (TrEMBL). The library takes several times longer to make and to search than "
              << "with reviewed (Swiss-Prot) proteins only.";
  progress::stage("digesting the proteins");
  Library lib = digest(proteins, dp);
  const bool two = decoys == "predicted";
  progress::Log() << progress::count(lib.size()) << " target precursors generated" << (two ? ", and the decoys about as many again" : "") << " ("
            << ApdModel::kernel() << " code; variable modifications: " << mods_label(dp.var_mods) << ", up to "
            << dp.max_var_mods << " per peptide)";
  auto t = Clock::now();
  pred.set_step(two ? "step 1 of 2 (targets)" : "targets", 0, two ? 0.5 : 1);
  pred.predict(lib, fp);
  progress::Log() << "targets predicted ("
            << fixed1(secs(t)) << " s, " << pred.description() << ")";
  if (decoys == "predicted") {
    progress::stage("digesting the shuffled proteins (decoys)");
    Library dec = digest(shuffled_decoy_proteins(proteins), dp);
    t = Clock::now();
    pred.set_step("step 2 of 2 (decoys)", 0.5, 1);
    pred.predict(dec, fp);
    progress::stage("pairing targets and decoys");
    const int64_t paired = add_predicted_decoys(lib, dec);
    progress::Log() << progress::count(dec.size()) << " decoy precursors predicted (" << fixed1(secs(t)) << " s), "
                    << progress::count(paired) << " paired with a target of the same composition and charge";
    lib.set_info("decoys", "predicted (shuffled FASTA, seed 20261216, same model)");
  } else {
    add_decoys(lib, fp);
  }
  progress::stage("saving the library");
  const int64_t ng = annotate_genes(lib, proteins);
  FlattenParams flat;
  flat.top_k = top_k;
  flatten(lib, flat);
  stamp_library(lib, a, get(a, "fasta", ""), pred.description());
  for (const auto& kv : model.info())
    if (kv.rfind("sha256=", 0) == 0 || kv.rfind("source=", 0) == 0) lib.set_info("model-" + kv.substr(0, kv.find('=')), kv.substr(kv.find('=') + 1));
  save_library(get(a, "out-lib", ""), lib);
  progress::Log() << "wrote " << get(a, "out-lib", "") << ": " << progress::count(lib.n_targets()) << " targets + "
            << progress::count(lib.size() - lib.n_targets()) << " decoys, gene names for " << ng << " proteins (" << fixed1(secs(t0)) << " s)";
  return 0;
}

// The modification list (tools/gui.py reads it for its tick-box lists): label, key, UniMod id, mass, composition.
int mods_cmd(const Args& a) {
  const bool all = get(a, "all", "0") != "0";
  std::cout << "label\tkey\tunimod\tmass\tcomposition\tcommon\n";
  for (const ModDef& d : mod_table()) {
    if (!all && !d.common) continue;
    std::cout << d.label() << '\t' << d.key() << '\t' << d.unimod << '\t' << d.mass << '\t' << d.composition << '\t'
              << (d.common ? 1 : 0) << '\n';
  }
  return 0;
}

// Developer check against peptdeep (tools/apd_check.py): reads "sequence<TAB>charge" lines (fastdia notation),
// writes sequence, charge, RT and the raw (L-1) x 4 MS2 intensities.
int apd_check_cmd(const Args& a) {
  set_threads(a);
  const ApdModel model(get(a, "model", default_apd_model_path()));
  std::ifstream in(get(a, "in", ""));
  if (!in) throw std::runtime_error("apd-check needs --in FILE");
  std::vector<std::string> seqs;
  std::vector<int> z;
  std::string line;
  while (std::getline(in, line)) {
    const auto tab = line.find('\t');
    if (tab == std::string::npos) continue;
    std::string seq = line.substr(0, tab);
    if (seq.find_first_of("([") != std::string::npos) {  // DIA-NN-style modified sequence, e.g. (UniMod:1)AM(UniMod:35)K
      std::string coded;
      if (!parse_modified_sequence(seq, coded)) throw std::runtime_error("apd-check: cannot read " + seq);
      seq = coded;
    }
    seqs.push_back(seq);
    z.push_back(std::stoi(line.substr(tab + 1)));
  }
  const auto t0 = Clock::now();
  const std::vector<float> rt = model.predict_rt(seqs);
  const double t_rt = secs(t0);
  const int inst = ApdModel::instrument_index(get(a, "instrument", "QE"));
  const double nce = std::stod(get(a, "nce", "30"));
  std::vector<std::vector<float>> ms2(seqs.size());
  const auto t1 = Clock::now();
  const int64_t n = static_cast<int64_t>(seqs.size());
#pragma omp parallel for schedule(dynamic, 16)
  for (int64_t i = 0; i < n; ++i) {
    std::vector<std::vector<float>> o;
    model.predict_ms2_batch({&seqs[i]}, {z[i]}, nce, inst, o);
    ms2[i] = std::move(o[0]);
  }
  std::cerr << "apd-check: " << n << " peptides, RT " << t_rt << " s, MS2 " << fixed1(secs(t1)) << " s (batch 1)\n";
  std::ofstream out(get(a, "out", "apd_check.tsv"));
  out.precision(7);
  for (int64_t i = 0; i < n; ++i) {
    out << unimod_sequence(seqs[i]) << '\t' << z[i] << '\t' << rt[i] << '\t';
    for (size_t k = 0; k < ms2[i].size(); ++k) out << (k ? "," : "") << ms2[i][k];
    out << '\n';
  }
  return 0;
}

int lib_info_cmd(int argc, char** argv) {
  if (argc < 3) throw std::runtime_error("lib-info needs a .fdlib file");
  const Library lib = load_library(argv[2]);
  std::cout << argv[2] << "\n  n_targets=" << lib.n_targets() << "\n  n_decoys=" << lib.size() - lib.n_targets()
            << "\n  n_fragments=" << lib.frag_mz.size() << "\n  n_proteins=" << lib.protein_names.size() << "\n";
  if (lib.info.empty()) std::cout << "  (no provenance stored: saved by an older fastdia)\n";
  print_info(lib, std::cout, "  ");
  return 0;
}

int search_cmd(const Args& a) {
  set_threads(a);
  if ((!a.count("fasta") && !a.count("lib")) || !a.count("run"))
    throw std::runtime_error("search needs --run and either --lib or --fasta");
  const auto t_all = Clock::now();
  progress::Log() << progress::count(static_cast<int64_t>(a.count("run"))) << (a.count("run") == 1 ? " run" : " runs") << " to search";
  Library lib = a.count("lib") ? library_from_file(get(a, "lib", ""), a) : build_library(read_fasta(get(a, "fasta", "")), a);
  if (a.count("lib")) add_genes(lib, a);
  if (a.count("save-lib")) {
    if (a.count("label")) lib.set_info("label", get(a, "label", ""));
    save_library(get(a, "save-lib", ""), lib);
    progress::Log() << "saved steps 1-4 library: " << get(a, "save-lib", "") << " (next time: --lib " << get(a, "save-lib", "") << ")";
  }
  const SearchParams sp = search_params(a);
  const int scout_top = std::stoi(get(a, "scout-top", "0"));
  const double scout_q = std::stod(get(a, "scout-q", "0.05"));
  const std::string out = get(a, "out", "report.tsv");
  std::vector<std::string> runs;
  for (auto it = a.equal_range("run").first; it != a.equal_range("run").second; ++it) runs.push_back(it->second);
  auto load = [&](const std::string& path) {
    auto t0 = Clock::now();
    const RawRun raw = read_run(path);
    DiaRun run = index_run(raw, IndexParams{});
    progress::Log() << "read " << run.name << ": " << raw.n_spectra() << " spectra, " << run.n_windows() << " windows x "
              << run.n_cycles() << " cycles (read + index " << fixed1(secs(t0)) << " s)";
    return run;
  };
  std::ofstream(out).close();  // truncate; runs are appended below
  bool first = true;
  auto append = [&](const Library& used, const DiaRun& run, const RunResult& r) {
    const std::string tmp = out + ".part";
    write_report(tmp, used, run, r, sp.report_fdr);
    const GroupFdr pg = group_fdr(used, r.score, false, &r.qvalue), gg = group_fdr(used, r.score, true, &r.qvalue);
    progress::Log() << n_reported(pg, used, r.qvalue, sp.report_fdr) << " protein groups, "
              << n_reported(gg, used, r.qvalue, sp.report_fdr) << " genes at " << 100 * sp.report_fdr
              << "% FDR (picked protein/gene q-value and precursor q-value)";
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
  };

  if (scout_top <= 0) {
    const auto t_runs = Clock::now();
    for (size_t k = 0; k < runs.size(); ++k) {
      const std::string& path = runs[k];
      show_run(k, runs.size(), path, t_runs);
      const DiaRun run = load(path);
      Library used;
      RunResult r;
      run_one(lib, run, sp, 0, scout_q, used, r);
      append(used, run, r);
    }
  } else {
    // Scout every run and pool the seen proteins (same gate for targets and decoys, union over
    // runs). Then search the one expand library in every run, reusing that
    // run's scout calibration. With one run the indexed run is kept; with several, runs are read again.
    const auto rows = scout_rows(lib, scout_top);
    std::vector<uint8_t> seen(lib.protein_names.size(), 0);
    std::vector<Calibration> cals;
    DiaRun kept;
    int64_t decoy_only = 0;
    const auto t_runs = Clock::now();
    for (size_t k = 0; k < runs.size(); ++k) {
      show_run(k, runs.size(), runs[k], t_runs, "scout, ");
      DiaRun run = load(runs[k]);
      const auto t0 = Clock::now();
      ScoutStage st = scout_stage(lib, rows, run, sp);
      decoy_only += mark_seen(st.scout_lib, st.result, scout_q, seen);
      cals.push_back(st.calibration);
      progress::Log() << "scout (top " << scout_top << "/protein): " << st.scout_lib.n_targets() << " targets, "
                << st.result.n_ids(scout_q, st.scout_lib) << " at q <= " << scout_q << " (" << fixed1(secs(t0)) << " s)";
      if (runs.size() == 1) kept = std::move(run);
    }
    int64_t n_seen = 0;
    for (uint8_t v : seen) n_seen += v;
    const Library expand = subset(lib, expand_rows(lib, seen));
    progress::Log() << "seen proteins (all runs): " << n_seen << " of " << lib.protein_names.size() << ", " << decoy_only
              << " only through a decoy; expand library: " << expand.n_targets() << " targets";
    const auto t_expand = Clock::now();
    for (size_t k = 0; k < runs.size(); ++k) {
      show_run(k, runs.size(), runs[k], t_expand, "expand, ");
      const DiaRun run = runs.size() == 1 ? std::move(kept) : load(runs[k]);
      const auto t0 = Clock::now();
      const RunResult r = search(expand, run, cals[k], sp);
      progress::Log() << "expand: " << r.n_ids(0.01, expand) << " precursors at 1% FDR (" << fixed1(secs(t0)) << " s)";
      append(expand, run, r);
    }
  }
  std::cerr << "report: " << out << " (total " << fixed1(secs(t_all)) << " s)\n";
  return 0;
}

std::string run_stem(const std::string& path) {
  std::string base = path.substr(path.find_last_of("/\\") + 1);
  const size_t dot = base.find('.');
  return dot == std::string::npos ? base : base.substr(0, dot);
}

std::string dir_of(const std::string& path) {
  const size_t s = path.find_last_of("/\\");
  return s == std::string::npos ? std::string() : path.substr(0, s + 1);
}

// "a/b/f.tsv" + "run1" -> "a/b/f.run1.tsv"
std::string with_tag(const std::string& path, const std::string& tag) {
  const size_t slash = path.find_last_of("/\\");
  const size_t dot = path.find_last_of('.');
  if (dot == std::string::npos || (slash != std::string::npos && dot < slash)) return path + "." + tag;
  return path.substr(0, dot) + "." + tag + path.substr(dot);
}

int subset_lib_cmd(const Args& a) {
  if (!a.count("lib") || !a.count("keep") || !a.count("out-lib"))
    throw std::runtime_error("subset-lib needs --lib, --keep and --out-lib");
  const auto t0 = Clock::now();
  const Library lib = library_from_file(get(a, "lib", ""), a);
  const PanelSpec panel = read_panel(get(a, "keep", ""));
  PanelStats st;
  Library out = panel_library(lib, panel, &st);
  out.set_info("source", get(a, "lib", "") + " + panel " + get(a, "keep", ""));
  out.set_info("created", now_utc());
  if (a.count("label")) out.set_info("label", get(a, "label", ""));
  save_library(get(a, "out-lib", ""), out);
  std::cerr << "panel: " << st.found << " of " << st.asked << " precursors found in the library, " << st.decoys
            << " decoys kept, " << st.unpaired_decoys_dropped << " unpaired decoys dropped";
  if (st.rt_replaced)
    std::cerr << "; empirical RT for " << st.rt_replaced << " targets (library RT = " << st.rt_intercept << " + "
              << st.rt_slope << " x panel RT)";
  std::cerr << "\nwrote " << get(a, "out-lib", "") << " (" << fixed1(secs(t0)) << " s)\n";
  if (st.found < st.asked)
    std::cerr << "  " << st.asked - st.found << " panel precursors are not in the library (other mods, charge or m/z "
              << "limits, or a different FASTA)\n";
  return 0;
}

int qc_cmd(const Args& a) {
  set_threads(a);
  if (!a.count("lib") || !a.count("run")) throw std::runtime_error("qc needs --lib (the panel library) and --run");
  const auto t_all = Clock::now();
  progress::Log() << progress::count(static_cast<int64_t>(a.count("run"))) << (a.count("run") == 1 ? " run" : " runs") << " to check";
  const Library lib = library_from_file(get(a, "lib", ""), a);
  QcModel model;
  const bool frozen = a.count("model") > 0;
  if (frozen) {
    model = load_qc_model(get(a, "model", ""));
    const std::string label = model.info_value("label");
    progress::Log() << "QC model " << get(a, "model", "") << (label.empty() ? "" : " [" + label + "]") << ": "
              << model.features.size() << " features, " << model.layers.size() << " layers, "
              << model.reference.size() << " reference metrics";
    if (model.info_value("entrapment").empty())
      progress::Log() << "warning: this model records no entrapment result; its q-values are not validated";
  } else {
    progress::Log() << "no --model: per-run classifiers (training-data mode)";
  }
  SearchParams sp = search_params(a);
  if (frozen) sp.qc_model = &model;
  const std::string out = get(a, "out", "report.tsv");
  std::vector<std::string> runs;
  for (auto it = a.equal_range("run").first; it != a.equal_range("run").second; ++it) runs.push_back(it->second);
  std::ofstream(out).close();
  bool first = true;
  int n_flags = 0;
  std::vector<std::vector<std::pair<std::string, double>>> all_metrics;
  for (size_t k = 0; k < runs.size(); ++k) {
    const std::string& path = runs[k];
    show_run(k, runs.size(), path, t_all);
    const auto t_run = Clock::now();
    const RawRun raw = read_run(path);
    const RawStats rs = raw_stats(raw);
    const DiaRun run = index_run(raw, IndexParams{});
    const double t_read = secs(t_run);
    progress::Log() << "read " << run.name << ": " << raw.n_spectra() << " spectra, " << run.n_windows() << " windows x "
              << run.n_cycles() << " cycles (read + index " << fixed1(t_read) << " s)";
    Calibration cal;
    StepTimes t;
    const RunResult r = search_run(lib, run, sp, &cal, &t);
    const auto metrics = qc_metrics(lib, run, cal, r, rs, sp.report_fdr);
    all_metrics.push_back(metrics);
    const std::string tmp = out + ".part";
    write_report(tmp, lib, run, r, sp.report_fdr);
    {
      std::ifstream in(tmp);
      std::ofstream o(out, std::ios::app);
      std::string line;
      bool header = true;
      while (std::getline(in, line)) {
        if (header && !first) { header = false; continue; }
        header = false;
        o << line << '\n';
      }
    }
    std::remove(tmp.c_str());
    first = false;
    const double t_total = secs(t_run);
    const std::vector<std::pair<std::string, double>> timing = {
        {"read_index", t_read}, {"calibration", t.calibration}, {"selection", t.selection}, {"scoring", t.scoring},
        {"classification", t.fdr}, {"total", t_total}};
    std::string json = get(a, "qc-json", "");
    if (json.empty()) json = dir_of(out) + run_stem(path) + ".qc.json";
    else if (runs.size() > 1) json = with_tag(json, run_stem(path));
    const int nf = write_qc_json(json, run.name, path, get(a, "model", ""), frozen ? &model : nullptr, metrics, timing);
    n_flags += nf;
    auto metric = [&](const char* name) {
      for (const auto& kv : metrics)
        if (kv.first == name) return kv.second;
      return 0.0;
    };
    progress::Log() << metric("precursors") << " precursors, " << metric("protein_groups") << " protein groups at "
              << 100 * sp.report_fdr << "% FDR; MS2 " << metric("ms2_ppm_median") << " ppm, FWHM "
              << metric("fwhm_median_s") << " s; " << nf << " flags -> " << json << " (" << fixed1(t_total) << " s)";
  }
  if (a.count("set-reference")) {
    if (!frozen || runs.size() < 3) throw std::runtime_error("--set-reference needs --model and at least 3 runs");
    model.reference = qc_reference(all_metrics);
    save_qc_model(get(a, "model", ""), model);
    progress::Log() << "normal range of " << runs.size() << " runs stored in " << get(a, "model", "");
  }
  std::cerr << "report: " << out << " (" << n_flags << " QC flags in all; total " << fixed1(secs(t_all)) << " s)\n";
  return 0;
}

// Files as given; from a folder, every .mzML and .raw file, but not the .raw file of an .mzML.
std::vector<std::string> run_files(const std::vector<std::string>& items) {
  std::vector<std::string> out;
  for (const auto& item : items) {
    if (!std::filesystem::is_directory(item)) { out.push_back(item); continue; }
    std::map<std::string, std::string> found;
    for (const auto& e : std::filesystem::directory_iterator(item)) {
      std::string ext = e.path().extension().string();
      for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
      if (ext == ".mzml") found[qc_run_name(e.path().string())] = e.path().string();
      else if (ext == ".raw") found.emplace(qc_run_name(e.path().string()), e.path().string());
    }
    if (found.empty()) throw std::runtime_error("no .mzML or .raw files in the folder " + item);
    for (const auto& f : found) out.push_back(f.second);
  }
  return out;
}

int qc_train_cmd(const Args& a) {
  auto all = [&](const char* key) {
    std::vector<std::string> v;
    for (auto r = a.equal_range(key); r.first != r.second; ++r.first) v.push_back(r.first->second);
    return v;
  };
  if (!a.count("lib") || !a.count("run") || !a.count("labels") || !a.count("out-dir"))
    throw std::runtime_error("qc-train needs --lib, --run, --labels and --out-dir");
  set_threads(a);
  QcTrainParams p;
  p.runs = run_files(all("run"));
  p.reports = all("labels");
  p.test_runs = all("test-runs");
  p.reference_runs = all("reference-runs");
  p.entrapment_fasta = get(a, "entrapment", "");
  p.out_dir = get(a, "out-dir", "");
  p.label = get(a, "label", "HeLa QC");
  p.version = FASTDIA_VERSION;
  p.any_report = get(a, "any-label", "0") != "0";
  p.min_frac = std::stod(get(a, "min-frac", "0.5"));
  p.epochs = std::stoi(get(a, "epochs", "20"));
  p.seed = std::stoull(get(a, "seed", "1"));
  p.search = search_params(a);
  if (a.count("job") && (std::sscanf(get(a, "job", "").c_str(), "%d/%d", &p.job, &p.jobs) != 2 || p.jobs < 1 || p.job < 0 || p.job >= p.jobs))
    throw std::runtime_error("--job needs K/N, with K from 0 to N-1");
  if (p.entrapment_fasta.empty()) progress::Log() << "warning: without --entrapment, the real error rate is not checked";
  qc_train(library_from_file(get(a, "lib", ""), a), p);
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
  std::vector<uint8_t> present;
  const RawRun raw = simulate_run(targets, sim, &present);
  std::set<std::string> truth;
  for (int64_t i = 0; i < targets.size(); ++i)
    if (present[i]) truth.insert(targets.sequence[i] + "/" + std::to_string(targets.charge[i]));
  std::cerr << "simulated run: " << raw.n_spectra() << " spectra, " << raw.mz.size() << " peaks (" << fixed1(secs(t0)) << " s)\n";
  const Library lib = build_library(proteome, a);
  t0 = Clock::now();
  const DiaRun run = index_run(raw, IndexParams{});
  std::cerr << "step 5 index: " << run.n_windows() << " windows x " << run.n_cycles() << " cycles (" << fixed1(secs(t0)) << " s)\n";
  Library used;
  RunResult r;
  run_one(lib, run, search_params(a), std::stoi(get(a, "scout-top", "0")), std::stod(get(a, "scout-q", "0.05")), used, r);
  // Ground truth is known here: the real false-target rate among reported targets.
  int64_t ids = 0, wrong = 0;
  for (int64_t i = 0; i < used.size(); ++i) {
    if (used.decoy[i] || r.qvalue[i] > 0.01) continue;
    ++ids;
    wrong += !truth.count(used.sequence[i] + "/" + std::to_string(used.charge[i]));
  }
  std::cerr << "true false-target rate at 1% FDR: " << (ids ? 100.0 * wrong / ids : 0.0) << " % (" << wrong << " of "
            << ids << " not in the simulated sample)\n";
  return 0;
}

int convert_cmd(const Args& a) {
  std::vector<std::string> items;
  for (auto r = a.equal_range("raw"); r.first != r.second; ++r.first) items.push_back(r.first->second);
  if (items.empty()) throw std::runtime_error("convert needs --raw (a Thermo .raw file, or a folder with .raw files)");
  const std::string out_dir = get(a, "out-dir", "");
  const bool overwrite = get(a, "overwrite", "0") != "0";
  const std::vector<std::string> raws = raw_files(items);
  std::map<std::string, std::string> made_from;  // mzML -> .raw, to refuse two files with one name
  for (const auto& r : raws) {
    const auto it = made_from.emplace(mzml_path(r, out_dir), r);
    if (!it.second) throw std::runtime_error(it.first->second + " and " + r + " would both become " + it.first->first);
  }
  if (!out_dir.empty()) std::filesystem::create_directories(out_dir);
  set_threads(a);
  std::string failed;
  size_t k = 0;
  for (const auto& r : raws) {
    const std::string mzml = mzml_path(r, out_dir), at = "[" + std::to_string(++k) + "/" + std::to_string(raws.size()) + "] ";
    if (!overwrite && is_file(mzml)) {
      progress::Log() << at << mzml << " exists: skipped";
      continue;
    }
    const auto t0 = Clock::now();
    try {
      const int64_t n = convert_raw(r, mzml, FASTDIA_VERSION);
      progress::Log() << at << mzml << ": " << n << " spectra (" << fixed1(secs(t0)) << " s)";
    } catch (const std::exception& e) {
      progress::Log() << at << "FAILED: " << e.what();
      failed += (failed.empty() ? "" : ", ") + r;
    }
  }
  if (!failed.empty()) throw std::runtime_error("not converted: " + failed);
  return 0;
}

int simulate_cmd(const Args& a) {
  if (!a.count("out-mzml") || !a.count("out-fasta")) throw std::runtime_error("simulate needs --out-mzml and --out-fasta");
  const int n_prot = std::stoi(get(a, "proteins", "500"));
  SimParams sim;
  sim.seed = std::stoull(get(a, "seed", std::to_string(sim.seed)));  // another run of the same sample
  sim.present_fraction = std::stod(get(a, "present", "0.3"));
  sim.protein_fraction = std::stod(get(a, "protein-fraction", "1"));
  const auto proteome = random_proteome(n_prot, 350, 11);
  Library targets = digest(proteome, digest_params(a));
  HeuristicPredictor().predict(targets, FragmentParams{});
  RawRun raw = simulate_run(targets, sim, nullptr);
  raw.name = "synthetic";
  write_mzml(get(a, "out-mzml", ""), raw, true);
  if (a.count("out-lib")) write_library_table(get(a, "out-lib", ""), targets);  // the 'true' predicted library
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
    if (cmd == "version" || cmd == "--version") {
      std::cout << "fastdia " FASTDIA_VERSION "\n";
      const std::string reader = raw_reader_path();  // tools/gui.py reads this line
      std::cout << "Thermo .raw reader: " << (reader.empty() ? "not installed" : reader) << "\n";
      if (!reader.empty())  // attribution required by Thermo's license (packaging/THIRD-PARTY-TERMS.txt)
        std::cout << "RawFileReader. Copyright (c) 2016-2026 by Thermo Fisher Scientific, Inc. All rights reserved.\n";
      return 0;
    }
    if (cmd == "lib-info") return lib_info_cmd(argc, argv);
    if (cmd == "mods") return mods_cmd(parse_args(argc, argv, 2));
    const Args a = parse_args(argc, argv, 2);
    progress::start_clock();
    if (cmd == "search" || cmd == "qc" || cmd == "qc-train" || cmd == "predict-lib") {
      const char* every = std::getenv("FASTDIA_PROGRESS");
      const bool set = every && *every;  // by tools/gui.py, for its progress bar
      progress::enable(set ? std::atof(every) : 30, set);
    }
    if (cmd == "search") return search_cmd(a);
    if (cmd == "bench") return bench(a);
    if (cmd == "convert") return convert_cmd(a);
    if (cmd == "simulate") return simulate_cmd(a);
    if (cmd == "import-lib") return import_cmd(a);
    if (cmd == "digest") return digest_cmd(a);
    if (cmd == "qc") return qc_cmd(a);
    if (cmd == "qc-train") return qc_train_cmd(a);
    if (cmd == "subset-lib") return subset_lib_cmd(a);
    if (cmd == "predict-lib") return predict_lib_cmd(a);
    if (cmd == "apd-check") return apd_check_cmd(a);
    std::cerr << kUsage;
    return 2;
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }
}
