# Audit against goals.md

Each audit checks the code and docs against [goals.md](../goals.md). Newest first.

## 2026-12-19 (PR 5 + PR 6 merged, multithreading and cleanup)

Result: **one rule reworded (R18), the rest hold.**

| Rule | Status | Evidence |
|---|---|---|
| **R18 decoys** | **Reworded** | R18 said decoys are predicted "by DIA-NN (DIA-NN stays the only predictor)", which PR 6 (R7, AlphaPeptDeep) contradicts. Now: predicted by the same predictor as the targets. Only DIA-NN-predicted decoys have been entrapment-tested (R12). |
| G1 speed | OK | Synthetic 2,000-protein run, 4 threads: search 120 s -> 81 s, mzML read 8.0 s -> 3.3 s; report bit-identical. |
| G2 / R12 FDR | OK | No change to any result: default report, kept experiments and trace dump are byte-identical before and after. |
| R1, R2 | OK | Still one C++17 binary, no new dependency; builds without OpenMP with warnings as errors. |

## 2026-12-17 (PR 5 before merge: DIA-NN scout + fastdia scoring work)

Result: **no open deviation; one wording to confirm (R7).**

| Rule | Status | Evidence |
|---|---|---|
| G1 speed | OK | HeLa 250 pg, 4 threads: fastdia ~160 s search vs DIA-NN 2.7 ~480 s ([scores.md](scores.md)). |
| G2 / R12 FDR | OK | Every default-on scoring change was checked with in-protein entrapment (3 runs x 2 seeds): real 1% FDR holds; synthetic test 2.66% (limit 3%). Protein/gene FDR (R17) and predicted decoys (R18) in place. |
| G3 DIA-NN scout | OK | `tools/diann_scout.py`, real DIA-NN 2.7 runs ([diann-scout-results.md](diann-scout-results.md)). |
| R1, R2 | OK | Engine still one C++17 binary, no new dependency (boosted trees in `src/gbt.cpp`, written fresh). |
| R5 | OK | AlphaDIA ideas (one-scan-peak scores) cited in `NOTICE`, `src/detection.cpp`, scores.md. |
| R6 | OK | Ideas from DIA-NN 1.7.12 (CC BY 4.0, Alex relaxed R6 on 2026-12-16) cited in `NOTICE`, `src/ext_features.cpp`, scores.md; no 2.x code. |
| **R7 no training** | **Wording to confirm** | No predictor is trained. The classifiers (LDA, MLP, boosted trees) are trained per run on that run's own targets and decoys, as since v0 and as in DIA-NN; nothing pre-trained ships. Suggest R7 says so explicitly. Offline diagnostics that used DIA-NN's IDs as labels (`tools/diagnostics/`) are not part of the engine. |
| R13 | OK | compare_with_diann self-test passes. |
| R15 | OK | usage.md options table now lists `--second-pass` and the `--no-...` switches; `FASTDIA_*` variables documented in scores.md as experiments only. |
| R16 | OK | `check_env --imports` clean; torch was used only for an offline test and is not imported by any tool. |

## 2026-12-16 (AlphaPeptDeep as a step 2 choice)

Alex asked for the code and docs to run step 2 with AlphaPeptDeep from Python, as a choice next to DIA-NN.
Result: **1 rule changed on purpose (R7), the rest hold.**

| Rule | Status | Evidence |
|---|---|---|
| **R7 predictor** | **Changed in this PR, by Alex's request** | R7 said "DIA-NN's pre-trained predictor". It now says a pre-trained predictor chosen by the user: DIA-NN (default) or AlphaPeptDeep's released models. Still no predictor of our own and no training. |
| R1-R3 C++ / helpers | OK | The search stays in the binary. New C++ is only `fastdia digest` (step 1 output as a table, existing `digest()`) and `import-lib --predictor` (provenance text). AlphaPeptDeep runs in a Python helper, like the DIA-NN driver. |
| R5 reuse / licences | OK | AlphaPeptDeep and AlphaBase are Apache-2.0 and are called as libraries, not copied. |
| R8 library folder | OK | Same folder and "ask first" flow; the prompt offers `[a]` AlphaPeptDeep. The AlphaPeptDeep library has its own key (predictor + instrument + NCE), so existing DIA-NN keys are unchanged. |
| R16 environment | OK, extended | AlphaPeptDeep needs numpy < 2 and pandas < 3, so it gets `environment-alphapeptdeep.yml` (python 3.11, pytorch 2.7 CPU, numpy 1.26, pandas 2.2, pyarrow 19, numba 0.61; alphabase 1.11.0 and peptdeep 1.5.1 from PyPI, as they are on neither conda-forge nor bioconda). Solves for linux-64, osx-64, osx-arm64, win-64; created on Linux and its self-test passes. `check_env.py --imports` checks the helper against that file. New CI job creates it on all three systems and runs the workflow test with `--predictor alphapeptdeep`. |
| R13 comparison | OK | Untouched; the AlphaPeptDeep vs DIA-NN prediction benchmark is in `docs/reports/predictor-comparison.md`. |
| Open | PTMs | AlphaPeptDeep predicts PTMs, but fastdia's digest and import still handle only CAM C and Met-ox. |

## 2026-12-15 (C++ build requirements)

Alex asked to look for any forgotten library or environment requirement for the C++ code. Result: **no missing
library**, and 4 gaps were fixed.

| Check | Result |
|---|---|
| External libraries / downloads | None. Only OpenMP is looked up (optional). No FetchContent, no submodules; miniz is vendored. Builds offline. |
| Headers self-contained | Every header in `include/fastdia/` compiles on its own (GCC 13, Clang 18). The build is clean with libc++ and `_LIBCPP_REMOVE_TRANSITIVE_INCLUDES` (Clang 19), which catches missing `#include`s the way macOS would. |
| No non-portable APIs | No `std::filesystem`, floating-point `from_chars`, POSIX-only or compiler-specific calls; `omp.h` only under `#ifdef _OPENMP`. |
| Toolchains built and tested by hand | GCC 9.5 + CMake 3.16.5, GCC 13 + CMake 3.16.8, Clang 18, Clang 19 + libc++ + llvm-openmp, without OpenMP: all 22 tests pass. |
| **Gap: `ctest --test-dir`** | Fixed in docs. It needs CMake 3.20, but the docs said 3.16. |
| **Gap: macOS OpenMP** | Fixed. The macOS CI built single-threaded, and the documented `-DOpenMP_ROOT` flag was never tested. CMake now finds Homebrew's or conda's libomp on its own, and CI installs libomp and fails if OpenMP is off. |
| **Gap: MSVC warnings** | Fixed. 3 warnings (C4244 double→float in the mzML reader, C4267, C4458). CI now builds with warnings as errors (`FASTDIA_WERROR`) on every system. |
| **Gap: minimums not tested** | Fixed. A new CI job builds and tests with GCC 9 + CMake 3.16, and another builds without OpenMP. Runtime libraries needed when copying the binary are documented (../usage.md §2). |

## 2026-12-15 (environment)

Result: **1 deviation found and fixed.** The Python helpers imported pandas, pyarrow, numpy and scikit-learn,
but nothing declared or installed them, so a fresh machine failed with a bare `ImportError` (Alex, 2026-12-15).
New rule R16.

| Rule | Status | Evidence |
|---|---|---|
| **R16 one environment** | **Deviation, fixed here** | `environment.yml` (Python 3.12, pandas 3.1, pyarrow 26.0, numpy 2.5, scikit-learn 1.10, CMake 4.5, Ninja 1.13, cxx-compiler 1.11, llvm-openmp 23.1, pyflakes 3.4) solves for linux-64, osx-64, osx-arm64 and win-64; `environment-raw.yml` (ThermoRawFileParser 1.4.5) solves for linux-64 and osx-64. Created on Linux: fastdia builds with OpenMP, 22/22 tests, all helper self-tests and the workflow test pass inside it. Missing libraries now stop with a message naming the library and `conda activate fastdia` (`tools/_deps.py`). `tools/check_env.py` reports what is installed; `--imports` (in CI) fails if a script imports something not in `environment.yml`. A new CI job creates the environment on all three systems. |
| R2 builds anywhere | OK | The engine still needs no third-party library; conda is optional (../usage.md §1 option B). |
| R15 docs | OK | `docs/usage.md` §1 rewritten (conda option A, system tools option B), README quick start uses the environment. |

## 2026-12-14 (branch of PR 3, after the library-import commit)

Result: **5 deviations found. 4 are fixed in this PR, 1 needs work (engine FDR).** Alex confirmed R3 (Python helpers) the same day.

| Rule | Status | Evidence |
|---|---|---|
| G1 speed | OK | Selection and scoring are new C++ kernels; synthetic 708 k-target search 19 s full, 12 s with `--scout-top 3` (4 cores). |
| **G2 trustworthy FDR** | **Deviation, open** | On synthetic data the engine's real false rate at a reported 1 % is **1.5 %** (`fastdia bench`, ground truth known). An entrapment check (1,000 proteins + 1,000 shuffled entrapment proteins) estimates **2.2 %** for the full search. Main cause seen so far: Met / Met-ox forms of the same peptide sharing fragments, with no MS1 score to separate them (../architecture.md). Fix planned: MS1 features, then re-check with `tools/entrapment.py`. |
| R1 all C++, one binary | OK | `fastdia` holds steps 1-10; no Python in the search path. |
| R2 builds anywhere | OK | CI green on Linux, macOS and Windows for this branch (incl. the library workflow test with a fake DIA-NN). No required dependencies; miniz vendored (MIT). |
| R3 helper scripts | OK (confirmed by Alex) | `tools/*.py` drive DIA-NN, convert `.parquet`, compare and run entrapment. The search is C++ only. |
| R4 slow parts fresh | OK | `src/selection.cpp`, `src/scoring.cpp` written from scratch. |
| R5 AlphaDIA attribution | OK | No AlphaDIA code ported yet; `NOTICE` lists AlphaDIA as design reference. |
| R6 no DIA-NN code | OK | Only the published decoy scheme (`src/library.cpp`, cites Demichev 2020); DIA-NN is called as an external program and never copied. |
| R7 library from DIA-NN | OK | `fastdia search --lib`, `tools/diann_library.py`. The built-in `HeuristicPredictor` remains only for `--fasta` test runs and the synthetic tests; docs say so. Not yet tried with a real DIA-NN binary. |
| R8 default location + ask | OK | `~/.fastdia/libraries` / `$FASTDIA_LIB_DIR`; asks before generating or importing; `--yes` fails instead of searching without a library (tested in `tools/test_workflow.py`). |
| R9 `--scout-top N` | OK | Any N ≥ 1; tested for 1, 2, 3, 5. |
| **R10 symmetric decoy gating** | **Deviation, fixed here** | Before: only *target* hits opened a protein; decoy proteins could never pass the gate (the Jeong 2012 bias). Now `mark_seen` (`src/scout.cpp`) opens a protein when a target **or** a decoy proteotypic precursor passes, and the expand search keeps both. Synthetic: true false rate with top 3 = 1.37 %, top 5 = 1.48 %, full = 1.50 %, so the scout is no worse than the full search. Entrapment: 0.7 % (scout top 3) vs 2.2 % (full). |
| **R11 lenient gate** | **Deviation, fixed here** | Before: gate at 1 %. Now 5 % (`--scout-q`, default 0.05). |
| **R11 union over runs** | **Deviation, fixed here** | Before: each run scouted and expanded alone. Now all runs are scouted first, seen proteins are pooled, and one expand library is searched in every run. |
| **R12 entrapment** | **Deviation, fixed here** | Before: no tool. Now `tools/entrapment.py make/evaluate` (Wen et al. 2025 combined estimate), and `fastdia bench` prints the real false rate from the simulation truth. Still to do: an entrapment run on real data (needs Alex's data and DIA-NN). |
| R13 DIA-NN comparison | OK | `tools/compare_with_diann.py`, same library for both tools; self-test in CI. |
| R14 Thermo via mzML | OK | `docs/usage.md` §3. |
| R15 docs | OK | `docs/usage.md` updated for `--scout-q`, multi-run scout and entrapment. |
