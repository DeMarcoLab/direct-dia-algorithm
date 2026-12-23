# fastdia architecture and plan

> For developers. Users: see [Getting started](getting-started.md) and [How it works](how-it-works.md).


fastdia is a library-free (direct-DIA, FASTA-only) search engine written from scratch in C++,
following the 13 steps described in [pipeline.md](reports/pipeline.md). Goal: the speed of DIA-NN with
code we own, so that the slow steps (candidate selection and scoring, [hotspots.md](reports/hotspots.md))
and new ideas such as the [scout-then-expand search](reports/proposal-protein-guided-search.md) can be
changed freely.

## Decisions

| Question | Decision | Why |
|---|---|---|
| Language | **C++17, one binary** (Alex, 2026-12-14) | Fastest end state, one artifact to ship. |
| Build | CMake >= 3.16; **no required third-party libraries** | Builds with a stock compiler on Linux, macOS and Windows. CI checks all three. |
| Threads | OpenMP **if the compiler has it**, otherwise single-threaded | Apple Clang has no OpenMP by default; the build still works. MSVC uses `/openmp:llvm`. |
| CPU tuning | Off by default (`-DFASTDIA_NATIVE=ON` to enable `-march=native`) | A default build runs on any x86-64 / ARM64 machine. |
| AVX2 | Off by default (`-DFASTDIA_AVX2=ON`, x86-64 from 2013 on, no FMA) | About 5% faster; results identical to the portable build. |
| Randomness | Own RNG (splitmix64, Box-Muller) | `std::` distributions differ between standard libraries; tests must match everywhere. |
| Reuse of DIA-NN | Methods from papers/docs only | Its repository is "all rights reserved" and the engine source is not public. |
| Reuse of AlphaDIA | Design reference now; port code with attribution where it saves work | Apache-2.0 allows it. Its hot loops are Rust and Python, so "reuse" in a C++ binary means porting, see NOTICE. |

## Build and run

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
./build/fastdia bench --proteins 2000          # synthetic end-to-end run with per-step timings
```

## Code layout: one module per pipeline step

| Step | File | Status in this version |
|---|---|---|
| 1 Digest | `src/library.cpp` `digest`, `read_fasta` | Trypsin/P, missed cleavages, length, charge, m/z range, initiator Met removal, any UniMod fixed/variable modifications (`src/mods.cpp`; default CAM fixed, protein N-term acetyl + Met-ox variable). |
| 2 Predict RT / MS2 | `src/apd.cpp`, `src/library_io.cpp`, `tools/diann_library.py`, `tools/apd_weights.py`, `tools/alphapeptdeep_library.py` | **From a pre-trained predictor, chosen with `--predictor`**: DIA-NN's (default; `.predicted.speclib` → `.parquet` → `.tsv` → `.fdlib`) or AlphaPeptDeep's, **run inside fastdia** (`fastdia predict-lib`: C++ inference of the released MS2 transformer and RT CNN-LSTM, AVX-512/AVX2/portable matrix kernels, equal to peptdeep to ~1e-5; weights converted once by `tools/apd_weights.py`) or through peptdeep (`--apd-backend python`: `fastdia digest` → AlphaPeptDeep in env `fastdia-apd` → `.tsv` → `.fdlib`), found/generated once per FASTA + settings in `~/.fastdia/libraries`. The `.fdlib` (format 2) stores steps 1-4 done plus provenance (source, predictor, decoys, settings, label); `search --lib X.fdlib` skips steps 1-4, `--save-lib` writes one, `lib-info` shows it. `HeuristicPredictor` remains as a stand-in for tests. |
| 3 Decoys | `src/library.cpp` `add_decoys` | DIA-NN's published residue-mutation scheme; target/decoy rows are paired. |
| 4 Flatten | `src/library.cpp` `flatten`, `subset` | Top-k fragments, normalised; precursors sorted by m/z. `subset` is the hook for calibration and scout/expand. |
| 5 Raw data | `src/mzml.cpp`, `src/thermo_raw.cpp`, `src/run.cpp`, `src/run_index.cpp` | mzML reader (zlib via vendored miniz; spectra decoded in parallel), Thermo `.raw` through the separate `fastdia-raw` program (`rawreader/`, .NET, streams spectra over a pipe), isolation-scheme detection, cycle assignment, **log-m/z bucketed, cycle-sorted index** built in parallel per window. |
| 6 Calibration | `src/pipeline.cpp` `calibrate` | Random target subset (+ decoys), doubling until enough 1 % IDs; piecewise-linear RT fit; MS2 ppm offset and tolerance from residual quantiles; iterates to convergence. |
| 7 Selection | `src/selection.cpp` | **Fresh kernel**: per precursor, fragment XICs from the index, Gaussian smoothing, log-weighted co-elution score scaled by the fraction of fragments present, top-C separated apexes. OpenMP over precursors. |
| 8 Scoring | `src/scoring.cpp` | **Fresh kernel**: 12 features (co-elution, spectral angle, mass error, RT error, matched fraction, hyperscore, ...). |
| 9 FDR | `src/fdr.cpp`, `src/gbt.cpp`, `compete` and `stage2` in `src/pipeline.cpp` | Semi-supervised iterative LDA, then an MLP ensemble with 3-fold cross-validation (docs/reports/scores.md); best candidate per precursor, q-values; then **shared-signal competition** (fragment-indexed) and q-values again; protein evidence and a second classification; stage 2 rescores the best peaks to q 0.3 with boosted trees (folds and histogram features on all threads, same trees for any thread count). The optional second pass refits RT/mass on all first-pass IDs and searches again. |
| Experiments | `src/experiments.cpp` | Opt-in `FASTDIA_*` score experiments, the score cache and diagnostic dumps, kept out of `search()` (docs/reports/scores.md, Developer aids). |
| 10 Quant | `src/pipeline.cpp` `search` | First version: sum of the 3 largest fragment areas. |
| Scout/expand | `src/scout.cpp` | `--scout-top N`: top-N proteotypic peptides per protein (heuristic rank from the feasibility test); symmetric target/decoy gate at `--scout-q` 5 %; union of seen proteins over runs; then all peptides of proteins seen. The same two-step search can be run with DIA-NN as the engine, or as a hybrid (fastdia scouts, DIA-NN expands), by `tools/diann_scout.py` (usage.md section 9). |
| HeLa QC mode | `src/qc_model.cpp`, `src/qc.cpp`, `fastdia qc` / `subset-lib` in `app/main.cpp`, `tools/qc/` | Fixed panel library (`panel_library`: kept targets, their decoys, empirical RT shared by each pair), frozen network (`.fdqc`, `qc_classify`) in place of step 9's per-run classifiers, QC metrics and JSON report (`qc_metrics`, `write_qc_json`). Training is offline in `tools/qc/` (numpy), driven by `train_pipeline.py` (docs/qc-training.md). |
| Release packages | `.github/workflows/release.yml`, `packaging/`, `Dockerfile`, `src/platform.cpp` | Ready-made downloads (docs/install.md): static binaries (`-DFASTDIA_STATIC=ON`) with the converted AlphaPeptDeep model installed in `share/fastdia/models`, found relative to the binary (`executable_dir`); Windows Inno Setup installer, macOS universal `.pkg`, Linux AppImage, container image; draft GitHub release on a `vX.Y.Z` tag. |
| 11-13 MBR, proteins, LFQ | `include/fastdia/pipeline.hpp` (interfaces described) | Planned. |

The data passed between steps is plain structure-of-arrays (`Library`, `RawRun`, `DiaRun`, `Queries`,
`Candidates`, `Scores`) so that each kernel takes flat arrays and can later move to SIMD or GPU code
without changing its callers.

## What the first version does (synthetic data)

Synthetic data comes from `src/synthetic.cpp`: a random proteome, the heuristic library, and a simulated
DIA run with a nonlinear RT shift, a +4 ppm mass error, fragment-intensity noise and 150 noise peaks per
spectrum. Because the same heuristic made the library and the data, **these numbers test the plumbing and
the speed, not real-world sensitivity.**

Test case (400 proteins, 72 k precursors incl. decoys, 4 threads, ~1 s for the whole search): 96 % of the
simulated precursors found at 1 % FDR; calibration recovers the +4 ppm offset to within 0.1 ppm.
The **true** false-target rate is about 4 %, not 1 %: absent Met/Met-ox variants of present
peptides share most fragments and almost the same RT. Half of them have every top fragment in common, so
only MS1 features can separate them. This is the first accuracy item to fix.

Benchmark `fastdia bench --proteins 8000` (1.42 M precursors incl. decoys, 32 windows × 1500 cycles,
186 M peaks, 4 cores of a cloud VM):

| Step | Time |
|---|---|
| 1-4 library | 4.9 s |
| 5 index | 2.2 s |
| 6 calibration | 0.4 s |
| 7 selection | 7.8 s |
| 8 scoring | 4.3 s |
| 9 classifier + competition | 9.2 s (single-threaded; easy to parallelise) |

### Scout-then-expand on synthetic data

`fastdia bench --proteins 8000 --protein-fraction 0.4 --present 0.5 --scout-top N` (708 k target precursors,
40 % of proteins in the sample, 4 cores). Search time excludes library building and indexing. "Real false rate" is
measured against the simulation's ground truth.

| mode | proteins seen (via decoy only) | expand targets | precursors at 1 % FDR | real false rate | search time |
|---|---|---|---|---|---|
| full library | - | 708 k | 133.6 k | 1.50 % | 19.4 s |
| `--scout-top 3` | 3,622 (206) | 319 k | 133.0 k (99.5 %) | 1.37 % | 11.9 s |
| `--scout-top 5` | 3,956 (321) | 349 k | 135.9 k (102 %) | 1.48 % | 13.0 s |

With the symmetric gate the scout's real false rate is no higher than the full search's. The full search is itself
above the nominal 1 %; MS1 features are the planned fix.

## Next steps, in order

1. ~~Read real data~~ (mzML done; Thermo `.raw` directly through `fastdia-raw`, see usage.md). Test on a
   small public DIA dataset and compare with DIA-NN using `tools/compare_with_diann.py`.
2. ~~Real predicted library~~: imported from DIA-NN (Alex, 2026-12-14: generate with DIA-NN once, then import).
   Later option: AlphaPeptDeep models inside fastdia via ONNX Runtime, so DIA-NN is not needed at all.
3. ~~MS1 features~~ (done 2026-12-16, docs/reports/scores.md).
4. ~~Classifier~~: MLP ensemble with cross-validation (done 2026-12-16). Still 41% of DIA-NN's IDs on HeLa; see
   docs/reports/scores.md for what was tried and what is next.
5. **Peak width calibration** (smoothing sigma, competition distance in units of peak width).
6. Quantification, MBR, protein inference + protein FDR, LFQ (steps 10-13).
7. **Speed work** on real data: profile, then the levers in [hotspots.md](reports/hotspots.md) and the
   scout-then-expand search (uses `subset`).
