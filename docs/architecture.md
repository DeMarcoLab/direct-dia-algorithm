# fastdia architecture and plan

fastdia is a library-free (direct-DIA, FASTA-only) search engine written from scratch in C++,
following the 13 steps described in [pipeline.md](pipeline.md). Goal: the speed of DIA-NN with
code we own, so that the slow steps (candidate selection and scoring, [hotspots.md](hotspots.md))
and new ideas such as the [scout-then-expand search](proposal-protein-guided-search.md) can be
changed freely.

## Decisions

| Question | Decision | Why |
|---|---|---|
| Language | **C++17, one binary** (Alex, 2026-12-14) | Fastest end state, one artifact to ship. |
| Build | CMake >= 3.16; **no required third-party libraries** | Builds with a stock compiler on Linux, macOS and Windows. CI checks all three. |
| Threads | OpenMP **if the compiler has it**, otherwise single-threaded | Apple Clang has no OpenMP by default; the build still works. MSVC uses `/openmp:llvm`. |
| CPU tuning | Off by default (`-DFASTDIA_NATIVE=ON` to enable `-march=native`) | A default build runs on any x86-64 / ARM64 machine. |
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
| 1 Digest | `src/library.cpp` `digest`, `read_fasta` | Trypsin/P, missed cleavages, length, charge, m/z range, fixed CAM, variable Met-ox. |
| 2 Predict RT / MS2 | `src/library.cpp` `Predictor`, `HeuristicPredictor` | **Stand-in only** (hydrophobicity RT, rule-based b/y intensities). Real predictor is the next big item, see below. |
| 3 Decoys | `src/library.cpp` `add_decoys` | DIA-NN's published residue-mutation scheme; target/decoy rows are paired. |
| 4 Flatten | `src/library.cpp` `flatten`, `subset` | Top-k fragments, normalised; precursors sorted by m/z. `subset` is the hook for calibration and scout/expand. |
| 5 Raw data | `src/mzml.cpp`, `src/run.cpp`, `src/run_index.cpp` | mzML reader (zlib via vendored miniz), isolation-scheme detection, cycle assignment, **log-m/z bucketed, cycle-sorted index** built in parallel per window. |
| 6 Calibration | `src/pipeline.cpp` `calibrate` | Random target subset (+ decoys), doubling until enough 1 % IDs; piecewise-linear RT fit; MS2 ppm offset and tolerance from residual quantiles; iterates to convergence. |
| 7 Selection | `src/selection.cpp` | **Fresh kernel**: per precursor, fragment XICs from the index, Gaussian smoothing, log-weighted co-elution score scaled by the fraction of fragments present, top-C separated apexes. OpenMP over precursors. |
| 8 Scoring | `src/scoring.cpp` | **Fresh kernel**: 12 features (co-elution, spectral angle, mass error, RT error, matched fraction, hyperscore, ...). |
| 9 FDR | `src/fdr.cpp`, `compete` in `src/pipeline.cpp` | Semi-supervised iterative LDA, best candidate per precursor, q-values; then **shared-signal competition** (fragment-indexed) and q-values again. |
| 10 Quant | `src/pipeline.cpp` `search` | First version: sum of the 3 largest fragment areas. |
| Scout/expand | `src/scout.cpp` | `--scout-top N`: top-N proteotypic peptides per protein (heuristic rank from the feasibility test), then all peptides of proteins seen. |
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
40 % of proteins in the sample, 4 cores). Search time excludes library building and indexing.

| mode | scout targets | proteins seen | expand targets | precursors at 1 % FDR | search time |
|---|---|---|---|---|---|
| full library | - | - | 708 k | 133.6 k | 19.0 s |
| `--scout-top 2` | 28 k | 2,881 | 255 k | 120.2 k (90 %) | 10.1 s |
| `--scout-top 3` | 41 k | 3,170 | 280 k | 131.4 k (98 %) | 11.2 s |
| `--scout-top 5` | 67 k | 3,326 | 293 k | 135.7 k (102 %) | 12.1 s |

Top 5 reporting *more* than the full search is the subset-search FDR effect named in the proposal: a smaller
library with only the seen proteins' decoys makes the decoy-based FDR estimate easier to pass. It has to be
checked with an entrapment test or against DIA-NN before the scout mode is trusted.

## Next steps, in order

1. ~~Read real data~~ (mzML done; Thermo `.raw` via ThermoRawFileParser/msconvert, see usage.md). Test on a
   small public DIA dataset and compare with DIA-NN using `tools/compare_with_diann.py`.
2. **Real predicted library.** Two options to decide with Alex:
   (a) import a predicted library made once by DIA-NN or AlphaPeptDeep (TSV/Parquet), no new dependency;
   (b) run AlphaPeptDeep's models (Apache-2.0) inside fastdia through ONNX Runtime, one optional dependency.
   (a) first, because it unblocks real-data tests immediately.
3. **MS1 features** (precursor XIC, isotope pattern), which also fixes most of the variant false positives.
4. **Classifier**: parallelise, then a small MLP ensemble with cross-validation as in the DIA-NN paper.
5. **Peak width calibration** (smoothing sigma, competition distance in units of peak width).
6. Quantification, MBR, protein inference + protein FDR, LFQ (steps 10-13).
7. **Speed work** on real data: profile, then the levers in [hotspots.md](hotspots.md) and the
   scout-then-expand search (uses `subset`).
