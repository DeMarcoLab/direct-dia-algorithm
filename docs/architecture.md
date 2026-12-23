# Architecture

For developers. The algorithm is described in [How it works](how-it-works.md).

## Principles

- **One C++17 binary**, built with CMake, that needs no third-party library. miniz (zlib) is included in `third_party/`.
- **Portable:** Linux, macOS and Windows with a stock compiler. OpenMP is optional; without it fastdia is single-threaded.
- **Deterministic:** own random numbers, and results that do not depend on the number of threads.
- **Flat arrays between steps** (`Library`, `RawRun`, `DiaRun`, `Queries`, `Candidates`, `Scores`), so each kernel can be
  optimised on its own.
- **Python only around the search** (`tools/`): preparing libraries, comparing results, the browser interface.
- **Thermo `.raw`** goes through a separate .NET program, so the binary itself stays free of .NET.

## Code layout

| Part | Files |
|---|---|
| Command line | `app/main.cpp` |
| FASTA, digest, decoys, flattening | `src/library.cpp`, `src/mods.cpp` (UniMod table: `src/mod_table.inc`) |
| Library files and import | `src/library_io.cpp` |
| AlphaPeptDeep inference | `src/apd.cpp`; weights converted by `tools/apd_weights.py` |
| Reading runs | `src/mzml.cpp`, `src/thermo_raw.cpp` with `rawreader/` (.NET), `src/run.cpp`; `.raw` to mzML: `src/convert.cpp` |
| Peak index | `src/run_index.cpp` |
| Calibration and the search pipeline | `src/pipeline.cpp` |
| Candidate peaks | `src/selection.cpp` |
| Scores | `src/scoring.cpp`, `src/detection.cpp` (sparse peaks), `src/ext_features.cpp` (step 9.5) |
| Classifiers, q-values | `src/fdr.cpp`, `src/gbt.cpp` |
| Protein and gene FDR | `src/protein_fdr.cpp` |
| Scout-then-expand | `src/scout.cpp` |
| HeLa QC mode | `src/qc.cpp`, `src/qc_model.cpp`, `src/qc_train.cpp`, `tools/qc/train_qc.py` |
| Log and progress | `src/progress.cpp` |
| Developer switches and dumps | `src/experiments.cpp` |
| Synthetic data for tests | `src/synthetic.cpp` |
| Browser interface | `tools/gui.py`, `tools/gui_plots.py` |
| Packages | `packaging/`, `Dockerfile`, `.github/workflows/release.yml` |

## Tests

```bash
ctest --test-dir build --output-on-failure             # unit and end-to-end tests on synthetic data
python tools/test_workflow.py build/fastdia            # library workflow with a stand-in for DIA-NN
python tools/test_gui.py --fastdia build/fastdia       # browser interface
python tools/diann_scout.py --self-test                # DIA-NN scout workflow
python tools/qc/test_train_qc.py build/fastdia         # QC mode: FASTA to a trained model, and its use
```

`tools/apd_check.py` compares fastdia's predictions with peptdeep. CI (`.github/workflows/build.yml`) builds with
warnings as errors on Linux, macOS and Windows, with the oldest supported toolchain (GCC 9, CMake 3.16), without OpenMP,
and in the conda environments. Changes to scoring or FDR also need an
[entrapment check](usage.md#7-check-the-fdr-with-entrapment) on real data, because synthetic data comes from fastdia's own
simple predictor and says nothing about real error rates.

`fastdia bench --proteins 2000` times every step on a synthetic run.

## Developer switches

Environment variables for experiments; not a stable interface.

| Variable | Effect |
|---|---|
| `FASTDIA_TIMING=1` | print the time of the inner steps |
| `FASTDIA_DUMP_FEATURES=file.tsv` | write every candidate with its scores and q-value |
| `FASTDIA_DUMP_TRACE=file.tsv` | write the step at which each precursor drops out |
| `FASTDIA_SCORE_CACHE=prefix` | save and reuse candidates and scores; delete the files after changing selection or scoring |
| `FASTDIA_NN_SEED=N` | random seed of the networks; compare settings over several seeds, which differ by about 3 % |
| `FASTDIA_NN_DROP=prefix,...` | leave scores out of the networks (replaces the default exclusions) |
| `FASTDIA_APD_PLAIN=1` | use the portable prediction kernel |

The complete list is in `src/pipeline.cpp`, `src/fdr.cpp` and `src/experiments.cpp`.

## Making a release

1. Set the version in `CMakeLists.txt` (`project(fastdia VERSION X.Y.Z ...)`) and merge it into main.
2. On GitHub's Releases page choose **Draft a new release**, create the tag `vX.Y.Z` on main and publish it. Do not reuse
   a draft saved before the version change: it keeps the older commit, and the build stops because the tag does not
   match the version. Pushing the tag with git also works and creates a draft release.
3. The `release` workflow builds and tests all packages, installs each installer once on a clean machine, attaches
   the files to the release (about 25 minutes) and pushes the container image `ghcr.io/demarcolab/fastdia:X.Y.Z`.
4. Update the version, links and sizes in [install.md](install.md).

If the workflow fails part-way, run it again from the Actions tab (**Run workflow** on main, with the tag). Without a tag it
builds and tests the packages of any branch without releasing them.

Linux and Windows binaries are static (`-DFASTDIA_STATIC=ON`, MinGW-w64 on Windows). macOS uses Homebrew's static
`libomp.a` and joins both architectures into one universal binary.
