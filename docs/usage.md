# Installing and running fastdia

> Full reference. New to fastdia? Start with [Getting started](getting-started.md); for the plain-language overview see [How it works](how-it-works.md). Every option here is also in the [browser interface](gui.md).


fastdia is one command-line program written in C++17. It needs a C++ compiler and CMake. No other
libraries are needed: the only third-party code (miniz, for compressed mzML) is included in the repository.
The helper scripts in `tools/` (library workflow, DIA-NN comparison, entrapment) are Python and need
pandas and pyarrow; `feasibility/` also needs numpy and scikit-learn. The conda environment below
installs all of it, with the same pinned versions on every system.

## 1. Set up the environment (once)

To run fastdia without building it, use a [ready-made download](install.md) (installers for Windows, macOS and
Linux, a container image for clusters, AlphaPeptDeep model included). The steps below build it from source and
set up the helper scripts.

### Option A (recommended): conda environment

[`environment.yml`](../environment.yml) pins everything the project uses: Python 3.12, pandas, pyarrow, numpy,
scikit-learn, CMake, Ninja, a C++ compiler and the OpenMP runtime. It solves on Linux, macOS (Intel and Apple
silicon, macOS 11 or newer) and Windows.

1. Install conda if you don't have it. [Miniforge](https://github.com/conda-forge/miniforge#install) is the
   smallest option and uses conda-forge by default; Anaconda, Miniconda and mamba/micromamba also work.
2. From the repository root:

   ```bash
   conda env create -f environment.yml      # creates the env "fastdia" (a few minutes, once)
   conda activate fastdia                   # in every new terminal
   python tools/check_env.py                # lists what is installed and what is missing
   ```

3. Optional, to predict libraries with AlphaPeptDeep instead of DIA-NN (section 4): a second environment,
   because AlphaPeptDeep needs older numpy and pandas than the main one.

   ```bash
   conda env create -f environment-alphapeptdeep.yml   # env "fastdia-apd", ~1.5 GB with CPU PyTorch, once
   ```

4. Optional, for Thermo `.raw` conversion on Linux or Intel macOS (adds ThermoRawFileParser and mono):

   ```bash
   conda env update -n fastdia -f environment-raw.yml
   ```

   On Windows and Apple silicon, use the ThermoRawFileParser release zip instead (section 3).

When `environment.yml` changes (after a `git pull`), update the env with
`conda env update -n fastdia -f environment.yml --prune`. To start over:
`conda env remove -n fastdia`, then create it again.

**Windows**: conda's compiler package uses Microsoft's compiler, so the
[Visual Studio 2022 Build Tools](https://visualstudio.microsoft.com/downloads/) ("Desktop development with C++")
must still be installed once. Run the commands in the "Anaconda Prompt" / "Miniforge Prompt".

If a helper script stops with `needs the Python library 'pyarrow'` (or another library), the environment is
not active: run `conda activate fastdia`.

### Option B: system tools, no conda

| System | Install |
|---|---|
| **Linux** (Ubuntu/Debian) | `sudo apt install build-essential cmake git` |
| **Linux** (Fedora/RHEL) | `sudo dnf install gcc-c++ cmake git` |
| **macOS** | `xcode-select --install`, then `brew install cmake libomp` (libomp is optional: it gives multithreading) |
| **Windows** | [Visual Studio 2022 Build Tools](https://visualstudio.microsoft.com/downloads/) with "Desktop development with C++" (includes CMake), and [Git](https://git-scm.com/download/win). Use the "Developer PowerShell for VS 2022". |

#### What the C++ build needs

That's all: a C++17 compiler, CMake and, optionally, OpenMP. The build downloads nothing and finds no
library except OpenMP, so it also works offline. The only third-party code (miniz, for zlib-compressed mzML)
is in `third_party/` and compiled with the rest.

| Requirement | Minimum | Tested in CI |
|---|---|---|
| CMake | 3.16 (3.20 for `ctest --test-dir`) | 3.16 and current |
| GCC (Linux) | 9 | 9 and the runner's default |
| Clang / Apple Clang | no minimum checked yet; any recent Xcode works | Apple Clang (current Xcode), conda clang 19; Clang 18, and Clang 19 with libc++, checked by hand |
| MSVC (Windows) | Visual Studio 2019 16.10 (`/openmp:llvm`) | current Visual Studio, conda's vs2022 |
| OpenMP | optional: without it fastdia builds and runs single-threaded | with and without |

MinGW/MSYS2 on Windows and 32-bit systems are not tested.

For the helper scripts, Python 3.8 or newer with
`pip install pandas pyarrow` (and `numpy scikit-learn` for `feasibility/`). Versions other than those in
`environment.yml` are not tested.

## 2. Build

```bash
git clone https://github.com/DeMarcoLab/fastdia.git
cd fastdia
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure     # optional: run the tests
```

`ctest --test-dir` needs CMake 3.20. With CMake 3.16 to 3.19, run the tests from inside the build folder:
`cd build`, then `ctest -C Release --output-on-failure`.

Inside the conda environment, Ninja is faster and puts the program at `build/fastdia` (`build\fastdia.exe`
on Windows) on every system:

```bash
conda activate fastdia
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

The program is `build/fastdia` (Linux/macOS) or `build\Release\fastdia.exe` (Windows).
The build log says `fastdia: OpenMP enabled` when multithreading is on.

- **macOS multithreading**: Apple's compiler has no OpenMP. `brew install libomp` is enough: the build finds
  Homebrew's libomp (or the conda environment's) on its own. If it is somewhere else, add
  `-DOpenMP_ROOT=/path/to/libomp`. Without libomp fastdia builds and runs on one core.
- **Check the build log** for `fastdia: OpenMP enabled`. `OpenMP not found, building single-threaded` means
  it works but uses one core.
- **Moving the program to another computer**: copy `fastdia` and make sure the OpenMP runtime is there too:
  `libgomp` (Linux, part of GCC's runtime, installed almost everywhere), `libomp.dylib` (macOS: `brew install
  libomp` on that computer) or `libomp140.x86_64.dll` (Windows: the latest
  [Visual C++ Redistributable](https://learn.microsoft.com/en-us/cpp/windows/latest-supported-vc-redist)).
  A binary built inside the conda environment needs that environment on the other computer as well, so
  build with the system tools (option B) for a program you want to copy. Or build with
  `-DFASTDIA_OPENMP=OFF` for a program with no runtime dependencies beyond the C++ runtime, at the cost of
  using one core.
- **Warnings as errors**: `-DFASTDIA_WERROR=ON` (CI uses it on every system).
- **AVX2 binary (x86-64 CPUs from 2013 on)**: add `-DFASTDIA_AVX2=ON`. About 5% faster, same results as the
  portable build (fused multiply-add stays off).
- **Faster binary for one machine**: add `-DFASTDIA_NATIVE=ON` (uses `-march=native`). The binary then may not
  run on other CPUs.

## 3. Prepare the input

fastdia reads **Thermo `.raw`** files directly, and **centroided mzML**.

### Thermo .raw, read directly

```bash
fastdia search --lib human.fdlib --run run1.raw --run run2.raw --out report.tsv
```

Only Thermo's own .NET library (RawFileReader) can read `.raw` files, so a small separate program, `fastdia-raw`,
reads the file and passes the spectra straight to fastdia, with no mzML file in between. It uses the same peaks and
isolation windows as ThermoRawFileParser's mzML: on a public 800 MB DIA file, all 96,288 spectra were identical.
On that file, with 4 cores, reading the `.raw` took 5 s; converting it took 111 s.

- The [release packages](install.md) and the container image include `fastdia-raw`; nothing else to install.
  `fastdia version` shows whether it was found. Thermo's license applies to it
  ([packaging/THIRD-PARTY-TERMS.txt](../packaging/THIRD-PARTY-TERMS.txt)).
- In a source checkout, build it once with the [.NET 8 SDK](https://dotnet.microsoft.com/download) or newer:
  `packaging/build-rawreader.sh build/rawreader linux-x64` (or `osx-arm64`, `osx-x64`, `win-x64`; on Windows run it
  in Git Bash, and use the folder that holds `fastdia.exe`).
- `FASTDIA_RAW_READER=/path/to/fastdia-raw` points fastdia to a copy somewhere else.

### Thermo .raw → mzML

Only needed for other programs, to keep an open copy of the data, or without `fastdia-raw`.
**Many files at once**: `tools/convert_raw.py` runs ThermoRawFileParser (Option A) on several files at the same time,
skips the ones already converted and never leaves a half-written mzML behind:

```bash
python tools/convert_raw.py --raw raw_folder/ --out-dir mzml/ --at-once 4
```

Each conversion keeps one processor core busy and used up to 1.3 GB of memory in our test (three 800 MB files at once
took as long as one).

**Option A: ThermoRawFileParser** (Linux, macOS, Windows; [releases](https://github.com/compomics/ThermoRawFileParser/releases)
or `conda env update -n fastdia -f environment-raw.yml` on Linux and Intel macOS, see section 1). Its defaults (vendor peak picking, zlib compression) are what
fastdia needs:

```bash
ThermoRawFileParser -i=run1.raw -o=mzml/ -f=2          # one file
ThermoRawFileParser -d=raw_folder/ -o=mzml/ -f=2       # a whole folder
```

Use **`-f=2` (indexed mzML)**, not `-f=1` (plain mzML): DIA-NN skips mzML without an index ("No index list offset
found") and still finishes without an error. fastdia reads both. A plain mzML can be fixed afterwards with
`python3 tools/mzml_index.py plain.mzML indexed.mzML`, and `tools/diann_scout.py` does that by itself.
Don't use `-g` (gzip) or `-p` (no peak picking).

**Option B: msconvert** (ProteoWizard; Windows, or its Docker image on Linux/macOS):

```bash
msconvert run1.raw --mzML --zlib --filter "peakPicking vendor msLevel=1-" -o mzml/
```

Don't use the `--numpress*` options (not supported). For staggered/overlapping DIA windows, add
`--filter "demultiplex optimization=overlap_only"` before peak picking.

Bruker timsTOF `.d` is not supported yet.

### FASTA

A UniProt FASTA works as is. Contaminants can be appended to the same file.

## 4. The predicted library (once per FASTA and settings)

fastdia does not predict spectra and retention times itself, and **nothing has to be trained**: it searches a
library predicted once by a pre-trained deep-learning predictor. You choose which one with `--predictor`:

| `--predictor` | What runs | Needs |
|---|---|---|
| `diann` (default) | DIA-NN digests the FASTA and predicts (`diann --fasta-search --predictor --gen-spec-lib`) | the DIA-NN binary (`--diann`) |
| `alphapeptdeep` | fastdia runs AlphaPeptDeep's released models itself: `fastdia predict-lib` digests, predicts RT and b/y fragment intensities in C++, predicts the shuffled decoys with the same model and writes the `.fdlib` in one step | nothing extra: the weights (~22 MB) are downloaded and converted once by `tools/apd_weights.py` |
| `alphapeptdeep --apd-backend python` | `fastdia digest` writes fastdia's own precursors, peptdeep (PyTorch) predicts (`tools/alphapeptdeep_library.py`), `fastdia import-lib` imports | the `fastdia-apd` environment (section 1, step 3) |

Both libraries go through the same import (decoys, top fragments) and the same search. The library depends only on
the FASTA, the digest settings and the predictor, so it is made once and reused for every run and every
experiment with that FASTA.

`tools/fastdia_run.py` handles this for you:

```bash
python3 tools/fastdia_run.py --fasta human.fasta --run mzml/run1.mzML --run mzml/run2.mzML \
    --diann /path/to/diann --scout-top 3 --threads 16 --out report.tsv
```

1. It looks for the library in the **default folder**, `~/.fastdia/libraries` (or the folder in the
   `FASTDIA_LIB_DIR` environment variable, or `--lib-dir`). Files are named
   `<fasta name>.<key>.*`, where the key changes when the FASTA content or any digest setting changes.
2. If it is not there, it asks:
   - **generate it now with DIA-NN**: runs `diann --fasta human.fasta --fasta-search --predictor --gen-spec-lib`
     with fastdia's digest settings (trypsin without cleavage before P, the chosen modifications, Met removal) and keeps the
     `.predicted.speclib`;
   - **import a library you already have**: a DIA-NN `.predicted.speclib`, a `.parquet` library, or a `.tsv`
     library. DIA-NN libraries next to the FASTA are offered in the list.
3. The library is converted once: `.speclib` → `.parquet` (by DIA-NN) → `.tsv` → `.fdlib` (fastdia's own format,
   decoys added, loads in seconds). The next run finds the `.fdlib` and starts searching immediately.
4. Then it runs `fastdia search --lib <library>.fdlib ...`.

Without a terminal (scripts, clusters), it never asks: pass `--generate` (with `--diann`, or with
`--predictor alphapeptdeep`) or `--library FILE`, else it stops with a message. `python3 tools/diann_library.py --fasta human.fasta --diann ... --generate` prepares the
library without searching.

Converting `.parquet` needs pandas and pyarrow (in the conda environment, section 1). DIA-NN is only needed to generate a library or to convert a
`.speclib`; a `.tsv` or `.parquet` library can be imported without it (but see decoys below).

### Decoys: predicted by DIA-NN (default) or mutated

By default (`--decoys predicted`) the wrapper also writes a shuffled copy of the FASTA (residues shuffled inside
each tryptic segment, K/R kept at the end, accessions prefixed `DECOY_`) and has DIA-NN predict it with the same
settings. fastdia imports that as the decoy set (`fastdia import-lib --lib targets.tsv --decoy-lib decoys.tsv`):
each decoy is paired with a target of the same composition and charge and counts under that target's proteins.
The result is `<fasta name>.<key>.pdecoy.fdlib`; the decoy table is kept as `<key>.decoys.tsv`.

Why: fastdia's own decoys (`--decoys mutated`: two residues of each target mutated, the target's predicted
intensities and RT kept) are easier to reject than real false peptides. In an entrapment test on a HeLa run they
gave a real FDR of 2.0 % (precursors) and 3.2 % (genes) at a reported 1 %; DIA-NN-predicted decoys gave 1.3 % and
1.1 %, with 14 % fewer precursors ([fastdia-id-gap.md](reports/fastdia-id-gap.md)). Cost: DIA-NN predicts twice as many
peptides once per FASTA + settings (about +20 min for Swiss-Prot on 4 cores), and the import takes twice as long.
Searches are not slower. `--decoys predicted` needs `--fasta` and `--diann`; with a ready `.fdlib` the decoys inside
it are used (`fastdia lib-info` shows which).

### Predicting with AlphaPeptDeep

```bash
conda activate fastdia
python tools/fastdia_run.py --fasta human.fasta --run mzml/run1.mzML --predictor alphapeptdeep --generate \
    --apd-instrument Exploris480 --apd-nce 28 --threads 16 --label HeLa-APD --out report.tsv
```

By default fastdia runs AlphaPeptDeep's pre-trained MS2 and RT models itself (`fastdia predict-lib`, a C++
reimplementation of their inference, `src/apd.cpp`); no PyTorch and no second environment are needed.

- The weights come from AlphaPeptDeep's GitHub release (`pretrained_models_v3.zip`, Apache-2.0). The first run
  converts them with `tools/apd_weights.py` (standard library + numpy) into
  `~/.fastdia/models/alphapeptdeep-v3.fdmodel` (or `$FASTDIA_MODEL_DIR`); `--apd-model FILE` picks another file.
- `--apd-instrument` and `--apd-nce`: the MS2 model is conditioned on instrument type and collision energy. Use the
  values of your method (Thermo writes the collision energy into the mzML: `collision energy` under each
  spectrum's precursor). AlphaPeptDeep groups instruments into QE (QE, QE+, QEHF, QEHFX, Exploris, Exploris480),
  Lumos (Lumos, Astral, Eclipse, Fusion, and any unknown name), timsTOF, SciexTOF and ThermoTOF. Defaults: Lumos, 30.
- Decoys: with `--decoys predicted` (default) the shuffled copy of the FASTA (same shuffle and seed as the DIA-NN
  route) is predicted by the same model.
- Agreement with peptdeep: RT within 1e-6 and fragment intensities within 3e-5 (scaled to the largest b/y ion) on
  thousands of random peptides; `tools/apd_check.py` (in the `fastdia-apd` environment) checks it and CI runs it.
  peptdeep also predicts Met-ox neutral-loss ions and scales everything by the largest ion including those; fastdia
  predicts b/y ions only, so a fastdia library equals the peptdeep one after step 4's rescaling.
- Speed (4 cores, AVX-512, synthetic 2,000-protein FASTA, 179k target precursors): predict-lib 97 s for the
  targets (digest, RT and MS2) against 121 s for peptdeep with 4 worker processes; the decoys take as long again.
  The matrix products use AVX-512 or AVX2+FMA when the CPU has them (picked at run time) and a portable kernel
  otherwise (NEON on Apple silicon); `FASTDIA_APD_PLAIN=1` forces the portable one.
- The time grows with the number of precursors, which predict-lib prints before it starts. Variable modifications
  multiply it: on 100 human proteins, adding Deamidated (NQ) to the defaults gave 4.6 times as many precursors and
  adding Phospho (STY) 16 times (up to 5 per peptide). Tick only what the experiment needs, or lower `--var-mods`.
- Use a reviewed (Swiss-Prot) FASTA unless you need TrEMBL: predict-lib prints a note when most proteins are
  unreviewed. A peptide shared by several proteins gets one decoy, so near-copies of a protein do not multiply them.
- Progress: predict-lib, search and qc write lines such as `progress: [12.3%] predicting spectra, ..., about 21 min
  left` to stderr, every 30 s; `FASTDIA_PROGRESS=N` (environment variable) sets the seconds between them, 0 turns
  them off. The library's `.log` file keeps one a minute.
- `fastdia predict-lib --fasta F --out-lib F.fdlib --instrument QE --nce 28 --threads N` does the same without the
  wrapper (see `fastdia help`).

**peptdeep itself (`--apd-backend python`).** The original route stays available, e.g. for GPUs or to compare:

```bash
python tools/fastdia_run.py --fasta human.fasta --run mzml/run1.mzML --predictor alphapeptdeep --apd-backend python \
    --apd-python "$(conda run -n fastdia-apd python -c 'import sys; print(sys.executable)')" \
    --apd-instrument Exploris480 --apd-nce 28 --threads 16 --generate --out report.tsv
```

- `--apd-python`: the python of the `fastdia-apd` environment (or set `FASTDIA_APD_PYTHON` once). Without it the
  workflow uses `conda run -n fastdia-apd python`.
- `--apd-device`: `cpu` (default), `gpu` (CUDA) or `mps` (Apple silicon GPU). On CPU the workflow runs
  `--threads` worker processes (AlphaPeptDeep's multiprocessing), about 1.5x faster than one process.
- The pretrained models (~30 MB) are downloaded once from the AlphaPeptDeep GitHub release into `~/peptdeep`.

Both backends store the library under the same key (predictor, instrument and NCE are part of it, next to the
DIA-NN one), so a library made by one is found by the other; `--list` shows which predictor made each library and
`fastdia lib-info` stores it as `predictor=`.

### Modifications

The defaults are Spectronaut's library-free (directDIA) defaults: **Carbamidomethyl (C)** fixed,
**Acetyl (Protein N-term)** and **Oxidation (M)** variable, at most 5 variable modifications per peptide, peptides
of 7 to 52 residues, and proteins also digested without their initiator Met. With these settings the human
proteome (20,414 reviewed proteins, charges 2-3, m/z 400-1200) gives about 2.77 million target precursors, 14%
more than the settings before 0.0.6 (7-30 residues, one Met oxidation, no Met removal: 2.42 million), so library
prediction takes about 14% longer. Libraries made with the old settings stay valid for those settings.

Every UniMod modification is available (2,855 of them, from AlphaBase's UniMod table, `third_party/alphabase/`).
`fastdia mods` lists the common ones (`fastdia mods --all` lists all), with the name to use, UniMod id, mass and
elemental composition. Names are written as Spectronaut writes them:

- a residue: `Phospho (S)`; several residues at once: `Phospho (STY)`;
- a terminus: `Acetyl (Protein N-term)`, `Acetyl (Peptide N-term)`, `Amidated (Protein C-term)`;
- a terminus restricted to one residue: `Gln->pyro-Glu (Peptide N-term Q)`.

AlphaBase's `Name@Site` form (`Phospho@S`, `Acetyl@Protein_N-term`) works too. Examples:

```
fastdia search --fasta human.fasta --variable-mods "Acetyl (Protein N-term), Oxidation (M), Phospho (STY)" --var-mods 3 ...
fastdia search --fasta human.fasta --fixed-mods "Carbamidomethyl (C), TMTpro (K), TMTpro (Peptide N-term)" ...
```

Each residue carries at most one modification. Fixed modifications are applied first; for each peptide every
combination of the variable sites up to `--var-mods` is generated (at most 4,096 per peptide). Every added
variable modification multiplies the library, so add them only when the sample needs them.

The AlphaPeptDeep predictor (`fastdia predict-lib`) encodes every modification from its chemical composition, as
peptdeep does, so it predicts any of them; `tools/apd_check.py` checks fastdia against peptdeep with acetyl,
phospho, TMTpro, SILAC labels, C-terminal amidation and pyro-Glu included. DIA-NN's predictor gets them as
`--fixed-mod`/`--var-mod` flags; DIA-NN cannot express terminal modifications restricted to one residue, so those
are left out of a DIA-NN library with a warning.

In the browser interface the two lists are tick-box dropdowns: the common modifications are listed, a search box
finds any other, and "Show all UniMod modifications" lists them all.

### Reuse a ready library: steps 1-4 skipped

The `.fdlib` is the library with steps 1-4 already done: digest, prediction, decoys and the flattened fragment
table. A search that starts from it skips all four and starts with the runs (on a 27 k-precursor test library: 0.01 s to load instead of
0.7 s to import from TSV, plus the DIA-NN prediction and conversion the first time). You can pick one directly:

```bash
# first time: make it and give it a name
python3 tools/fastdia_run.py --fasta hela.fasta --label HeLa --diann /path/to/diann --run day1.mzML
# from then on: select it by name, no FASTA or DIA-NN needed
python3 tools/fastdia_run.py --library HeLa --run day2_60min.mzML --run day2_120min.mzML
python3 tools/fastdia_run.py --list            # what is in the library folder: label, FASTA, settings, size
fastdia lib-info ~/.fastdia/libraries/hela.<key>.fdlib    # everything stored in one file
```

`--library` takes a label, a file name from `--list`, or the path of any `.fdlib` (used in place, not copied).
With the plain binary: `fastdia search --fasta hela.fasta --save-lib hela.fdlib --label HeLa --run ...` once,
then `fastdia search --lib hela.fdlib --run ...`.

- **The gradient does not matter.** Predicted retention times are relative (0 to 1 over the gradient) and each
  run is calibrated on its own in step 6, which takes well under a second. So one HeLa library serves 30, 60 and
  120 min gradients and every instrument. A new library is only needed when the FASTA, the digest settings or the
  predictor change.
- **What is stored**: each `.fdlib` records how it was made (source library or FASTA, predictor, decoy method,
  digest settings, top fragments, fastdia version, date, label). `fastdia lib-info` prints it.
- **Settings are checked**: if you pass digest options that differ from the ones stored in the library (for
  example `--min-length 8` with a library built with 7), fastdia warns that they are ignored and tells you to
  rebuild. It never re-digests silently.
- `.fdlib` files from before this change still load; they just have no stored provenance.

To use a library by hand: `fastdia import-lib --lib library.tsv --out-lib library.fdlib`, then
`fastdia search --lib library.fdlib --run ...`. fastdia reads DIA-NN's column names (`Modified.Sequence`,
`Precursor.Charge`, `RT`, `Protein.Ids`, `Product.Mz`, `Relative.Intensity`, `Fragment.Type`,
`Fragment.Series.Number`, `Fragment.Charge`) and the older DIA-NN/Spectronaut names (`ModifiedPeptide`,
`PrecursorCharge`, `Tr_recalibrated`, `ProductMz`, `LibraryIntensity`, ...). Any UniMod modification is read, in
DIA-NN (`(UniMod:35)`), Spectronaut (`[Oxidation (M)]`) or AlphaBase (`[Oxidation@M]`) notation; a modification
fastdia does not know is skipped and counted in the log.

## 5. Run a search

With the workflow script (recommended), see above. Directly:

```bash
build/fastdia search --lib ~/.fastdia/libraries/human.<key>.fdlib --run mzml/run1.mzML --out report.tsv --threads 16
build/fastdia search --fasta human.fasta --run mzml/run1.mzML      # stand-in predictor: for testing only
```

The log prints, per run, the calibration result (mass error, tolerances), the time of each step and the number of
precursors at 1 % FDR.

### Options

| Option | Default | Meaning |
|---|---|---|
| `--lib FILE` | | predicted library: `.fdlib`, or a DIA-NN-style `.tsv` (imported on the fly) |
| `--fasta FILE` | | protein database; without `--lib` the stand-in predictor is used |
| `--run FILE.mzML` | required | a run; repeat for more runs |
| `--out FILE` | `report.tsv` | precursor report (all runs in one file) |
| `--threads N` | all cores | worker threads |
| `--fdr Q` | 0.01 | precursor q-value cut-off of the report |
| `--scout-top N` | off | **scout-then-expand search**, see below |
| `--scout-q Q` | 0.05 | scout gate (precursor q-value that lets a protein into the expand search) |
| `--missed-cleavages N` | 1 | trypsin (K/R, not before P) |
| `--min-length N`, `--max-length N` | 7, 52 | peptide length (Spectronaut's default; was 7, 30 before 0.0.6) |
| `--min-charge N`, `--max-charge N` | 2, 3 | precursor charge |
| `--min-mz X`, `--max-mz X` | 400, 1200 | precursor m/z; set to your DIA isolation range |
| `--fixed-mods LIST` | `Carbamidomethyl (C)` | fixed modifications, comma separated (`none` for none); see [Modifications](#modifications) |
| `--variable-mods LIST` | `Acetyl (Protein N-term), Oxidation (M)` | variable modifications, comma separated (`none` for none) |
| `--var-mods N` | 5 | max variable modifications per peptide (0 = none) |
| `--no-met-excision` | on | also digest proteins without their initiator Met (protein N-term Met removal) |
| `--top-fragments N` | 12 | fragments per precursor |
| `--second-pass` | off | refit RT and mass on all IDs and search again (~7% more IDs, ~1.7x the time) |
| `--no-deconvolve` | on | local deconvolution of overlapping precursors |
| `--no-protein-evidence` | on | second classification with evidence from other precursors of the same protein (+6% at a real 1% FDR) |
| `--no-stage2` | on | final boosted-tree rescoring of the peaks kept to q 0.5 |
| `--no-protein-expectation` | on | intensity expected from the protein's confident peptides |
| `--no-matched-filter` | on | MS1+MS2 matched filter against the predicted spectrum |
| `--no-ladder` | on | b/y ladder continuity |
| `--no-ratio-dev` | on | MS2/MS1 ratio against the ratio expected for the peptide |
| `--no-detection-features` | on | one-scan-peak scores (AlphaDIA ideas) |
| `--no-ext-features` | on | DIA-NN 1.7.12-style extended scores in stage 2 |

The `--no-...` options turn off parts of the scoring that are on by default; what each adds is in
[scores.md](reports/scores.md). Environment variables starting with `FASTDIA_` are for experiments only.

Fixed modification: carbamidomethyl C. `fastdia help` prints the same list.

### Scout-then-expand (`--scout-top N`)

The idea in [proposal-protein-guided-search.md](reports/proposal-protein-guided-search.md):

1. **Scout**: search only the N most likely detectable proteotypic peptides of every protein (all their charge
   states and Met-ox forms, plus decoys), and calibrate on them.
2. **Expand**: search every peptide of the proteins that the scout found at 1 % FDR, with the scout's calibration.

```bash
build/fastdia search --fasta human.fasta --run run1.mzML --scout-top 3 --out report_scout3.tsv
```

N can be 1, 2, 3, 4, 5 or any number. The gate is symmetric: a protein enters the expand search when any of its scout
precursors passes `--scout-q` (default 5 %), **target or decoy**, so decoys keep mirroring false targets. With several
`--run` files, every run is scouted first and the expand library is the union of proteins seen in any run. Smaller N is faster but misses more proteins; the
[feasibility test](../feasibility/README.md) on public DIA-NN reports suggests 3 to 5. Peptides are ranked by the
same hand-made rules as that test (no missed cleavage, no Met, length near 13, ...). The log reports how many
proteins the scout found and how big the expanded search was.

### Report columns

`run`, `modified_sequence` (DIA-NN style, e.g. `M(UniMod:35)`), `stripped_sequence`, `charge`, `precursor_id`
(modified sequence + charge, same as DIA-NN's `Precursor.Id`), `mz`, `decoy`, `proteins`, `rt_pred_norm`,
`rt_obs` (minutes), `score`, `qvalue`, `quantity` (sum of the 3 largest fragment areas), `protein_group`,
`pg_qvalue`, `genes`, `gg_qvalue`.

**Protein and gene lists.** `qvalue` controls precursors only. A protein or gene list made from all precursors at
1 % is not controlled (on the HeLa entrapment test it was at 5.7 %, see [fastdia-id-gap.md](reports/fastdia-id-gap.md)).
Filter on both, as with DIA-NN's `PG.Q.Value`/`GG.Q.Value`: `qvalue <= 0.01` and `pg_qvalue <= 0.01` for protein
groups, `qvalue <= 0.01` and `gg_qvalue <= 0.01` for genes. The log prints both counts.

- `protein_group`: the library proteins of the precursor, `;`-separated (like DIA-NN's `Protein.Ids`, no parsimony).
- `genes`: their gene names. They come from the FASTA's `GN=` fields (digesting a FASTA, or `--lib ... --fasta FILE`)
  or from a DIA-NN library's `Genes` column; a protein without a known gene counts under its accession.
- `pg_qvalue`, `gg_qvalue`: picked target-decoy q-values (Savitski et al. 2015): each group is scored by its best
  precursor, only the better of the group's target and decoy is kept, and q = decoys / targets above the score.

Libraries saved before this (`.fdlib` version 2) still load; they have no gene names, so pass `--fasta` with `--lib`
or re-import them to get gene groups.

## 6. Compare with DIA-NN

`tools/compare_with_diann.py` runs fastdia and DIA-NN on the same FASTA and runs, with matched settings, and
compares the results. Python 3.8+ is enough; reading DIA-NN 2.x's `.parquet` report also needs
`pip install pandas pyarrow`.

```bash
python3 tools/compare_with_diann.py \
    --fasta human.fasta --run mzml/run1.mzML --run mzml/run2.mzML \
    --fastdia build/fastdia --diann /path/to/diann-linux \
    --threads 16 --out-dir comparison
```

- **Both tools search the same predicted library**, found or made as in section 4 (same prompts and options:
  `--library`, `--generate`, `--lib-dir`, `--yes`). DIA-NN gets the original `.predicted.speclib`/`.parquet` with
  `--lib`, fastdia gets the `.fdlib`. So the comparison measures the search engines, not the predictors.
  `--stand-in` skips the library: fastdia then uses its stand-in predictor and DIA-NN predicts its own.
- Same digest, charges, m/z range and mods in both, Trypsin rule `K*,R*,!*P`, fixed carbamidomethyl C, Met-ox, no MBR.
- `--diann-run run1.raw --diann-run run2.raw` gives DIA-NN the original Thermo files instead of the mzML (DIA-NN
  reads .raw itself). Run names must match (`run1.raw` ↔ `run1.mzML`).
- `--scout-top N` runs fastdia in scout mode.
- `--diann-report existing/report.parquet` reuses a DIA-NN result instead of running DIA-NN again;
  `--fastdia-report` does the same for fastdia.
- `--diann-extra "--mass-acc 10 --mass-acc-ms1 10"` passes extra options to DIA-NN.

Output in `--out-dir`:

| File | Contents |
|---|---|
| `summary.md` | wall time of each tool and, per run: precursors, peptides and proteins found by each tool and by both, Jaccard overlap, share of DIA-NN's precursors that fastdia also found, RT agreement and quantity correlation on shared precursors |
| `summary.tsv` | the same, one row per run |
| `precursors.tsv` | every precursor found by either tool, with both tools' q-value, RT and quantity |
| `fastdia/`, `diann/` | each tool's report and log |

Both tools use their own decoys to estimate FDR, so the overlap is the main sanity check: precursors found by
fastdia only, with RTs far from DIA-NN's, are the first place to look for false positives.

## 7. Check the FDR with entrapment

Before trusting a mode that affects FDR (for example the scout), add proteins that cannot be in the sample and count
how many are reported:

```bash
python3 tools/entrapment.py make --fasta human.fasta --out human_entrap.fasta          # + shuffled copies, r = 1
python3 tools/fastdia_run.py --fasta human_entrap.fasta --run run1.mzML --scout-top 3 --out rep.tsv --diann ...
python3 tools/entrapment.py evaluate --report rep.tsv                                  # also takes a DIA-NN report
```

`evaluate` prints the estimated false discovery proportion (Wen et al., Nat Methods 2025, combined method) and warns
when it is more than twice the reported cut-off. The entrapment FASTA gets its own predicted library.

## 8. Try it without data

```bash
build/fastdia bench --proteins 2000                    # simulate a run, search it, print timings and the real false rate
build/fastdia bench --proteins 2000 --scout-top 3      # same with scout-then-expand
build/fastdia simulate --proteins 500 --out-mzml syn.mzML --out-fasta syn.fasta   # write a synthetic mzML
```

The synthetic data come from a random proteome and fastdia's stand-in predictor, so they test the program, not its
real-world sensitivity.

## 9. Two-step search with DIA-NN as the engine

The two-step (scout-then-expand) search is a fastdia feature. `tools/diann_scout.py` runs it with **DIA-NN as the
search engine**: fastdia's tool ranks the peptides, applies the gate and the FDR rules, and DIA-NN does the two
searches, as two ordinary DIA-NN runs (no fastdia binary needed). With `--scout-engine fastdia` the fastdia
engine does the scout and DIA-NN the expand search (hybrid, below). It needs Python 3.8+, DIA-NN 1.9 or later (for `--report-decoys`; tested with
DIA-NN 2.7.0 Academia on Linux) and, for `.parquet` reports, pandas + pyarrow from `environment.yml`. DIA-NN has
no macOS build: on a Mac, run it on a Linux or Windows machine (or a Linux container).

```bash
python3 tools/diann_scout.py --diann /path/to/diann --fasta human.fasta \
    --run run1.raw --run run2.raw --scout-top 3 --threads 16 --out-dir scout_out --compare-full
```

What it does:

1. **Digest and rank** (Python, seconds): the FASTA is digested with the same rules as DIA-NN gets
   (`K*,R*,!*P`, settings from section 4) and every protein's proteotypic peptides are ranked with the same
   detectability rules as `fastdia --scout-top N`. A unit test in each language checks that both pick the same
   peptides. The unit is the **gene** by default (`--scout-by gene`: UniProt `GN=`, so isoforms and TrEMBL fragments
   of one gene share their top N, which is how DIA-NN counts proteotypic peptides); `--scout-by protein` takes the top
   N per FASTA entry, as fastdia does. With a FASTA that includes TrEMBL, per entry is a bad choice: in a test with
   the 264k-entry human UniProtKB FASTA it put 17 % of all peptides into the scout, mostly from fragments, and
   DIA-NN's mass-accuracy optimisation on that scout failed (1.8 ppm chosen instead of 5, 117 IDs). `--scores file.tsv` (peptide, score) replaces the rules with any ranking, for example a model trained on
   your own past runs (see the [feasibility test](../feasibility/README.md)).
2. **Stage 1, scout**: DIA-NN predicts a library for the top N peptides per gene (`stage1/scout_peptides.txt`)
   and searches all runs with it, with `--qvalue` = `--scout-q` (default 0.05) and `--report-decoys`. Prediction and
   search are separate DIA-NN calls, as DIA-NN 2.x requires.
3. **Gate**: a protein is "seen" when any of its proteotypic precursors passes `--scout-q` in any run, **target or
   decoy**. The tool stops if the report has no decoys or their protein IDs do not match the FASTA,
   because then the gate would not be symmetric.
4. **Stage 2, expand**: DIA-NN predicts and searches every peptide of the seen genes (`stage2/expand_peptides.txt`) at `--fdr`
   (default 0.01). By default it reuses the MS2/MS1 mass accuracies and scan window that DIA-NN reported at the end of
   stage 1 (`--mass-acc`, `--mass-acc-ms1`, `--window`), so it skips that optimisation;
   `--no-reuse-calibration` turns this off.
5. **Result: `<out-dir>/report.parquet`**, DIA-NN's stage-2 report plus a `Scout.Q.Value` column: for precursors of
   scout peptides the larger of their stage-1 and stage-2 q-values, for the others stage 2's. **Filter precursors on
   `Scout.Q.Value`**, not `Q.Value`: stage 2 searches the scout peptides again among mostly present proteins and in
   an entrapment test promoted false scout hits (see [diann-scout-results.md](reports/diann-scout-results.md)).
   `tools/entrapment.py evaluate` uses the column when it is there.
6. `--compare-full` also runs the normal full search with the same settings and reports time and IDs of both.

How DIA-NN is limited to a peptide subset (`--via`):

| `--via` | How | When |
|---|---|---|
| `fasta-filter` (default) | DIA-NN's own `--fasta-filter peptides.txt`: DIA-NN digests the **full** FASTA and keeps only the listed peptides. Protein annotation, proteotypicity, decoys and protein inference are exactly DIA-NN's, as in a normal library-free run. DIA-NN predicts spectra only for the kept peptides, in each stage. | First choice: closest to a normal DIA-NN run, no library editing. |
| `library` | The full predicted library (made once per FASTA + settings in `~/.fastdia/libraries`, section 4; `--generate` to make it, `--library FILE` to use one) is filtered to the subset, keeping column types and fragment order as the DIA-NN README requires, and given with `--lib`. | Same FASTA searched again and again: no prediction per stage. |

A FASTA made of the peptides themselves is deliberately not used: DIA-NN would treat every entry as a protein, which
changes protein annotation, proteotypicity and protein-level FDR, and digesting joined peptides creates
false junction peptides.

Plain (non-indexed) mzML files are silently skipped by DIA-NN ("No index list offset found"). The tool checks every
`.mzML` run and, if needed, writes an indexed copy to `<out-dir>/mzml_indexed/` (same file name) and searches that.
`python3 tools/mzml_index.py plain.mzML indexed.mzML` does the same on its own, and `--check` only reports.

**Hybrid: fastdia scouts, DIA-NN expands** (`--scout-engine fastdia --fastdia build/fastdia`, needs `--via library`).
Stage 1 is done by fastdia: the same scout peptides are cut from the fastdia library of the same FASTA and settings
(`fastdia subset-lib`, keeping their predicted decoys; `--fdlib` to give another one) and searched with
`fastdia search --fdr <scout-q>` (`--fastdia-extra` passes more options). Its targets and decoys go through the same
gate, and DIA-NN searches the expand library as above. DIA-NN optimises its own mass accuracy in stage 2, since
fastdia's calibration is not passed on. `Scout.Q.Value` then takes fastdia's stage-1 q-value for scout precursors.
On one HeLa run it was the fastest mode (3.3x DIA-NN's full search with top 3) but kept fewer IDs than the DIA-NN
two-step ([results](reports/diann-scout-results.md#ready-library-two-step-and-hybrid-2026-12-21)).

Other options: `--expand-extra "--reanalyse"` (MBR, stage 2 and the full search only), `--diann-extra "..."` (every
search), `--dry-run` (write the scout list and print the stage-1 command, run nothing), and the digest options of
section 4.

Output in `--out-dir`: `stage1/`, `stage2/` (peptide lists, filtered libraries with `--via library`, DIA-NN
report and log), `full/` with `--compare-full`, `summary.md` and `summary.tsv` (search-space sizes, proteins seen by
target and only by decoy, time per stage, IDs, speed-up).

With an entrapment FASTA, `summary.md` gives the entrapment share of what stage 2 searched: use it as `--ratio`,
because the gate keeps only a few entrapment proteins, so r = 1 would understate the error. (A finer split, scout
peptides with r of the scout and new peptides with r of the rest, is in the results page.)

**FDR: not trusted yet.** Stage 2 searches a subset chosen from the same data, so its q-values can be optimistic
(proposal, risks 1 to 4: subset-search inflation, data used twice, protein-level FDR). Run the entrapment check of
section 7 on it before using the results:

```bash
python3 tools/entrapment.py make --fasta human.fasta --out human_entrap.fasta
python3 tools/diann_scout.py --diann /path/to/diann --fasta human_entrap.fasta --run run1.raw --scout-top 3 \
    --out-dir entrap_scout --compare-full
python3 tools/entrapment.py evaluate --report entrap_scout/report.parquet --ratio R   # R from summary.md
python3 tools/entrapment.py evaluate --report entrap_scout/full/report.parquet     # the normal search, for reference
```

Tests: `python3 tools/diann_scout.py --self-test` drives a fake DIA-NN through both `--via` modes (symmetric gate,
expand set, calibration reuse, library filtering, gene grouping) and runs in CI. Checked on a real DIA-NN 2.7.0:
`--fasta-filter` keeps exactly the listed peptides, decoy rows carry `Protein.Ids` (so the symmetric gate works),
and the log lines `Optimised mass accuracy`, `Recommended MS1 mass accuracy setting` and `Scan window radius set to`
are read for stage 2. Results so far: [docs/reports/diann-scout-results.md](reports/diann-scout-results.md).

## 10. HeLa QC mode (`fastdia qc`)

Plain-language guide: [qc-mode.md](qc-mode.md). Training: [qc-training.md](qc-training.md).

For instrument QC with a known digest (HeLa): a fully analysed run in seconds, with a QC verdict. Instead of
the whole predicted library and classifiers trained on each run, `fastdia qc` searches a fixed **panel** of
precursors seen in most earlier QC runs and scores them with a **frozen network** trained on those runs. This is
the one place fastdia uses a model trained by us; the normal `search` is unchanged. Design
and open risks: [proposal-pretrained-hela-model.md](reports/proposal-pretrained-hela-model.md).

**Once, from earlier QC runs** (say 30-500 runs of one instrument, with DIA-NN and/or Spectronaut reports).
`tools/qc/train_pipeline.py` runs all of this from one config file, on a workstation or a Slurm cluster, and
resumes after interruptions: step-by-step instructions in [qc-training.md](qc-training.md). The steps it runs:

```bash
# 1. the panel: precursors at 1% in >= 50% of the runs, with their median iRT
python tools/qc/build_panel.py --reports diann/*.parquet --min-frac 0.5 --out panel.tsv
# 2. the panel library: those precursors and their decoys from the normal library, empirical RT
fastdia subset-lib --lib ~/.fastdia/libraries/human.fdlib --keep panel.tsv --out-lib hela_panel.fdlib --label HeLa-QC
# 3. training data: fastdia's candidates of each run (no --model = per-run classifiers), labelled by the reports
fastdia qc --lib hela_panel.fdlib --run RUN.mzML --dump-features train/RUN.features.tsv
python tools/qc/make_training_set.py --features train/RUN.features.tsv \
    --labels diann/report.parquet spectronaut/RUN_Report.tsv --mode consensus --out train/RUN.npz
# 4. train, holding out whole runs (e.g. another month or the Astral runs), and write the model
python tools/qc/train_qc_model.py --data train/*.npz --test-frac 0.2 --label "HeLa-QC Exploris 250pg" --out hela_qc.fdqc
# 5. reference: QC metrics of runs you consider good, and the entrapment result
for f in good/*.mzML; do fastdia qc --lib hela_panel.fdlib --model hela_qc.fdqc --run "$f" --out good/qc.tsv; done
                                                                                  # writes good/<run>.qc.json
python tools/qc/add_reference.py --model hela_qc.fdqc --qc-json good/*.qc.json \
    --set entrapment="real FDR x% at 1%, Arabidopsis, n runs"
```

**Every QC run:**

```bash
fastdia qc --lib hela_panel.fdlib --model hela_qc.fdqc --run QC_2026-12-21.mzML --out qc_report.tsv
```

It writes the usual precursor report and `QC_2026-12-21.qc.json` (or `--qc-json FILE`): `metrics` (precursors,
peptides, protein_groups and genes at 1 %, panel_fraction, MS2/MS1 mass error median and MAD and the calibrated
tolerances, RT error and the RT at 10/50/90 % of the library scale, median FWHM in cycles and seconds, cycle time,
quantity, MS1/MS2 TIC, spectra counts, acquisition length, windows), `reference` with z-scores against the
model's training runs, `flags` for |z| > 3, `status` (`ok`, `check`, or `no reference`) and `timing_s`.

Labels (step 3): a positive is a target precursor reported by the label tools (all of them with `--mode
consensus`) at the candidate closest to its reported RT; negatives are all decoy candidates and wrong peaks of
labelled precursors; other target candidates are left out, because the tools may have missed real peptides. The
network never sees which precursor a candidate is, only its signal, so decoys stay comparable to targets and
the q-values keep their meaning; the entrapment check (step 5) is what shows that. A model can only use the
features fastdia computes before any classification (no protein-evidence or ratio-vs-expected scores); `fastdia
qc` refuses a model that asks for others. On simulated runs (`python tools/qc/test_qc_workflow.py
build/fastdia`, run in CI) the frozen model gives the same IDs as the per-run classifiers.

## Current limitations

- Predictions come from DIA-NN's library; fastdia's own `--fasta` mode uses a rule-based stand-in and is for
  testing only. The import is tested with simulated data and a fake DIA-NN (`tools/test_workflow.py`), not yet with
  a real DIA-NN binary: the first real run should check the import log (columns used, precursors skipped).
- No MBR and no cross-run normalisation yet. Protein inference is the simple shared-protein grouping of the picked
  protein FDR (docs/usage.md, report columns).
- Input: Thermo .raw and centroided mzML only (no Bruker .d, Sciex .wiff); the whole run is read into memory.
