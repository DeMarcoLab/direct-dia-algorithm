# Installing and running fastdia

fastdia is one command-line program written in C++17. It needs a C++ compiler and CMake. No other
libraries are needed: the only third-party code (miniz, for compressed mzML) is included in the repository.

## 1. Install the build tools (once)

| System | Install |
|---|---|
| **Linux** (Ubuntu/Debian) | `sudo apt install build-essential cmake git` |
| **Linux** (Fedora/RHEL) | `sudo dnf install gcc-c++ cmake git` |
| **macOS** | `xcode-select --install`, then `brew install cmake libomp` (libomp is optional: it gives multithreading) |
| **Windows** | [Visual Studio 2022 Build Tools](https://visualstudio.microsoft.com/downloads/) with "Desktop development with C++" (includes CMake), and [Git](https://git-scm.com/download/win). Use the "Developer PowerShell for VS 2022". |

CMake 3.16 or newer is needed (`cmake --version`).

## 2. Build

```bash
git clone https://github.com/DeMarcoLab/direct-dia-algorithm.git
cd direct-dia-algorithm
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure     # optional: run the tests
```

The program is `build/fastdia` (Linux/macOS) or `build\Release\fastdia.exe` (Windows).
The build log says `fastdia: OpenMP enabled` when multithreading is on.

- **macOS multithreading**: Apple's compiler has no OpenMP, so without libomp fastdia runs on one core.
  After `brew install libomp`, configure with
  `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOpenMP_ROOT=$(brew --prefix libomp)`.
- **Faster binary for one machine**: add `-DFASTDIA_NATIVE=ON` (uses `-march=native`). The binary then may not
  run on other CPUs.

## 3. Prepare the input

fastdia reads **centroided mzML**. It does not read Thermo `.raw` directly yet.

### Thermo .raw → mzML

**Option A: ThermoRawFileParser** (Linux, macOS, Windows; [releases](https://github.com/compomics/ThermoRawFileParser/releases)
or `conda install -c bioconda thermorawfileparser`). Its defaults (vendor peak picking, zlib compression) are what
fastdia needs:

```bash
ThermoRawFileParser -i=run1.raw -o=mzml/ -f=1          # one file
ThermoRawFileParser -d=raw_folder/ -o=mzml/ -f=1       # a whole folder
```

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

## 4. Run a search

```bash
build/fastdia search --fasta human.fasta --run mzml/run1.mzML --run mzml/run2.mzML --out report.tsv --threads 16
```

The log prints, per run, the calibration result (mass error, tolerances), the time of each step and the number of
precursors at 1 % FDR.

### Options

| Option | Default | Meaning |
|---|---|---|
| `--fasta FILE` | required | protein database |
| `--run FILE.mzML` | required | a run; repeat for more runs |
| `--out FILE` | `report.tsv` | precursor report (all runs in one file) |
| `--threads N` | all cores | worker threads |
| `--fdr Q` | 0.01 | precursor q-value cut-off of the report |
| `--scout-top N` | off | **scout-then-expand search**, see below |
| `--missed-cleavages N` | 1 | trypsin (K/R, not before P) |
| `--min-length N`, `--max-length N` | 7, 30 | peptide length |
| `--min-charge N`, `--max-charge N` | 2, 3 | precursor charge |
| `--min-mz X`, `--max-mz X` | 400, 1200 | precursor m/z; set to your DIA isolation range |
| `--var-mods N` | 1 | max oxidised Met per peptide (0 = no variable mods) |
| `--top-fragments N` | 12 | fragments per precursor |

Fixed modification: carbamidomethyl C. `fastdia help` prints the same list.

### Scout-then-expand (`--scout-top N`)

The idea in [proposal-protein-guided-search.md](proposal-protein-guided-search.md):

1. **Scout**: search only the N most likely detectable proteotypic peptides of every protein (all their charge
   states and Met-ox forms, plus decoys), and calibrate on them.
2. **Expand**: search every peptide of the proteins that the scout found at 1 % FDR, with the scout's calibration.

```bash
build/fastdia search --fasta human.fasta --run run1.mzML --scout-top 3 --out report_scout3.tsv
```

N can be 1, 2, 3, 4, 5 or any number. Smaller N is faster but misses more proteins; the
[feasibility test](../feasibility/README.md) on public DIA-NN reports suggests 3 to 5. Peptides are ranked by the
same hand-made rules as that test (no missed cleavage, no Met, length near 13, ...). The log reports how many
proteins the scout found and how big the expanded search was.

### Report columns

`run`, `modified_sequence` (DIA-NN style, e.g. `M(UniMod:35)`), `stripped_sequence`, `charge`, `precursor_id`
(modified sequence + charge, same as DIA-NN's `Precursor.Id`), `mz`, `decoy`, `proteins`, `rt_pred_norm`,
`rt_obs` (minutes), `score`, `qvalue`, `quantity` (sum of the 3 largest fragment areas).

## 5. Compare with DIA-NN

`tools/compare_with_diann.py` runs fastdia and DIA-NN on the same FASTA and runs, with matched settings, and
compares the results. Python 3.8+ is enough; reading DIA-NN 2.x's `.parquet` report also needs
`pip install pandas pyarrow`.

```bash
python3 tools/compare_with_diann.py \
    --fasta human.fasta --run mzml/run1.mzML --run mzml/run2.mzML \
    --fastdia build/fastdia --diann /path/to/diann-linux \
    --threads 16 --out-dir comparison
```

- DIA-NN is run library-free (`--fasta-search --predictor`) with the same digest, charges, m/z range and mods as
  fastdia, Trypsin rule `K*,R*,!*P`, fixed carbamidomethyl C, Met-ox, and no MBR.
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

## 6. Try it without data

```bash
build/fastdia bench --proteins 2000                    # simulate a run, search it, print timings
build/fastdia bench --proteins 2000 --scout-top 3      # same with scout-then-expand
build/fastdia simulate --proteins 500 --out-mzml syn.mzML --out-fasta syn.fasta   # write a synthetic mzML
```

The synthetic data come from a random proteome and fastdia's stand-in predictor, so they test the program, not its
real-world sensitivity.

## Current limitations

- **The predictor is a stand-in** (rule-based RT and fragment intensities). On real data fastdia will find far fewer
  precursors than DIA-NN until a real predicted library is used. This is the next item in
  [architecture.md](architecture.md).
- No MS1 scoring, no MBR, no protein inference or protein FDR, no cross-run normalisation yet.
- Input: centroided mzML only (no Thermo .raw, Bruker .d, Sciex .wiff); the whole mzML is read into memory.
