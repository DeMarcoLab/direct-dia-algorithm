# Getting started

This guide takes you from nothing to a results table. You type the commands in a terminal (on Windows: the
"Miniforge Prompt"). Each step only has to be done once, except step 4.

```mermaid
flowchart TD
    S1[1. Install the tools<br/>once] --> S2[2. Build fastdia<br/>once]
    S2 --> S3[3. Raw files<br/>Thermo .raw or mzML]
    S3 --> S4[4. Search<br/>the library is made the first time]
    S4 --> S5[5. Open the report]
```

## 1. Install the tools

> Only want to run searches? The [ready-made downloads](install.md) install fastdia with a double click,
> with the AlphaPeptDeep predictor included, and skip steps 1 and 2. This guide also sets up the helper scripts,
> the browser interface and the DIA-NN route.

1. Install **Miniforge** (a small, free Python installer): https://github.com/conda-forge/miniforge#install
2. On Windows only: install the free **Visual Studio Build Tools** and tick "Desktop development with C++".
3. Download fastdia (green "Code" button on GitHub, then "Download ZIP", or `git clone`). Open a terminal in its
   folder and type:

```bash
conda env create -f environment.yml
conda activate fastdia
```

The first line takes a few minutes. You need the second line every time you open a new terminal.

## 2. Build fastdia

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

This creates the program `build/fastdia` (on Windows `build\Release\fastdia.exe` or `build\fastdia.exe`). To test it:
`build/fastdia help`.

## 3. Raw files

The [installed packages](install.md) read Thermo `.raw` files directly: use them as they are. A fastdia you built
yourself needs one extra helper for that
([how to build it](usage.md#thermo-raw-read-directly)), or mzML files, made with
[ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser/releases), several at once:

```bash
python tools/convert_raw.py --raw raw_folder/ --out-dir mzml/
```

Other instruments and options: [command reference, section 3](usage.md#3-prepare-the-input).

## 4. Search

You need the protein list (FASTA, for example from UniProt) and the DIA-NN program, which fastdia uses only once,
to predict how each peptide looks in the instrument (the "library").

```bash
python tools/fastdia_run.py --fasta human.fasta --diann /path/to/diann \
    --run mzml/run1.mzML --run mzml/run2.mzML --out report.tsv
```

```mermaid
flowchart LR
    F[FASTA] --> L{Library for this<br/>FASTA already made?}
    L -- no --> P[DIA-NN predicts it<br/>about 20-40 min, once]
    P --> K[(Saved in<br/>~/.fastdia/libraries)]
    L -- yes --> K
    K --> S[fastdia searches<br/>each run, a few minutes]
    S --> R[report.tsv]
```

The library is saved, so the next search with the same FASTA starts right away. To predict the library without
DIA-NN, add `--predictor alphapeptdeep` ([command reference, section 4](usage.md#4-the-predicted-library-once-per-fasta-and-settings)).

**Prefer clicking to typing?** `python tools/gui.py` opens a page in your browser with a form for every
command and option: [Browser interface](gui.md).

## 5. Open the report

`report.tsv` opens in Excel. Each row is one peptide (with its charge) found in one run. The main columns are:

| Column | Meaning |
|---|---|
| `run` | which file |
| `stripped_sequence`, `charge` | the peptide |
| `qvalue` | the chance that this peptide is a false hit; the report keeps rows with 1 % or less |
| `quantity` | how much of it there was (for comparing runs) |
| `protein_group`, `genes` | the protein(s) and gene(s) it comes from |
| `pg_qvalue`, `gg_qvalue` | the same error measure for the protein and gene |

To count proteins, keep rows with both `qvalue` and `pg_qvalue` at 0.01 or lower. All columns:
[command reference, report columns](usage.md#report-columns).

## If something goes wrong

- `needs the Python library ...`: type `conda activate fastdia` and try again.
- `python tools/check_env.py` lists what is installed and what is missing.
- Everything else: [command reference](usage.md).
