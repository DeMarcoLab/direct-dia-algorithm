# Browser interface

Use fastdia by clicking instead of typing commands. Every command and every option has a form; the page shows
the exact command it runs (click "Show the command that will run" under the form; hidden by default), so you can also copy it into a terminal later.

```mermaid
flowchart LR
    A[Type once:<br/>python tools/gui.py] --> B[Your browser opens<br/>the fastdia page]
    B --> C[Pick a task on the left]
    C --> D[Fill in the form<br/>Browse... picks files]
    D --> E[Press Run]
    E --> F[Watch progress live]
    F --> G[Plots and statistics<br/>for every run]
```

## Start it

In a terminal, in the fastdia folder (after [Getting started](getting-started.md), steps 1 and 2):

```bash
conda activate fastdia
python tools/gui.py
```

Your browser opens the page. Keep the terminal window open while you use it; close it, press Ctrl+C or click
**Quit fastdia** in the left menu to stop. The installed packages start it with `--quiet` instead: no terminal
window, messages in `~/.fastdia/gui.log`, and it stops by itself a few minutes after the last tab is closed.
If the browser does not open, copy the link the terminal prints (it starts with `http://127.0.0.1`).

## What is on the page

| Left menu | What it does |
|---|---|
| **Analyse runs** | Find peptides and proteins in your runs (makes the library the first time) |
| **HeLa QC check** | Check the instrument in seconds, with a clear "looks normal" or "check" verdict |
| **Make a library** | Predict the library for a FASTA once, with DIA-NN or AlphaPeptDeep |
| **Train the QC model** | Make the QC model from many runs: proteome and entrapment proteome from a file or UniProt, library, training; with an editor for the config file |
| **Convert .raw to mzML** | Make mzML files from Thermo `.raw` files, several at once (fastdia itself does not need them) |
| **Check the error rate** | Entrapment test |
| **Compare with DIA-NN** | Run both and compare |
| **Plots and statistics** | Plots for any report, DIA-NN comparison, QC report or folder of QC reports |
| **About and licenses** | Version, how `.raw` files are read, third-party terms |
| **All commands** | Every fastdia command and helper script, with all their options |

While a job runs, a bar above the messages shows what fastdia is doing, how far it is and about how long is left:
for the library prediction by peptides done, for a search by runs done ("run 3 of 130"). Steps whose length is not
known show a moving bar instead.

The most used options are shown first; the rest are under **More options**. Your last entries are remembered.

Modifications are picked from two tick-box dropdowns, **Fixed modifications** and **Variable modifications**.
They start at Spectronaut's defaults (Carbamidomethyl (C) fixed; Acetyl (Protein N-term) and Oxidation (M)
variable). The list shows the common modifications; type in the search box to find any other, or tick
"Show all UniMod modifications". **Default** restores Spectronaut's defaults, **Clear** removes all.

![HeLa QC check in the browser](gui-qc.png)

## FASTA from UniProt

Every **FASTA** box takes a file or a UniProt proteome ID or name: `human` (UP000005640), `mouse`, `yeast`,
`arabidopsis`, or any ID such as `UP000006548`. It is downloaded once (reviewed Swiss-Prot entries) into
`~/.fastdia/fasta` and reused.

## Giving runs

In any **Runs** box you can mix, one per line:

- single files: `D:/data/HeLa_01.mzML`
- folders: `D:/data/2026-12-20` takes every `.mzML` and `.raw` file in it (**Add folder…**)
- wildcards: `D:/data/*_250pg_*.mzML`

**Thermo .raw files** sets what happens with `.raw` files:

- **read directly** (the default for searches and the QC check): no mzML file is made. Needs the `fastdia-raw` helper,
  which the installed packages include; without it the files are converted.
- **convert to mzML first**: the `.mzML` is saved next to the `.raw` file and reused. **Files at once** sets how many are
  converted at the same time. **Compare with DIA-NN** starts with this, so both programs read the same file, and the
  QC training always uses it.

A folder or wildcard that holds both `x.raw` and `x.mzML` uses the `.mzML`. To only convert, use
**Convert .raw to mzML** in the left menu. Conversion uses
[ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser), also in the packages (source checkout:
`conda install -c bioconda thermorawfileparser`).

## Plots and statistics

When a search or QC check finishes, its plots appear under the progress log. The **Plots and statistics** page
opens them for any earlier file too.

| Section | Plots |
|---|---|
| Statistics per run | one table: precursors, peptides, protein groups, genes, quantity, RT range, charge, length, missed cleavages, score (+ mass error, peak width, cycle time, signal when the QC report is next to it) |
| Identifications | precursors, peptides, protein groups and genes per run; precursors vs q-value cut-off |
| Error rate | target and decoy scores; real error rate vs reported q-value (entrapment searches) |
| Chromatography | library vs observed retention time; when peptides elute |
| Quantities | quantity distribution; median quantity per run |
| Peptides | charge, length, missed cleavages, m/z, peptides per protein |
| Across runs | in how many runs each precursor is found; CV between runs; run vs run; correlation between all runs |
| QC | distance of each QC metric from the usual values; QC history over time (folder of QC reports) |
| fastdia vs DIA-NN | found by each tool; RT and quantity agreement |

**Show** switches between all runs and one run. Hover over a plot to read values. Under each plot: **Data**
shows the numbers, **TSV**, **SVG** and **PNG** save them.

![Plots and statistics](gui-plots.png)

## Good to know

- **Work folder** (top of the page): where commands run and where files with a short name, like `report.tsv`,
  are written. Change it with the `…` button, then **Save**.
- It runs on your computer only. Other computers and other web pages cannot use it (it listens only to this
  computer and needs the secret link it opens).
- If a program asks a question while it runs, type the answer in the box above the progress log.
- On a cluster or another computer: `python tools/gui.py --no-browser --port 8765`, then connect with
  `ssh -L 8765:127.0.0.1:8765 user@server` and open the printed link on your own computer.
