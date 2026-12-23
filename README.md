<p align="center"><img src="docs/logo.png" alt="fastdia logo" width="360"></p>

# fastdia

fastdia finds the peptides and proteins in **DIA mass-spectrometry runs**, using only a protein list (FASTA).
It is free and open, and it is written to be fast. It does the same job as the "library-free" mode of DIA-NN,
whose engine is closed.

```mermaid
flowchart LR
    A[Protein list<br/>FASTA] --> B[Predicted library<br/>made once]
    R[Raw files<br/>from the instrument] --> C[Thermo .raw<br/>or mzML]
    B --> S[fastdia search]
    C --> S
    S --> T[Report:<br/>peptides, proteins,<br/>amounts]
```

## What can I do with it?

| I want to... | Read |
|---|---|
| Install it without compiling (Windows, Mac, Linux installers; Docker/Apptainer) | [Install a ready-made download](docs/install.md) |
| Install it and analyse my first runs | [Getting started](docs/getting-started.md) |
| Use it by clicking, in the browser | [Browser interface](docs/gui.md) |
| Check the instrument with a HeLa QC run in seconds | [QC mode](docs/qc-mode.md) |
| Train the QC model on our own QC runs | [Training the QC model](docs/qc-training.md) |
| Understand what the program does, step by step | [How it works](docs/how-it-works.md) |
| Look up every command and option | [Command reference](docs/usage.md) |
| Read the code layout and plan | [Architecture](docs/architecture.md) |
| See past experiments and comparisons with DIA-NN | [Reports](docs/reports/README.md) |

## Where it stands (December 2026)

The project started from one idea: search in two steps (a small "scout" search on the best few peptides of each
gene, then an "expand" search on the proteins it found) to save time. Here is how that idea and fastdia compare
with a full DIA-NN search, on HeLa runs (250 pg, Exploris 480) with 4 CPU cores. Precursors are counted at 1 % FDR.

**Search only, library already predicted** (three runs, the same predicted library for both programs, 1 % *real*
error rate checked by entrapment):

| | Precursors found | Search time per run |
|---|---|---|
| DIA-NN 2.7, full search | 100 % | ~590 s |
| fastdia `search` | ~88 % of DIA-NN | ~185-200 s (about 3x faster) |
| fastdia `qc` (HeLa QC mode, pretrained) | 89-98 % of DIA-NN (only peptides seen before) | ~8 s |
| Two-step DIA-NN (scout then expand), top 3 / top 5 per gene | not measured with a ready library | ~1.6-2x faster than the full search (run 01) **[inferred from the stage times, not run]** |
| Hybrid: fastdia scouts, DIA-NN expands | not run yet | not run yet |

**Whole run including library prediction** (DIA-NN only, run 01, plain search at DIA-NN's reported 1 % FDR, full
UniProtKB human FASTA; [diann-scout-results.md](docs/reports/diann-scout-results.md)):

| | Precursors found | Wall time | Speed-up |
|---|---|---|---|
| DIA-NN 2.7, full search (937 s predicting + 364 s searching) | 20,194 (100 %) | 1,301 s | 1x |
| Two-step DIA-NN, top 3 per gene | 15,566 (77 %) | 452 s | 2.9x |
| Two-step DIA-NN, top 5 per gene | 18,256 (90 %) | 588 s | 2.2x |

Most of the two-step gain comes from predicting a smaller library, not from searching faster. The two tables
come from different setups, so compare rows within a table rather than across them: the two-step numbers are one
plain search counted at DIA-NN's own 1 % FDR, while the fastdia numbers come from the entrapment test and are
counted at a real 1 % (an entrapment check of the two-step search, also in the report above, found its real error
rate about as well controlled as the full search's, though with few entrapment hits). The fastdia-scout + DIA-NN-expand hybrid was proposed but has no
numbers yet.

The error rate was checked by adding a proteome that cannot be in the sample and counting how often it was
reported ("entrapment"). Details: [reports](docs/reports/README.md).

## Quick start

Ready-made installers for Windows, macOS and Linux, and a container image for clusters: [docs/install.md](docs/install.md).
From source:

```bash
conda env create -f environment.yml && conda activate fastdia          # once
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
python tools/fastdia_run.py --fasta human.fasta --run run1.mzML --diann /path/to/diann --out report.tsv
```

Step by step, with explanations: [Getting started](docs/getting-started.md).

## License and credits

fastdia is free and open source under the [MIT license](LICENSE). It is provided "as is", without warranty of any
kind, and you use it at your own risk: the authors are not responsible for how it is used or for any damage or loss
that results from using it.

fastdia is written from scratch. Some methods follow published papers (DIA-NN, AlphaDIA, Percolator and others),
and each one is cited in the code. AlphaDIA and AlphaPeptDeep (Apache-2.0) parts are credited in
[NOTICE](NOTICE). No DIA-NN code is used.
