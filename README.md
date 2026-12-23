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

fastdia offers two ways to speed up a search: its own engine (`fastdia search`), and a **two-step search**
(a small "scout" search on the best few peptides of each gene, then an "expand" search on only the proteins it
found). The two-step search is a fastdia feature: fastdia ranks the scout peptides and applies the scout gate and
FDR rules, and the searching can be done by fastdia's engine (`--scout-top N`), by DIA-NN
(`tools/diann_scout.py`, DIA-NN does both steps) or by both (hybrid: fastdia scouts, DIA-NN expands).

**Search only, library already predicted** (HeLa 250 pg run 01, Exploris 480; 4 CPU cores, 15 GB RAM; one library
for every row: human Swiss-Prot + Arabidopsis entrapment, predicted once by DIA-NN 2.7; 2026-12-21,
[details](docs/reports/diann-scout-results.md#ready-library-two-step-and-hybrid-2026-12-21)):

| | Search time | Speed-up | Precursors at DIA-NN 1 % | Precursors at a *real* 1 % | Genes at 1 % | Real FDR at 1 % |
|---|---|---|---|---|---|---|
| DIA-NN 2.7, full search | 798 s | 1x | 19,842 (100 %) | 22,295 (100 %) | 3,708 (100 %) | 0.44 % |
| fastdia `search` | 305 s | 2.6x | 16,906 (85 %) | 18,693 (84 %) | 3,477 (94 %) | 0.53 % |
| fastdia two-step with DIA-NN, top 3 per gene | 357 s | 2.2x | 14,510 (73 %) | 15,390 (69 %) | 2,380 (64 %) | 0.61 % |
| fastdia two-step with DIA-NN, top 5 per gene | 392 s | 2.0x | 17,240 (87 %) | 18,672 (84 %) | 2,981 (80 %) | 0.54 % |
| fastdia two-step hybrid (fastdia scouts, DIA-NN expands), top 3 | 243 s | 3.3x | 13,442 (68 %) | 13,774 (62 %) | 2,102 (57 %) | 0.73 % |
| fastdia two-step hybrid, top 5 | 280 s | 2.9x | 16,362 (82 %) | 16,698 (75 %) | 2,709 (73 %) | 0.83 % |
| fastdia `qc` (HeLa QC mode, pretrained; earlier test) | ~8 s | | | 89-98 % of DIA-NN (only peptides seen before) | | |

Times are the mean of two runs (the two-step times include ranking and library filtering). On this run fastdia
alone gives the best trade-off: as many precursors at a real 1 % as the DIA-NN two-step top 5, 1.3x faster, and
far more genes, because the scout misses proteins whose best peptides are weak. The hybrid is the fastest, but
loses the most. Every mode keeps its real error rate below 1 %. On three runs with an earlier library, fastdia
found ~88 % of DIA-NN's precursors at about 3x DIA-NN's speed ([reports](docs/reports/README.md)).

**Whole run including library prediction** (DIA-NN does the two steps and predicts only the peptides each step
needs; run 01, full UniProtKB human FASTA, DIA-NN's reported 1 % FDR; 2026-12-16):

| | Precursors found | Wall time | Speed-up |
|---|---|---|---|
| DIA-NN 2.7, full search (937 s predicting + 364 s searching) | 20,194 (100 %) | 1,301 s | 1x |
| fastdia two-step with DIA-NN, top 3 per gene | 15,566 (77 %) | 452 s | 2.9x |
| fastdia two-step with DIA-NN, top 5 per gene | 18,256 (90 %) | 588 s | 2.2x |

Here most of the gain comes from predicting a smaller library. When the library is reused (first table), the
two-step search saves about half of the search time.

The error rate was checked by adding a proteome that cannot be in the sample (Arabidopsis) and counting how often
it was reported ("entrapment"). Details: [reports](docs/reports/README.md).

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
