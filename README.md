<p align="center"><img src="docs/logo.png" alt="fastdia logo" width="360"></p>

# fastdia

fastdia finds the peptides and proteins in **DIA mass-spectrometry runs**, using only a protein list (FASTA).
It is free and open, and it is written to be fast. It does the same job as the "library-free" mode of DIA-NN,
whose engine is closed.

```mermaid
flowchart LR
    A[Protein list<br/>FASTA] --> B[Predicted library<br/>made once]
    R[Raw files<br/>from the instrument] --> C[mzML files]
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
| Know the project's rules and decisions | [Goals and rules](docs/goals.md) |
| Read the code layout and plan | [Architecture](docs/architecture.md) |
| See past experiments and comparisons with DIA-NN | [Reports](docs/reports/README.md) |

## Where it stands (December 2026)

Three HeLa runs (250 pg, Exploris 480), 4 CPU cores, same predicted library for both programs:

| | Peptides found (1 % real error rate) | Time per run |
|---|---|---|
| DIA-NN 2.7 | 100 % | ~590 s |
| fastdia `search` | ~88 % of DIA-NN | ~230 s |
| fastdia `qc` (HeLa QC mode, pretrained) | 89-98 % of DIA-NN (only peptides seen before) | ~8 s |

The error rate was checked by adding a plant proteome that cannot be in the sample and counting how often it
was reported ("entrapment"). Details: [reports](docs/reports/README.md).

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

fastdia is written from scratch. Some methods follow published papers (DIA-NN, AlphaDIA, Percolator and others),
and each one is cited in the code. AlphaDIA and AlphaPeptDeep (Apache-2.0) parts are credited in
[NOTICE](NOTICE). No DIA-NN code is used.
