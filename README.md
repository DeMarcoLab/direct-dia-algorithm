<p align="center"><img src="docs/logo.png" alt="fastdia logo" width="360"></p>

# fastdia

A fast, open, library-free (direct-DIA, FASTA-only) search engine for DIA proteomics, written in C++17 as one
binary. It started as a speed-up attempt for direct-DIA searches with DIA-NN; the repository was called
`direct-dia-algorithm` until 2026-12-20.

## The engine

**fastdia** is a from-scratch C++17 implementation of the pipeline described below, built step by step. **Goals and rules every change is checked against: [docs/goals.md](docs/goals.md)**
(latest audit: [docs/audit.md](docs/audit.md)). **Install and run: [docs/usage.md](docs/usage.md)** (incl. Thermo .raw → mzML and the DIA-NN
comparison wrapper). Plan, status per step and benchmark: **[docs/architecture.md](docs/architecture.md)**.

```bash
conda env create -f environment.yml && conda activate fastdia   # once: compiler, CMake, Python libraries (pinned)
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
ctest --test-dir build --output-on-failure
# first run: finds (or makes once with DIA-NN) the predicted library, then searches
python3 tools/fastdia_run.py --fasta proteins.fasta --run run1.mzML --diann /path/to/diann --scout-top 3
```

The scout-then-expand search can also run with **DIA-NN alone** (no fastdia): `tools/diann_scout.py` makes DIA-NN
search the top N peptides per protein first, then every peptide of the proteins it found
([docs/usage.md](docs/usage.md) section 9).

The engine needs no third-party libraries; OpenMP is used when the compiler provides it. The conda environment
([environment.yml](environment.yml)) is optional for the engine but gives the Python helpers everything they import.
Without conda, see [docs/usage.md](docs/usage.md) section 1, option B.

## Background: what a direct-DIA search does

A plain-language, step-by-step description of what a **library-free (direct-DIA, FASTA-only) search** does,
written as a starting point for building a faster implementation.

It is based on two engines:

- **DIA-NN**: closed source. Described here from its public papers, its README and its release notes.
- **AlphaDIA**: open source (Apache-2.0). Described here from its code: the Python orchestrator
  [`MannLabs/alphadia`](https://github.com/MannLabs/alphadia) and its Rust compute backend
  [`MannLabs/alphadia-search-rs`](https://github.com/MannLabs/alphadia-search-rs), pinned to the commits read
  on 2026-12-14 (see [docs/sources.md](docs/sources.md)).

This is the **high-level** version. Every step names the AlphaDIA file or function that implements it, so each
step can be expanded into a detailed spec later.

## How to read the claims

Each claim carries one of these tags:

| Tag | Meaning |
|---|---|
| **[code]** | Read directly in AlphaDIA source at the pinned commit. |
| **[paper]** | Stated in a DIA-NN or AlphaDIA publication. |
| **[docs]** | Stated in the DIA-NN README / GUI reference / release notes. |
| **[inferred]** | Follows from the above, but not stated outright. |
| **[guess]** | Our assumption, especially about DIA-NN internals that are not public. Verify before relying on it. |

## The pipeline at a glance

```text
 FASTA ─► 1 digest ─► 2 predict RT/IM/MS2 ─► 3 decoys ─► 4 flatten/index library        (once per experiment)
                                                                │
 raw file ─► 5 load + transpose to m/z-major ───────────────────┤                        (once per run)
                                                                ▼
            6 calibration loop on a small subset  ──►  tolerances + RT/mass calibration
                                                                ▼
            7 candidate peak-group selection  (ALL precursors × RT window)     ◄── HOTSPOT #1
                                                                ▼
            8 candidate scoring (many features per candidate)                  ◄── HOTSPOT #2
                                                                ▼
            9 target-decoy classifier + q-values (+ fragment competition)
                                                                ▼
           10 quantification of confident hits (fragment XIC areas)
                                                                │
 all runs ─► 11 MBR: empirical library from pass 1, re-search all runs          (doubles 6–10)
          ─► 12 protein inference + protein FDR
          ─► 13 cross-run normalisation + LFQ (MaxLFQ / directLFQ / QuantUMS)
```

Diagrams of every pipeline (inputs, processes, outputs): **[docs/diagrams.md](docs/diagrams.md)**
Full step-by-step description: **[docs/pipeline.md](docs/pipeline.md)**
Where the time goes and what to make faster: **[docs/hotspots.md](docs/hotspots.md)**
DIA-NN vs AlphaDIA side by side: **[docs/differences.md](docs/differences.md)**
Sources and pinned commits: **[docs/sources.md](docs/sources.md)**
Feasibility test of that proposal on public data: **[feasibility/README.md](feasibility/README.md)**
Proposal: protein-guided two-stage search: **[docs/proposal-protein-guided-search.md](docs/proposal-protein-guided-search.md)**

## The core idea in five sentences

1. Turn the FASTA into millions of **precursor queries** (peptide + charge), each with predicted retention time
   (RT), ion mobility (IM) and fragment intensities, plus a matching **decoy** for each.
2. For every query, pull the **extracted ion chromatograms (XICs)** of its top fragments from the DIA isolation
   window that contains its precursor m/z, within an RT window around its (calibrated) predicted RT.
3. Find the RT points where the fragments **co-elute** in the ratios the library predicts; each such point is a
   **candidate peak group**.
4. Describe every candidate with tens of **features** (co-elution, mass error, RT error, spectral similarity, MS1
   support, ...) and train a **classifier** to tell targets from decoys; the decoy rate gives **q-values / FDR**.
5. For confident hits, **integrate** fragment (and MS1) signal to get intensities, then infer proteins and
   normalise across runs.

Steps 2 to 4 run on every precursor in the library and are where nearly all the per-run time goes.
