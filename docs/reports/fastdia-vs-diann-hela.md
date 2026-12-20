# fastdia vs DIA-NN on a real run, same predicted library

Run on 2026-12-16 with `tools/compare_with_diann.py` and the same machine for both tools. There is one run only, so
treat the numbers as a first look, not a benchmark.

## Setup

| | |
|---|---|
| Run | HeLa 250 pg, Orbitrap Exploris 480, FAIMS CV -45, 25 min gradient, 8 DIA windows of 51 m/z (400-800), 794 cycles, centroided mzML (ThermoRawFileParser) |
| Machine | cloud VM, 4 logical cores, 15 GB RAM, Linux. Both tools at 4 threads |
| Library | **the same** DIA-NN 2.7.0 predicted library for both: DIA-NN reads the `.predicted.speclib`; fastdia reads it converted to `.fdlib` |
| FASTAs | (a) UniProtKB human UP000005640 2026-12-15, all 263,886 entries (incl. TrEMBL); (b) its 20,414 Swiss-Prot entries |
| fastdia | commit on PR #5 (branch `claude/project-thread-9o6lrb`) |
| Measurement | wall time, CPU time (user + sys) and peak resident memory of the search process (`getrusage`). The library is already predicted and imported, so this is the search alone |

## Results

### Full UniProtKB human FASTA (3.46 M precursors in the library)

| | fastdia | DIA-NN 2.7.0 |
|---|---|---|
| Wall time | **48 s** | 427 s |
| CPU time | 140 s | 1,511 s |
| Cores used on average (of 4) | 2.9 | 3.5 |
| Peak memory | 5.0 GB | 4.7 GB |
| Precursors at 1 % FDR | 6,222 | **20,194** |
| Peptides (stripped) | 6,107 | 19,731 |
| Genes (≥ 1 proteotypic precursor at 1 %) | 1,696 | 4,058 |
| Genes at 1 % protein q-value | not available (no protein FDR yet) | 3,834 |
| Protein groups at 1 % PG q-value | not available (no protein inference yet) | 3,998 |
| Found by both | 6,001 precursors, 5,906 peptides, 1,628 genes | |
| Found by fastdia only | 221 precursors (3.6 % of its IDs), 68 genes | |
| RT agreement on shared precursors | median difference 0.004 min, Pearson 0.9997 | |
| Quantity agreement on shared precursors | Spearman 0.89 | |

### Swiss-Prot only (2.42 M precursors in the library)

| | fastdia | DIA-NN 2.7.0 |
|---|---|---|
| Wall time | **37 s** | 315 s |
| CPU time | 109 s | 1,132 s |
| Cores used on average (of 4) | 3.0 | 3.6 |
| Peak memory | 3.3 GB | 3.0 GB |
| Precursors at 1 % FDR | 7,057 | **20,225** |
| Peptides | 6,921 | 19,773 |
| Genes (≥ 1 proteotypic precursor at 1 %) | 1,945 | 4,331 |
| Genes at 1 % protein q-value / protein groups | not available | 3,973 / 4,110 |
| Found by both | 6,799 precursors, 6,680 peptides, 1,851 genes | |
| Found by fastdia only | 258 precursors (3.7 %), 94 genes | |
| RT / quantity agreement | Pearson 0.9999 / Spearman 0.88 | |

**Summary:** fastdia runs the search about 9x faster and uses about 10x less CPU, with similar memory. It finds only
about a third of DIA-NN's precursors and about 40 % of its genes. Almost everything fastdia finds, DIA-NN finds too
(96 %), with the same RT and similar quantities. So fastdia is not yet a replacement: its speed comes partly from
doing less (no MS1 scoring, a simpler classifier). The gap in sensitivity is the next thing to close
([architecture.md](../architecture.md), next steps 3 and 4: MS1 features, a better classifier).

One-time costs not in the table: DIA-NN predicting the full library took 937 s (Swiss-Prot 630 s). Turning that into
a fastdia `.fdlib` took about 11 min for the full FASTA: DIA-NN conversion to `.parquet` 2 min, `.parquet` to a 17 GB
`.tsv` 8 min, import 78 s. Reading the `.parquet` directly would remove the slowest step. fastdia skipped 18,274
precursors (0.5 %) whose sequences contain `X` or `U` residues, which it does not handle.

## Parameters

Same in both (one library, so the search space is identical):

| Parameter | Value |
|---|---|
| Protease | trypsin: cut after K or R, not before P (`--cut K*,R*,!*P`) |
| Missed cleavages | 1 |
| Peptide length | 7-30 |
| Precursor charge | 2-3 |
| Precursor m/z | 400-1200 |
| Fixed modification | carbamidomethyl C (UniMod:4) |
| Variable modifications | Met oxidation (UniMod:35), max 1 per peptide |
| N-terminal Met excision | off |
| Spectra and RT | DIA-NN 2.7.0 deep-learning predictor (library made once from the FASTA) |
| FDR | precursor q-value ≤ 1 %, per run, each tool with its own decoys |
| Match-between-runs | off (one run) |
| Threads | 4 |

Different by design:

| | fastdia | DIA-NN 2.7.0 (defaults) |
|---|---|---|
| Decoys | its own, DIA-NN's published residue-mutation scheme, paired with targets | DIA-NN's own |
| Mass accuracy | calibrated per run: MS2 tolerance 4-4.7 ppm, offset +0.7-0.8 ppm | optimised per run: MS2 5 ppm; MS1 recommended 2.7 ppm; scan window 5 |
| RT window | calibrated, ±3.0-3.2 min | calibrated, 1.27 min |
| Fragments per precursor | top 12 from the library | DIA-NN's choice |
| Scoring | 12 MS2 features (co-elution, spectral angle, mass and RT error, matched fraction, hyperscore, ...); **no MS1 features** | MS1 and MS2 features |
| Classifier | semi-supervised iterative LDA, then shared-signal competition | neural network ensemble (cross-validated) |
| Precursor quantity | **MS2 only**: sum of the 3 largest fragment areas | QuantUMS (DIA-NN default) |
| Protein level | none: genes counted afterwards from the FASTA for proteotypic precursors | protein inference (genes), protein and protein-group q-values, MaxLFQ |
| Peptidoform scoring | no | off in this search step (the variable mod is declared only when predicting) |

## Reproduce

```bash
python3 tools/compare_with_diann.py --fasta human.fasta --run HeLa_250pg_01.mzML \
    --library lib.predicted.speclib --diann diann-2.7.0/diann-linux --fastdia build/fastdia \
    --threads 4 --out-dir cmp --yes
```

Why fastdia finds fewer IDs, and what to fix first: [fastdia-id-gap.md](fastdia-id-gap.md).
