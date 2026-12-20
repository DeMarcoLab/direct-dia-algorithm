# Feasibility test: protein-guided scout search

Offline check of the idea in [docs/reports/proposal-protein-guided-search.md](../docs/reports/proposal-protein-guided-search.md),
run 2026-12-14 on two public DIA-NN reports. No raw data were searched.

## Question

If only the top-k "most likely" peptides of every protein are searched first (scout), and then all peptides of the
proteins found (expand):

1. **Protein recall**: what fraction of the proteins found by the normal full search are still found?
2. **Search space**: how big are scout + expand together, relative to the full library?

## Data

| Dataset | Instrument / sample | Runs | Proteins found (≥1 proteotypic peptide, 1 % run q-value) | FASTA |
|---|---|---|---|---|
| Gotti et al. 2021 ([Zenodo 8063173](https://zenodo.org/records/8063173), PXD026600 / MSV000087597) | Orbitrap Fusion, E. coli + UPS1 spike-in, 1 µg, narrow-window DIA | 24 | 2,480 of 4,362 (57 %) | E. coli K12 + UPS1 (quantms-test-datasets) |
| Ai et al. 2025 ([Zenodo 21900721](https://zenodo.org/records/21900721), `Ai2025_aCMs_report.tsv`) | single-cell human cardiomyocytes, ~14 min gradient | 299 | 2,041 of 20,431 (10 %) | human UP000005640 (quantms-test-datasets; version may differ from the one used, 99.7 % of IDs map) |

Digest: trypsin/P, 1 missed cleavage, length 7-30, N-terminal Met excision. Sizes are counted in **peptides**, not
precursors (charges multiply both sides about equally).

## Rankings compared

- **random**: baseline.
- **heuristic**: hand rules, no data (no missed cleavage, no Met, no N-terminal Gln, no DP/NG, length near 13,
  m/z(2+) in 400-1000, moderate hydrophobicity). See `heuristic_score` in [`scout_recall.py`](scout_recall.py).
- **learned_cv**: gradient-boosted classifier on sequence features (composition, length, hydrophobicity, missed
  cleavages, termini, m/z), label = peptide identified. 2-fold cross-validation **by protein**, so a protein is never
  ranked by a model that saw it. This stands for "train on your own past runs from the same instrument".
- **learned_transfer** (human data only): the model trained on the E. coli Orbitrap data, applied to the human
  single-cell data. This stands for "a model from somebody else's data".

## Results

`protein_recall` = share of full-search proteins kept. `total_frac` = (scout + expand) / full library.
`speedup` = 1 / total_frac, counting only the per-precursor search work (calibration and file loading not included).

### Deep proteome: E. coli + UPS1, Orbitrap Fusion

| ranking | k | protein recall | peptide recall | scout | expand | total | est. speedup |
|---|---|---|---|---|---|---|---|
| random | 3 | 48.3 % | 63.9 % | 8.2 % | 30.3 % | 38.5 % | 2.6x |
| heuristic | 3 | 85.1 % | 95.6 % | 8.2 % | 55.8 % | 63.9 % | 1.6x |
| learned_cv | 2 | 84.5 % | 95.4 % | 5.5 % | 55.4 % | 60.9 % | 1.6x |
| learned_cv | 3 | 89.0 % | 97.6 % | 8.2 % | 58.5 % | 66.6 % | 1.5x |
| learned_cv | 5 | 93.0 % | 98.8 % | 13.5 % | 60.9 % | 74.4 % | 1.3x |

### Low input: human single-cell, 299 runs

| ranking | k | protein recall | peptide recall | scout | expand | total | est. speedup |
|---|---|---|---|---|---|---|---|
| random | 3 | 22.8 % | 44.0 % | 4.5 % | 2.4 % | 6.9 % | 14.6x |
| heuristic | 3 | 67.6 % | 85.8 % | 4.5 % | 6.7 % | 11.2 % | 8.9x |
| learned_transfer | 3 | 71.9 % | 89.2 % | 4.5 % | 7.2 % | 11.7 % | 8.5x |
| learned_cv | 3 | 82.9 % | 94.5 % | 4.5 % | 8.6 % | 13.1 % | 7.6x |
| learned_cv | 5 | 88.7 % | 96.4 % | 7.4 % | 9.3 % | 16.8 % | 6.0x |

Per run (k = 3, learned_cv), median protein recall is 89.8 % (E. coli) and 79.4 % (single-cell). Full tables:
[`results/`](results).

## What this says

1. **The speedup estimate in the proposal holds.** About 1.5x on a deep proteome, about 6-8x on low-input samples.
2. **The cost is protein recall.** At k = 3, the best ranking loses about 11 % of proteins (deep) and about 17 %
   (single-cell). The lost proteins are mostly ones with very few identified peptides: peptide recall stays at
   95-98 %. That is still a loss most users would not accept for protein-level work.
3. **Ranking quality matters more than k.** Random ranking loses half the proteins. Hand rules recover most of the gap.
   A model trained on the lab's own past runs is clearly best. A model from another lab's data sits in between.
4. **On low-input data the trade-off is better** because the expand library stays tiny (8-9 % of the proteome).

## Caveats (why these numbers are optimistic or pessimistic)

- **Proxy for the scout search.** A scout peptide counts as found if the full search found it. A real scout search on
  a 5-8 % library has fewer decoys and targets competing, so its classifier and FDR behave differently. It could find
  some peptides the full search missed, or lose some. Needs a real two-stage run to confirm.
- **learned_cv is trained on the same experiment** (different proteins, same runs). Real use would train on earlier runs.
- **No FDR effects measured.** This test cannot see the protein-FDR bias described in the proposal; that needs a real
  search with symmetric decoys and an entrapment check.
- **Peptide-level sizes.** DIA-NN's real library also expands by charge and variable mods; the ratios should be similar.
- **Only two datasets**, neither from Alex's instrument.

## Next steps

1. Repeat on Alex's own DIA-NN reports (several runs from the instrument and gradient that matter most).
2. Improve the ranking: add a real detectability model (Pfly / DLOmix), predicted RT and MS2 from a DL predictor,
   and an interference term from the DIA window scheme.
3. Run a real two-stage search with DIA-NN from the outside (filter the predicted library, search, collect proteins,
   search again with fixed tolerances) and compare wall time, IDs and entrapment FDR against a normal search.

## Reproduce

```bash
pip install pandas pyarrow scikit-learn
python -I feasibility/scout_recall.py REPORT.(tsv|parquet) FASTA out_prefix [--train-on OTHER_REPORT OTHER_FASTA]
```
