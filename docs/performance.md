# Performance

All measurements use HeLa digest runs of 250 pg on an Orbitrap Exploris 480 (FAIMS, 25 min gradient, 8 DIA windows of
51 m/z over 400-800, NCE 28) and 4 CPU cores. Error rates are measured with an Arabidopsis entrapment proteome
([method](how-it-works.md#measuring-the-real-error-rate)): 20,414 reviewed human and 16,217 reviewed Arabidopsis
proteins, combined estimator of Wen et al. 2025. Peptides that both species share do not count as entrapment.

## Error rate

fastdia 0.0.9, AlphaPeptDeep library, default search settings, charge 2-4, run 01:

| At a reported 1 % | Reported | Entrapment hits | Real error rate |
|---|---|---|---|
| Precursors | 15,755 | 16 | 0.24 % |
| Protein groups | 3,430 | 9 | 0.57 % (95 % range 0.3-1.1 %) |

With a DIA-NN-predicted library, the real protein-group error rate on runs 01, 02 and 03 was 0.78, 0.20 and 0.82 %.

## Identifications and search time against DIA-NN

Same DIA-NN-predicted library for both programs, one run per search, precursors counted at a **real** 1 % error rate
(mean of 3 random seeds for fastdia). Search space: 7-30 residues, charge 2-3, up to 1 oxidised Met.

| | Run 01 | Run 02 | Run 03 |
|---|---|---|---|
| DIA-NN 2.7 | 22,300 | 19,390 | 18,580 |
| fastdia | 19,710 | 18,340 | 16,960 |
| fastdia / DIA-NN | 88 % | 95 % | 91 % |
| DIA-NN 2.7, total time | 654 s | 566 s | 585 s |
| fastdia, total time | 206 s | 174 s | 170 s |

Times are single searches with 4 threads, including loading the library and the run. Both programs ran on the same
machine for each run; run 01 was timed on a slower machine than runs 02 and 03. DIA-NN's time includes loading its
Parquet library and optimising the mass accuracy (about 1.5 and 2.5 minutes on run 01).

Genes with a peptide that occurs in no other human gene, at a reported 1 % precursor and protein error rate:

| | Run 01 | Run 02 | Run 03 |
|---|---|---|---|
| DIA-NN 2.7 | 3,751 | 3,611 | 3,531 |
| fastdia | 2,808 | 2,773 | 2,573 |
| fastdia / DIA-NN | 75 % | 77 % | 73 % |

The numbers of protein groups in the two reports (3,490 / 3,440 / 3,210 for fastdia, 3,848 / 3,716 / 3,630 for DIA-NN)
cannot be compared directly: fastdia has no protein inference, so proteins that share a peptide form a group of their own.

At a reported 1 %, fastdia finds 17,540 / 16,560 / 15,360 precursors with a real error rate of 0.29 / 0.31 / 0.40 %.
Counts at a real 1 % vary by up to 5 % between random seeds.

The precursors fastdia misses are mostly weak: their strongest fragment is about 3 times the noise floor, and each
main fragment is seen in about one of the three scans around the apex.

## Library prediction

`fastdia predict-lib`, targets and decoys:

| FASTA | Settings | Target precursors | CPU | Time |
|---|---|---|---|---|
| Human + Arabidopsis, reviewed | charge 2-4, m/z 400-800 | 4.5 million | 4 cloud cores, AVX-512 | 54 min |

Prediction runs once per FASTA and settings. The time is proportional to the number of precursors
([library size](usage.md#library-size-and-time)).

**Predictor choice.** On run 01, searched with DIA-NN 2.7, an AlphaPeptDeep library gave 3.3 % fewer precursors than
DIA-NN's own (19,526 against 20,194; 89 % found with both). Median spectral cosine was 0.923 against 0.943, and
retention-time accuracy was equal.

## HeLa QC mode

`fastdia qc` with a frozen model, tested on each run after training on the other two:

| | Run 01 | Run 02 | Run 03 |
|---|---|---|---|
| Precursors at a reported 1 % | 17,737 | 17,441 | 16,902 |
| Real error rate | 0.53 % | 0.50 % | 0.52 % |
| Time | 7.9 s | 8.1 s | 8.0 s |

Protein-level error rates are not controlled in this mode ([limits](qc-mode.md#limits)).

## Scout-then-expand with DIA-NN

`tools/diann_scout.py`, run 01, full human UniProtKB FASTA (263,886 entries), including library prediction, at DIA-NN's
reported 1 %:

| | Precursors | Time | Speed-up |
|---|---|---|---|
| DIA-NN 2.7, full search | 20,194 | 1,301 s | 1x |
| Top 3 peptides per gene | 15,566 (77 %) | 452 s | 2.9x |
| Top 5 peptides per gene | 18,256 (90 %) | 588 s | 2.2x |

Most of the gain is in predicting fewer peptides. Measured with shuffled entrapment proteins, the real precursor error
rate was 0.4 %, similar to the full search (0.5 %). Protein-level error rates were not measured.

## Scope of these numbers

One sample type, one load and one instrument. Check the error rate on your own data before relying on it for other
samples, instruments or acquisition schemes.
