# Scores, classifier and the ID gap (2026-12-16)

What fastdia scores per candidate peak, how it classifies, and how each change measured on Alex's HeLa 250 pg run
(Exploris 480, 25 min). Follows the plan in [peak-matching-comparison.md](peak-matching-comparison.md); the
earlier diagnosis is in [fastdia-id-gap.md](fastdia-id-gap.md).

## How it was measured

- **Library**: Swiss-Prot plus a shuffled entrapment proteome of the same size, with decoys predicted by DIA-NN
  (goals.md R18).
- **Search**: 4 threads, 1% precursor FDR.
- **Real FDR**: entrapment FDP (combined estimator, Wen et al. 2025) at the precursor level, and at the gene level
  with the gene q-value filter. One run has only 20-40 entrapment hits, so an FDP differs by ±0.2 points between
  runs.
- **Repeats**: the network depends on its random seed, so each setting was run with 2 seeds (7 and 11). The
  numbers below are the mean, with the range in brackets.
- **DIA-NN 2.7 on the same library**: 19,882 precursors.

## Results

| Change (cumulative) | Precursors | Precursor FDP | Gene FDP | Search time |
|---|---|---|---|---|
| Before (LDA, 11 MS2 features, predicted decoys) | 4,820 | 1.26% | 1.13% | 47 s |
| + 7 MS1 features, LDA only | 6,480 (1 seed) | 1.33% | 1.77% | 55 s |
| + MLP ensemble (2 nets x 3 folds) | 7,013 (6,941-7,085) | 0.76% | 1.14% | 71 s |
| + second pass (RT/mass refit on all IDs) | 7,740 (7,543-7,937) | 0.64% | 0.95% | 124 s |
| + peak-shape features | 7,854 (7,651-8,056) | 0.55% | 0.95% | 131 s |
| + learning rate 1e-3 -> 3e-3 (now the default) | **8,250 (8,162-8,338)** | **0.64%** | **0.81%** | 131 s |

That is 41% of DIA-NN's IDs on the same library, up from 24%, and the measured FDR stays under 1% at every level.

### What did not help

- **Per-fragment MS2 features**, tried 2026-12-16 with the MLP before the learning-rate fix (commit f4faf94, then
  removed):
  - correlations with a smoothed best-fragment profile, of the 6 best fragments sorted, plus min-of-3-cycles,
    fragments 7-12, and the library cosine at the profile apex (DIA-NN 1.7.12, AlphaDIA)
  - tight-tolerance re-extraction (DIA-NN 1.7.12)
  - apex coincidence against flank cycles (AlphaDIA)
  - fragment M-1 and M+1 (DIA-NN 1.7.12, AlphaDIA)

  The MLP with only the 11 MS2 and 7 MS1 features found 6,957 precursors; with all of them, 6,810. Leaving out
  any one group stayed within the seed noise. **Open**: that ablation ran while the network was undertrained (see
  the unit test `mlp_learns_what_lda_cannot`), so they are worth one more try at the new learning rate.
- **Tighter second-pass RT window** (0.6x the default 1.5x of the 95% residual): 7,413 vs 7,740.
- **More networks per fold** (4 vs 2), or a second semi-supervised round dropped: within noise, so 2 networks and 2
  rounds are the default.

## Where DIA-NN's IDs are lost (before the second pass, 7,085 IDs)

| DIA-NN ID in fastdia | Precursors | Share |
|---|---|---|
| Found at 1% | 6,886 | 35% |
| Right peak is the best candidate, q > 1% | 6,651 | 33% |
| A wrong peak of the same precursor scores higher | 5,129 | 26% |
| Lost its peak group in shared-fragment competition | 525 | 3% |
| No candidate at DIA-NN's RT | 584 | 3% |
| Outside the isolation windows | 107 | 0.5% |

- **Wrong peak**: the right peak is among the candidates but scores a median 4.7 lower than the wrong one, and
  none would pass 1% even if picked. The wrong peaks are a median 1.4 min from DIA-NN's RT.
- **RT residual**: after calibration, |observed - predicted| is 0.28 min median and 0.79 min at the 90th
  percentile for fastdia's IDs, against 0.19 and 0.52 min for DIA-NN's own IDs on the same predicted library. This
  is why the second pass helped.

## Features (`include/fastdia/scoring.hpp`)

Every score is computed over ±3 cycles around the candidate apex.

- **MS2**:
  - selection score
  - mean correlation of the top-6 fragments with their sum, and the number of fragments correlating above 0.6
  - spectral angle with the library, log area
  - mass error (absolute; the signed error is used for calibration only)
  - RT error, number of fragments at the apex, library intensity fraction matched
  - apex/edge ratio, hyperscore
- **MS1**, from an MS1 index in which each MS1 scan is assigned to the first cycle at or after its RT:
  - M0 log intensity and mass error (signed error for calibration only)
  - M1/M0 deviation from an averagine-like expectation
  - M0-M1 and M0-M2 correlation
  - correlation of M0 with the fragment profile, M0 apex/edge ratio
  - apex lag between M0 and the fragment profile
- **Peak shape**:
  - mean apex lag of the top-3 fragments
  - sharpness: the second difference, normalised to [-1, 1]
  - FWHM in cycles

Calibration fits the MS1 mass offset and tolerance too (log line "MS1 ppm offset").

## Classifier (`src/fdr.cpp`)

1. **Semi-supervised LDA** on all features (3 iterations; positives at q ≤ 5%). This stage alone is used inside the
   calibration rounds.
2. **MLP**:
   - Architecture: features → 32 → 16 → 1, ReLU, logistic loss with balanced class weights, Adam at learning rate
     3e-3, 12 epochs, batches of 128, a small L2 penalty.
   - Training data: positives are the best candidates of targets at q ≤ 1%; negatives are the best candidates of
     decoys, subsampled to 5 × positives + 20,000.
   - Cross-validation: 3 folds by precursor, with each target and its decoy in the same fold. Each candidate is
     scored by the 2 networks of its own fold, which never saw it (their logits are averaged).
   - Rounds: 2 semi-supervised rounds.
   - Determinism: the networks train in parallel, each with its own seed, so results do not depend on the thread
     count.

Written fresh, with no library (R1, R2). Its design follows the DIA-NN paper (linear classifier, then a neural
network ensemble) and Percolator/mokapot (cross-validation).

## Second pass (`search_run` in `src/pipeline.cpp`)

1. After the full search, refit the RT model (up to 50 knots) and the MS2/MS1 mass offsets and tolerances on all
   precursors at 1%.
2. Search again with the refitted values.

The RT window shrank from ±2.9 to ±1.5 min. The second pass doubles the search time. Making it cheaper is the next
speed item: for example, re-scoring only the candidates inside the new window instead of selecting again.

## Developer aids

These environment variables are for experiments only and are not part of the interface:

| Variable | Effect |
|---|---|
| `FASTDIA_DUMP_FEATURES=file.tsv` | Writes every candidate with its features, score and q-value (the last search wins). |
| `FASTDIA_NN_DROP=prefix,...` | Leaves features whose names start with these prefixes out of the MLP. |
| `FASTDIA_NN_SEED`, `FASTDIA_NN_ROUNDS`, `FASTDIA_NN_ENSEMBLE`, `FASTDIA_NN_LR`, `FASTDIA_NN_EPOCHS` | Override the MLP settings. |
| `FASTDIA_RT_TOL_FACTOR` | Scales the second-pass RT window. |

## Next

1. Retry the per-fragment features (git f4faf94) with the trained-to-convergence network.
2. Find out why the right peak scores low in the "wrong peak wins" group: compare its features with the found IDs
   at matched abundance.
3. Make the second pass cheaper.
4. Re-run the full human FASTA (Alex: later).
