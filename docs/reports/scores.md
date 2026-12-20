# Scores, classifier and the ID gap (2026-12-16)

What fastdia scores per candidate peak, how it classifies, and how each change measured on Alex's HeLa 250 pg run
(Exploris 480, 25 min). Follows the plan in [peak-matching-comparison.md](peak-matching-comparison.md); the
earlier diagnosis is in [fastdia-id-gap.md](fastdia-id-gap.md).

## How it was measured

- **Library**: Swiss-Prot plus a shuffled entrapment proteome of the same size, with decoys predicted by DIA-NN
  (../goals.md R18).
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

That is 41% of DIA-NN's IDs on the same library, up from 24%. The measured FDR stays under 1% at every level.

### Default: one pass with a stronger calibration (Alex's question)

The second pass helps because it fits RT on ~8,000 IDs instead of a few hundred, not because it searches again. So
the default now does one more calibration step before the single main search. It searches a random 10% of the
library with the full classifier and fits RT (50 knots) and MS2/MS1 mass on those IDs. `--second-pass` keeps the
two-pass search.

| Mode | Precursors | Precursor FDP | Gene FDP | Search time |
|---|---|---|---|---|
| One pass, final fit on 10% (**default**) | 7,702 (7,700-7,704) | 0.54% | 1.03% | 75 s |
| One pass, final fit on 25% | 7,551 | 0.57% | 0.97% | 84 s |
| Two passes (`--second-pass`) | 8,250 | 0.64% | 0.81% | 131 s |

Both modes end with an RT window of about ±1.6 min.

### IDs at a real 1% FDR (Alex's question)

With the two-pass search, the entrapment FDP reaches 1% at a q-value of about 0.013-0.014, which gives roughly
8,800 precursors (+7%). At q 0.02 it is 9,400-9,600 IDs at 1.5-1.7% FDP. The cut-off stays at the nominal 1%:
DIA-NN is just as conservative (0.49% FDP at its 1%), and genes are already at 0.8-1.0%.

### What did not help

- **Per-fragment MS2 features**, tried 2026-12-16 with the MLP before the learning-rate fix (commit f4faf94, then
  removed):
  - correlations with a smoothed best-fragment profile, of the 6 best fragments sorted, plus min-of-3-cycles,
    fragments 7-12, and the library cosine at the profile apex (DIA-NN 1.7.12, AlphaDIA)
  - tight-tolerance re-extraction (DIA-NN 1.7.12)
  - apex coincidence against flank cycles (AlphaDIA)
  - fragment M-1 and M+1 (DIA-NN 1.7.12, AlphaDIA)

  The MLP with only the 11 MS2 and 7 MS1 features found 6,957 precursors; with all of them, 6,810. Leaving out
  any one group stayed within the seed noise. That ablation ran while the network was undertrained, so they were
  retried with the final setup (learning rate 3e-3, second pass, peak-shape features): 6,888 (6,539-7,237) vs
  8,250 without them. They stay out.
- **Tighter second-pass RT window** (0.6x the default 1.5x of the 95% residual): 7,413 vs 7,740.
- **More networks per fold** (4 vs 2), or a second semi-supervised round dropped: within noise, so 2 networks and 2
  rounds are the default.

## Why the missing IDs are missed (2026-12-16, one-pass default)

- **Abundance.** Here is fastdia's share of DIA-NN's IDs, by DIA-NN precursor-quantity fifth:

  | Fifth | Lowest | 2 | 3 | 4 | Highest |
  |---|---|---|---|---|---|
  | fastdia finds | 3% | 11% | 30% | 59% | 89% |

- **At the same abundance, MS2 is the difference, not MS1.** Comparing missed and found precursors in the
  middle fifth:
  - MS1 intensity, MS1 mass error and MS1-vs-fragment correlation are as good for the missed ones.
  - Their fragments are patchier: 5 vs 8 fragments with signal at the apex, and a mean co-elution r of 0.63 vs
    0.87. When a wrong peak wins, the right peak's r is 0.33.
- **Not the extraction settings.** These all found fewer IDs than the default 7,700:
  - scoring windows of ±5 and ±7 scans, as DIA-NN uses (scan window radius 5): 7,140 and 7,380
  - minimum mass tolerances of 6 and 8 ppm (DIA-NN optimised 5 ppm): 7,740 and 6,900
- **Not the classifier training.** A gradient-boosting model trained with DIA-NN's IDs as the true labels finds only
  6,400 targets at 1% on fastdia's features. The information is missing from the features themselves.
- **What the data looks like.** The plot below shows 12 precursors from the middle fifth: 4 missed with the
  right peak, 4 where a wrong peak wins, and 4 found.
  - Peaks are only 2-3 scans wide (1.5 s cycle; DIA-NN reports a peak width of 2.5 scans).
  - The centroided XICs are zero almost everywhere else.
  - The missed ones are real, small sets of fragments lighting up on the same scan, often next to a larger
    interfering peak.

  ![XICs](missed_xics.png)
- **What did not help**: interference-robust co-elution scores, tried and dropped. These were the leave-one-out
  fragment correlation (mean of the best 3 or 5, count above 0.7), the library cosine without fragments 3x over
  their predicted share, and the count of such fragments. They found 7,660 IDs, at a higher FDP.
- **What helped**: scores made for sparse data, `apex_surprise` and `apex_surprise_w`. For each fragment with
  signal at the apex, they ask how likely that signal is by chance, from how often its m/z shows signal in 15 flank
  cycles on each side (AlphaDIA's apex-coincidence idea). Result: **7,999 (7,935-8,062)** vs 7,702, precursor FDP
  0.60%, gene FDP 0.85%, search 78 s.

### Absolute intensity out of the network (Alex, 2026-12-16)

Alex pointed out that "a wrong peak with 2 strong fragments beats a right one with 5 weak ones" is a weighting
choice: several matching fragments should count for more than the intensity of a few. The network learns its
weights from the confident IDs, which are mostly abundant peptides, so it leaned on raw intensity. The default now
keeps four absolute-intensity scores out of the network (`FdrParams::nn_exclude`): `selection_score`, `log_area`,
`hyperscore` and `ms1_log_int`. They still go into the linear first stage, which picks the network's first training
positives. Relative scores (apex/edge ratios, correlations, counts, mass errors) stay in.

| Network inputs | Precursors (seeds 7, 11) | Precursor FDP | Gene FDP |
|---|---|---|---|
| All features | 7,999 (8,062, 7,935) | 0.60% | 0.85% |
| Without `log_area`, `hyperscore` | 7,996 (7,819, 8,173) | 0.69% | 0.99% |
| Also without `ms1_log_int` | 8,237 (8,232, 8,242) | 0.63% | 1.04% |
| Also without `selection_score` (**default**) | **8,658 (8,462, 8,853)** | 0.61% | 1.08% |

The gene FDP is 12-13 entrapment genes out of about 2,300, so it is within the noise of 1%.

Also tried in this session and dropped:

| Idea | Precursors |
|---|---|
| Apex-scan spectrum match: library cosine on the single best scan, top-6 fragments present on it, library fraction present, share of the 2 largest fragments | 7,917 |
| Raw XIC values as network inputs (top-6 fragments x 5 scans, plus M0) | 8,124, +12 s |

On the decoy side, 9% of the decoys above the cut-off sit on a real ID's signal: same precursor m/z and charge,
within 0.1 min. That rate is 0.2% for random decoys. Entrapment hits do the same (13%), so the FDR estimate stays
valid. It is a small effect.

### Peaks next to bigger interferers (Alex, 2026-12-16)

Missed precursors are real: 3 to 6 predicted fragments light up on the same scan, often next to a bigger
interfering peak. Two answers, measured with seeds 7 and 11 on the same machine:

| Change (cumulative) | Precursors | Precursor FDP | Gene FDP | Search time |
|---|---|---|---|---|
| Cross-candidate scores (6810d71) | 9,400 (9,428, 9,369) | 0.75% | 0.66% | 90 s |
| + local deconvolution (**default**; `--no-deconvolve` turns it off) | **10,150 (10,259, 10,037)** | 0.75% | 0.86% | 119 s |
| Same, neighbours fitted with 12 fragments instead of 6 | 10,400 (10,469, 10,330) | 0.83% | 1.20% | 122 s |

- **Cross-candidate scores** (`x_corr_delta`, `x_matched_delta`, `x_angle_delta`, `x_surprise_delta`, `x_rank`):
  each candidate's correlation, fragment count, spectral angle and apex surprise minus the best of the same
  precursor's other candidates, and its rank. A small peak with 5 co-eluting fragments now competes with a
  bigger peak with 2 directly.
- **Local deconvolution** (idea from CHIMERYS, Frejno et al., Nat Methods 2025; written fresh, no CHIMERYS code
  exists in public). For each candidate, the best candidates of other precursors in the same window whose apex is
  within 2 cycles and that share at least 2 of its top-6 fragments (within one 10 ppm bin) are its neighbours (at
  most 4). The observed apex signal (sum of 3 scans) in the union of their fragment channels is fitted as a
  non-negative sum of the library spectra (NNLS). Four scores: `dec_neigh` (neighbours), `dec_share` (fitted share
  of the signal in the candidate's own channels), `dec_cos` (library cosine after subtracting the neighbours'
  fit) and `dec_resid` (relative residual).
- **Cost**: 17.7 M candidates, ~96 index hits and 2.3 neighbours each. The first version took 100 s; a
  CSR index by (window, fragment bin) sorted by apex, a small hash table instead of sorting the hits, no
  allocations in the loop and a relative NNLS stop brought it to ~27 s (`FASTDIA_TIMING=1` prints it).

### Is the signal there? DIA-NN fragments, mass, RT and Spectronaut (Alex, 2026-12-17)

- **DIA-NN sees the same sparse signal.** With `--export-quant`, DIA-NN reports per-fragment quantities and
  scores. For DIA-NN IDs that fastdia misses, DIA-NN itself has signal in a median of 5 of 12 fragments (3 in
  the weakest fifth), mean fragment score 0.58 (found by both: 8 of 12, 0.72). The present fragments are the
  top predicted ones (1st/2nd/3rd present 98/87/72%). MS1 profile correlation 0.92, RT error as for found IDs.
  So extraction is not losing signal; the gap is how the evidence is scored.
- **Mass calibration.** On fastdia's IDs the MS2 error drifts < 0.2 ppm across precursor m/z and RT, MS1 about
  0.6 ppm across m/z, against a 4 ppm tolerance. Not a lever.
- **RT.** The library iRT gives at best 0.28 min median error on our IDs (any knot count). DIA-NN's report
  `Predicted.iRT` differs from the library iRT (its `iRT` column equals the library value), so DIA-NN refines
  RTs per run. A ridge fit of the curve's residuals on composition (20 residue counts, length, Met-ox,
  D/E/K/R/H/P near each terminus) brings ours to 0.21-0.22 min (held out; 700 IDs suffice). Built in as
  `CalibrationParams::rt_correction`, **off by default**: with the narrower window it gives (seeds 7, 11) 9,436 /
  9,268, with the old window 10,115 / 9,838, against 10,259 / 10,037 without it. `FASTDIA_RT_CORR=1` turns it on,
  `FASTDIA_RT_TOL_RAW=1` keeps the old window.
- **Spectronaut** (Alex's report, same Swiss-Prot + entrapment FASTA, CAM only, no Met-ox): 18,247 precursors,
  16 entrapment-only, real FDP 0.18%; 3,829 genes, gene FDP 0.78%. DIA-NN: 19,882 (0.49%), 3,833 genes.
  Spectronaut and DIA-NN share 15,954 precursors; shared IDs agree on the apex (median 0.005 min, < 0.1% differ by
  more than 0.2 min), and so do fastdia's. 97.9% of fastdia's IDs are reported by one of them.
- **The 6,340 precursors both tools report and fastdia misses**: 81% right peak is fastdia's best candidate but
  q > 1% (median q 0.10), 17% a wrong peak wins, 2% no candidate at that RT. A labelled set for tuning the scores.

### Decoys, pooling and the missed-peak cluster (Alex, 2026-12-17)

- **Decoys.** DIA-NN builds its decoys internally; fastdia uses DIA-NN-predicted shuffled decoys (R18). At the
  same real 1% FDP (entrapment), mutated decoys give ~10,800 and predicted shuffled ~10,540: 2.5%, not the gap.
- **In-protein entrapment.** Swiss-Prot entrapment proteins are separate proteins, so they cannot police a score
  that uses protein context. `sp_inprot`: each Swiss-Prot protein gets a shuffled copy of its own tryptic
  peptides (C-terminal K/R kept) appended, so entrapment peptides share the real proteins. 3.8 M precursors,
  r = 0.595 (entrapment : real). Entrapment = a peptide absent from the Swiss-Prot digest.
- **Protein evidence** (`prot_evidence`, opt-in with `--protein-evidence` since stage 2, see below): log(1 + confident target
  precursors of the same protein, itself left out) from a first classification, then a second classification.
  A decoy takes its target's value (an unpaired decoy that of a target picked by a hash), so decoys keep
  modelling false targets inside real proteins. Sibling charge states were not worth a score: only 85 of the
  6,340 agreed misses have one that fastdia finds.
- **The missed-peak cluster.** In a UMAP of the intensity-free scores, the 6,340 precursors that DIA-NN and
  Spectronaut agree on and fastdia misses form a cluster between the IDs and the decoys: MS1 present 97% (decoys
  of the same score 29%), MS1 isotope fit and MS1-fragment correlation as good as the IDs, ~4 fragments.
  The network trained only on q <= 1% targets never sees it, so its positives now come from q <= 5%.
- **PCA regions instead of a network** (Alex's question): PCA of all 3 M targets and 3 M decoys, each cell scored
  by its target/decoy ratio (cross-fitted halves): 2,847 (2D), 514 (3D), 929 (4D) precursors at 1%, against
  10,044 for the network. High-variance directions are mostly decoy-to-decoy variation.

In-protein entrapment, seeds 7 and 11:

| Setting | IDs at real 1% FDP | Nominal 1% (real FDP) |
|---|---|---|
| Before | 10,355 (10,512, 10,198) | 10,300 (0.99%) |
| Network positives at q 5% | 10,757 (10,944, 10,569) | 10,324 (0.80%) |
| Protein evidence | 10,958 (11,005, 10,910) | 10,799 (0.88%) |
| Both | 11,450 (11,563, 11,338) | 11,146 (0.86%) |

On the Swiss-Prot + separate-entrapment library the protein score looked like +15%; most of that was the bias
described above. Search time +25-50 s for the second classification.

### Stage 2: accept low scores first, clean up later (Alex, 2026-12-17)

The best peaks of targets and decoys down to q = 0.3 (after stage 1 and competition) are rescored by
gradient-boosted trees (`src/gbt.cpp`, written fresh: histogram splits, leaf-wise growth, logistic loss,
balanced classes, 300 trees, 31 leaves) on all classifier scores plus the stage-1 score, 5-fold cross-validated
by target/decoy pair. They rank above every other peak and q-values are recomputed over all, so the FDR stays
decoys / targets. Default on (`stage2_q`, `--no-stage2`). Offline (Python) on the old default: kept to q 0.05,
0.1, 0.2, 0.3, 0.5, 1.0 gave 12,002, 11,973, 12,520, 12,592, 12,484, 12,110 (network alone 10,044).

| HeLa, seeds 7 and 11 | IDs at real 1% FDP | Nominal 1% (real FDP) | Genes |
|---|---|---|---|
| In-protein entrapment, before stage 2 (network q 5%) | 10,757 | 10,324 (0.80%) | ~2,660 |
| In-protein, stage 2 (**default**) | **13,115** | 13,152 (1.01%) | 3,313 |
| In-protein, stage 2 + `--protein-evidence` | 14,116 | 14,415 (1.15%) | 3,467 |
| Swiss-Prot + separate entrapment, stage 2 (seed 7) | 13,124 | 12,580 (0.79%) | 2,985 (gene FDP 1.2%) |

Protein evidence is now opt-in: with stage 2 its real FDR runs above nominal on HeLa (1.15%), and on the
synthetic end-to-end test (`tests/test_pipeline.cpp`), where many false targets are Met-ox variants of present
peptides (a wrong peptide in a right protein), it pushes the false-target fraction past the test's 3% limit
(3.06% vs 2.09% for stage 2 alone).

### Whole-peak deconvolution for the borderline peaks (Alex, 2026-12-17)

The in-between step to a CHIMERYS-style fit. For the best peak of every precursor that stage 2
rescores (q <= 0.3, about 28,000 per run), `deconvolve_profiles` (src/scoring.cpp) takes up to 4
neighbours that share at least 2 of their top-6 fragments within 2 scans of the apex, fits
target + neighbours by NNLS on every scan of the peak (not only the apex), subtracts the neighbours'
share from each fragment trace, and recomputes four scores on the cleaned traces: `dc_corr`
(mean top-6 correlation), `dc_count` (fragments with r > 0.6), `dc_matched` (fragments that keep at
least 10% of their apex signal) and `dc_angle`. Stage 2 gets them as extra inputs. Opt-in:
`SearchParams::dc_profiles`, `FASTDIA_DC_PROFILES=1`.

Result, 3 HeLa 250 pg replicates, in-protein entrapment, IDs at a real 1% FDR:

| Run | Stage 2 | + whole-peak deconvolution |
|---|---|---|
| 01 | 13,151 | 12,873 |
| 02 | 12,271 | 12,648 |
| 03 | 11,428 | 11,478 |
| Mean | 12,283 | 12,333 (+0.4%, within noise) |

It is cheap (1.3-1.5 s per run) and runs on 90% of the peaks (26,562 of 29,417 on run 01 have
neighbours), so the lack of gain is not from it being skipped. Removing other library precursors
does not change how these peaks score: what holds them back is not interference from peptides in
the library. A full CHIMERYS-style joint fit removes the same kind of interference, so it is
unlikely to pay off either on these runs. Left off by default.

### Evidence for one-scan peaks, from AlphaDIA (Alex, 2026-12-17)

Alex asked what AlphaDIA does differently to accept peaks. Its classifier is ordinary (target vs
decoy on all candidates, MLP 128-64-32); the difference is features built for peaks about one scan
wide, where correlations fail for real faint peptides as for decoys (alphadia-search-rs 51627d7,
Apache-2.0). Three of them are reimplemented in `src/detection.cpp` (default on;
`--no-detection-features` or `FASTDIA_DETECTION=0` turns them off):

- `det_faint_hits`, `det_faint_miss`: likelihood ratio of the fragments seen and missed at the apex
  scan. The abundance pins how strong each fragment should be (from the library intensities), so a
  match whose few hits sit on weak predicted fragments pays for its missing strong ones. Background:
  each fragment channel's hit rate in flank scans 4-9 cycles from the apex, and a run-wide density
  of background-hit intensities. The detection curve (limit, width, scatter) is fitted on the 5,000
  candidates with the highest selection score; on HeLa 250 pg: limit 9.4, width 2.5, scatter 1.0
  (log2).
- `claim_rarity`, `scan_log_cands`: each fragment claims its closest raw peak at the apex scan; the
  score sums 1 / (candidates claiming that peak).
- `win_share`, `win_share_rank`, `win_share_z`: the fragments' share of the window's MS2 signal at
  the apex, compared with the candidates of the same window within 2 apex cycles.

Result, 3 HeLa 250 pg replicates x 2 network seeds, in-protein entrapment, IDs at a real 1% FDR:

| Seed | Run | Without | With |
|---|---|---|---|
| 7 | 01 / 02 / 03 | 12,899 / 12,406 / 11,299 | 13,680 / 12,667 / 11,285 |
| 11 | 01 / 02 / 03 | 13,051 / 12,245 / 11,463 | 13,745 / 12,431 / 12,001 |
| | Mean | 12,227 | 12,635 (+3.3%) |

Better in 5 of 6 pairs; genes 3,160 -> 3,272 (+3.5%); nominal-1% FDP 0.83-1.07% with vs
0.92-1.31% without. First version cost: search ~100 s -> ~135 s.

Sped up (Alex chose "speed it up, then default"): the likelihood loop (16 s of the 22 s) now uses
lookup tables for ln Phi and softplus, peaks with no fragment at the apex take a closed form, and
calibration skips the scores (using them there gave no IDs). Extra time now ~8 s per run
(search ~100 -> ~108 s): 4.6 s extraction, 0.7 s curve fit, 1 s buckets, 5.6 s scoring on 4 threads.
The tables move the scores slightly, and the network's training follows: the fast version gives
12,325 (seeds 7/11, 3 runs) vs 12,635 for the exact one, and 12,303 with the scores also in
calibration. All three are above the 12,227 without, so the gain is real but small: +1-3%
precursors and +2.5-3.5% genes, with the spread being network-seed noise. On by default
(`--no-detection-features`, `FASTDIA_DETECTION=0` to turn off); synthetic test 2.26% false (limit 3%). Adding the (zero) columns alone moved run 01 from 13,122 to 12,899 at real 1%:
seed-level noise is about 3%, so compare at least 2 seeds x 3 runs.

### Are the features or the classifier the limit? DIA-NN's answers as labels (Alex, 2026-12-17)

DIA-NN 2.7 rerun with `--report-decoys` on the 3 HeLa 250 pg runs (Swiss-Prot + entrapment library).
On run 01 DIA-NN reports 7,432 precursors that fastdia does not; it is confident about them (median
PEP 0.011, 73 decoys among its 17,856 targets with PEP < 0.05), while fastdia ranks them among its
decoys (median local FDR ~1). For a third of them fastdia's best peak is not at DIA-NN's RT.
DIA-NN's exported report scores do not separate them from its decoys either (UMAP, after dropping
Quantity.Quality, which DIA-NN sets to 0 for all decoys): its separation comes from internal scores.

Diagnostic (not shipped, goals R7): gradient-boosted trees on fastdia's best-peak features, labels =
DIA-NN 1% IDs on the same peak vs fastdia decoys, trained on two runs and tested on the third:

| Held-out run | IDs at 1% (entrapment FDP) | fastdia's own | DIA-NN |
|---|---|---|---|
| 01 | 12,886 (0.76%) | 13,005 | 19,882 |
| 02 | 11,967 (0.58%) | 12,037 | 18,394 |
| 03 | 11,743 (0.94%) | 11,271 | 17,017 |

Even knowing which peptides DIA-NN accepts, our features give the same number of IDs as fastdia's
own classifier. On the hard cases (DIA-NN-only peptides on the same peak vs the top decoys) AUC is
0.75-0.82. The classifier is at the ceiling of the features; the missing evidence is not in them.
Most useful on the hard cases (permutation AUC drop): ms1_log_int, rt_err, corr_mean, claim_rarity,
dec_share, log_area, ms1_ppm_abs; no single feature dominates.

### DIA-NN 1.7.12 scores and the peak choice (Alex, 2026-12-17)

`src/ext_features.cpp` reimplements the per-peak scores of DIA-NN 1.7.12 (`src/diann.cpp`, commit
cff04086, CC BY 4.0; goals R6) that fastdia did not have: correlation of each fragment with the
best fragment and with the summed profile, residual correlation, cosine and cubed cosine against the
predicted spectrum, MS1-MS2 profile correlation, RT position in the peak, peptide length, m/z, charge
and modification count (77 values, 5 scans each side). Stage 2 uses the scalar ones (default on,
`--no-ext-features`); the per-fragment vectors (`FASTDIA_EXT=1`) give the same IDs, slower.

In-protein entrapment, 3 runs x 2 seeds, IDs at a real 1% FDR (mean):

| Variant | Precursors | Genes | Search |
|---|---|---|---|
| No one-scan scores | 12,227 | 3,160 | ~100 s |
| One-scan scores (previous default) | 12,325 | 3,265 | ~108 s |
| + extended scores, all 77 | 12,834 | 3,372 | ~138 s |
| + extended scores, scalar only (new default) | 12,837 | 3,366 | ~116 s |
| + stage 2 picks the peak among the 3 candidates (`FASTDIA_ST2_PEAK=1`) | 12,784 | 3,363 | ~116 s |
| + 6 candidates per precursor (run 01 only) | 13,827 vs 13,561 | | 158 s, +3 GB |

With DIA-NN's labels (diagnostic, held-out runs, decoys subsampled 1:7) the extended scores lift the
hard-case AUC from 0.91-0.94 to 0.95-0.97 and the IDs by 6-13%; the engine keeps about 4% of that.

DIA-NN 1.7.12 keeps every apex whose summed fragment correlation is within 2.0 (`--corr-diff`) of
the best and lets the final classifier choose. Doing the same here (stage 2 picks among the 3
candidates) gives nothing, and more candidates neither; each candidate costs ~1 GB on this run, so 12
would not fit in 15 GB. Of DIA-NN's IDs that fastdia reports, under 0.5% sit on another peak. The
peak choice is not the limit; the evidence for the right peak is. Synthetic test false-target fraction
with the new default: 2.79% (limit 3%).

### Protein information in precursor q-values, and DIA-NN's components (Alex, 2026-12-17)

DIA-NN 2.7 on run 01 with one component off at a time (Swiss-Prot + entrapment library):

| DIA-NN | Precursors at 1% | Entrapment FDP |
|---|---|---|
| Default | 19,882 | 0.49% |
| `--no-ms1` | 14,214 | 0.42% |
| `--no-refine-q` (no protein information in q-values) | 18,244 | 0.86% |
| `--time-corr-only-force` (no ML peak choice) | 18,945 | 0.44% |
| `--no-isotopes` | 19,078 | 0.37% |
| `--no-fragmentation` | 19,736 | 0.45% |
| `--int-removal 0` | 20,025 | 1.26% |
| the four above (not MS1) together | 17,367 | 0.83% |
| those four and `--no-ms1` | 12,265 | 0.72% |

fastdia without MS1 (`FASTDIA_NO_MS1`) on the same library: 10,292. MS1 adds ~40% to both tools; the
bare MS2 gap is ~19%. DIA-NN's `--xic` chromatograms equal fastdia's extraction point for point (same 12
fragments, same intensities), so the gap is in how the same 12 x 11 matrix is scored. With DIA-NN's
bare-MS2 IDs as labels (2-fold CV, run 01), trees reach 9,057 on fastdia's features and 7,423 on the raw
matrix. Fragment M+1 isotope scores: 12,692 vs 12,837 at real 1%, dropped.

The protein-evidence pass is now on by default (`--no-protein-evidence`): in-protein entrapment, 3 runs x
2 seeds, real-1% precursors 12,837 -> 13,559 (+5.6%), genes 3,366 -> 3,455, search ~116 -> ~160 s;
synthetic test 2.68% (limit 3%).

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
- **Sparse-data evidence**: `apex_surprise` and its library-weighted version (see above).
- **Cross-candidate**: `x_*` deltas against the precursor's other candidates and the rank (see above).
- **Local deconvolution**: `dec_neigh`, `dec_share`, `dec_cos`, `dec_resid` (see above).
- **Protein evidence**: `prot_evidence`, filled between two classifications (see above).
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

## Calibration and the optional second pass (`src/pipeline.cpp`)

1. **Calibration rounds**: LDA only, on growing random subsets, until the RT and mass tolerances stop shrinking.
2. **Final fit**: search a random 10% of the library with the full classifier. Refit RT (up to 50 knots) and the
   MS2/MS1 mass offsets and tolerances on its IDs.
3. **Main search**: the whole library, once.
4. **With `--second-pass`**: refit on all main-search IDs and search again.

## Developer aids

These environment variables are for experiments only and are not part of the interface:

| Variable | Effect |
|---|---|
| `FASTDIA_DUMP_FEATURES=file.tsv` | Writes every candidate with its features, score and q-value (the last search wins). |
| `FASTDIA_NN_DROP=prefix,...` | Leaves features whose names start with these prefixes out of the MLP. |
| `FASTDIA_NN_SEED`, `FASTDIA_NN_ROUNDS`, `FASTDIA_NN_ENSEMBLE`, `FASTDIA_NN_LR`, `FASTDIA_NN_EPOCHS` | Override the MLP settings. |
| `FASTDIA_RT_TOL_FACTOR` | Scales the second-pass RT window. |
| `FASTDIA_CAL_FRACTION`, `FASTDIA_SECOND_PASS` | Override the final-fit fraction and the second pass. |
| `FASTDIA_HALF_WIDTH`, `FASTDIA_MIN_PPM` | Override the scoring half-window (cycles) and the minimum MS2/MS1 tolerance. |
| `FASTDIA_PROT_EVIDENCE`, `FASTDIA_NN_TRAIN_Q`, `FASTDIA_STAGE2_Q`, `FASTDIA_DETECTION` | Protein-evidence pass on/off; q-value of the network's positives; stage-2 q (0 = off); one-scan-peak scores. |
| `FASTDIA_DECONVOLVE=0`, `FASTDIA_N_CAND` | Turn the deconvolution off; candidates per precursor. |
| `FASTDIA_NO_MS1=1` | Ignore the MS1 scans (ablation). |
| `FASTDIA_EXT` (0 off, 1 all, 2 scalar), `FASTDIA_DUMP_EXT=file.tsv` | Extended scores in stage 2; dump best peaks with them. |
| `FASTDIA_RT_CORR`, `FASTDIA_RT_TOL_RAW` | Per-run RT composition correction on/off; window from uncorrected residuals. |
| `FASTDIA_TIMING=1` | Prints the deconvolution times and counts, each RT fit (IDs, knots, residuals), the classification and stage-2 tree times. |
| `FASTDIA_SCORE_CACHE=prefix`, `FASTDIA_DUMP_TRACE=file.tsv` | Save/reuse candidates and scores per library size; write where each precursor drops out. |
| `FASTDIA_PROT_EXPECT`, `FASTDIA_MATCHED`, `FASTDIA_LADDER`, `FASTDIA_RATIO_DEV` (0/1) | Override the four default-on score groups (CLI: `--no-protein-expectation`, `--no-matched-filter`, `--no-ladder`, `--no-ratio-dev`). |
| `FASTDIA_WIDTH=1`, `FASTDIA_S1_REF=1`, `FASTDIA_S1_GBT=1`, `FASTDIA_CASCADE=1` | Opt-in experiments: elution width, best-fragment reference + capped angle in stage 1, shallow trees for stage 1b, refit on the remainder after stage 2. |

The experiment and dump code lives in `src/experiments.cpp`, so `search()` in `src/pipeline.cpp` holds only
the default path.

**Removed on 2026-12-19** (no gain in the tests above; the code is in git at commit `f54985f`):
`FASTDIA_SUBTRACT`, `FASTDIA_CLAIMED` and `FASTDIA_DUMP_CLAIMED`, `FASTDIA_CORE`, `FASTDIA_HARD_NEG`,
`FASTDIA_S1_GBT`/`FASTDIA_S1_LEAVES`, `FASTDIA_DC_PROFILES` (`SearchParams::dc_profiles`, the `dc_*` scores),
`FASTDIA_ST2_PEAK` (`SearchParams::stage2_pick_peak`), `FASTDIA_DUMP_RICH` (with `tools/diagnostics/rich_net.py`)
and `FASTDIA_DUMP_RAW`. Their results stay in the sections above. Default output is bit-identical before and
after (synthetic 2,000-protein run, and the three kept experiments with `FASTDIA_DUMP_TRACE`).

## Status and next (2026-12-17)

Alex closed the ID-gap work here ("consolidate and write up"). On the HeLa 250 pg runs fastdia reaches ~13.6k
precursors at a real 1% FDR (in-protein entrapment, 3 runs x 2 seeds), about 70-75% of DIA-NN 2.7, in ~160 s vs
~480 s for DIA-NN (4 threads). Open leads, none tested in the engine: DIA-NN-style classifier training on all
targets vs decoys (offline 12,913 at 1.21% FDP vs the engine's 13,431 at 1.07%), the full human FASTA, cheaper
protein-evidence pass.

## Expected protein evidence, and a score cache (2026-12-18)

Alex's idea: once a protein is known to be present, a peak for one of its other peptides should be easier to
accept, all the more if it has the intensity the protein would lead us to expect. `FASTDIA_PROT_EXPECT=1`
(opt-in) adds two classifier scores after the first classification: `prot_abund_dev` (peak area minus the
protein's abundance, the median residual of its confident precursors after a per-run least-squares fit of
area on charge, length and m/z) and `prot_graded` (other precursors of the protein at q <= 5%, weighted
1 - q/0.05). Decoys use their target's protein, as for `prot_evidence`. Run 01, in-protein entrapment,
seeds 7 and 11, real 1% FDR: 14,885 vs 14,615 without (+1.8%, inside seed noise); genes 3,558 vs 3,576.
Not a default.

`FASTDIA_SCORE_CACHE=<prefix>` (developer aid) saves candidates and scores per library size
(`<prefix>.<rows>`, ~3 GB for run 01 on the in-protein library) and reloads them on later runs: run 01 goes
from 161 s to 110 s with identical output. Delete the files after changing selection or scoring code.

## Four more tests (2026-12-18, run 01, in-protein entrapment, seeds 7 and 11, real 1% FDR)

All opt-in developer switches; none is a default.

| Condition | Real-1% precursors (mean) | Nominal-1% real FDP | Genes | Extra time |
|---|---|---|---|---|
| Baseline | 14,755 | 0.94-1.15% | 3,581-3,613 | |
| `FASTDIA_CLAIMED=1` signal already explained by confident IDs | 14,463 | 1.16% | 3,539-3,664 | ~0 s |
| `FASTDIA_MATCHED=1` MS1+MS2 matched filter | 14,959 (+1.4%) | 0.97-1.39% | 3,663-3,708 | ~14 s |
| `FASTDIA_SUBTRACT=1` subtract confident IDs, rescore the rest | 14,639 | 0.95% | 3,549-3,637 | ~45 s |
| Mutated decoys (DIA-NN 1.7.12 rule) predicted by DIA-NN | 14,556 | 1.81-1.86% | | 0 s |

Mutated decoys: FASTA from `tools/diagnostics/mutate_fasta.py`, predicted by DIA-NN 2.7, imported with
`FASTDIA_MUTATED_DECOYS=1 fastdia import-lib ... --decoy-lib` (1.63M of 3.62M decoys pair with their target;
peptides spanning a missed cleavage are mutated at other positions). They are easier than shuffled decoys:
the nominal 1% runs at ~1.8% real FDR, and at a real 1% they give fewer IDs.

## Foreign-proteome entrapment (2026-12-18, run 01)

Library: 20,414 human Swiss-Prot + 16,217 *Arabidopsis thaliana* reviewed (UP000006548), DIA-NN-predicted
targets and, for fastdia, DIA-NN-predicted shuffled decoys. Arabidopsis-only peptides that are not in the
human digest count as false (r = 0.70, combined estimator; `tools/diagnostics/foreign_entrapment_fdp.py`).

| | Nominal 1% | Real FDR there | At a real 1% |
|---|---|---|---|
| DIA-NN 2.7 | 19,905 | 0.52% | 21,853 |
| fastdia, seed 7 / 11 | 15,746 / 15,631 | 0.66% / 0.57% | 16,370 / 16,291 |

Against realistic wrong peptides our shuffled decoys are somewhat strict (0.6% real at nominal 1%, vs ~1.0%
on the shuffled in-protein entrapment), as are DIA-NN's. At a real 1% on both sides the ratio stays ~75%.

## Network on rich inputs with DIA-NN ∩ Spectronaut as truth (2026-12-18)

`FASTDIA_DUMP_RICH=<prefix>` writes, per precursor's best peak (q <= 0.5 plus a 10% sample), 12 fragment XICs
x 15 scans, 3 MS1 isotope XICs x 15 scans, library intensities and all scores. `tools/diagnostics/rich_net.py`
trains an MLP on runs 02 + 03 (positives: precursors both DIA-NN and Spectronaut report at 1%, entrapment
excluded; negatives: decoys) and tests on run 01. Run 01: DIA-NN 18,520, Spectronaut 18,245, both 15,385;
fastdia 14,612, of which 12,752 are in the consensus.

| Run 01 (in-protein library) | Targets at 1% | Entrapment FDP | Consensus found |
|---|---|---|---|
| fastdia's own classifier | 14,808 | 0.94% | 12,944 of 14,446 in the dump |
| Network, rich inputs | 14,365 | 0.71% | 12,704 |
| Network, scores only | 14,054 | 0.69% | 12,535 |

The raw traces add a little over the scores alone, but even trained on two other tools' answers the
network does not beat fastdia's classifier: the consensus peaks fastdia misses are not separable from
decoys with the information in a +-7 scan window of the top 12 fragments and the MS1 isotopes.

## b/y ladder continuity and fragments beyond the top 12 (2026-12-19, run 01, Arabidopsis entrapment, seeds 7 and 11)

- `FASTDIA_LADDER=1` adds three classifier features: adjacent b/y pairs (same type and charge, consecutive number) where both fragments have signal, that count over the library's adjacent pairs, and the longest consecutive run. Idea: a weak true peak lights up consecutive ions, a chance match scattered ones.
  - Precursors at a real 1% FDR: 16,498 vs 16,264 baseline (+1.4%; seed 7: 16,482 vs 16,370, seed 11: 16,515 vs 16,157). Both seeds up, but inside seed noise (~3%). Opt-in.
- `FASTDIA_TOPF=N` scores the top N library fragments (the library must be imported with `--top-fragments N`). Tested N = 24: output identical to N = 12, because DIA-NN's predicted library stores at most 12 fragments per precursor (checked: 0 of 4.1M precursors have more). DIA-NN searched the same library, so it also had only 12; more fragments cannot explain the gap.

## Attrition, handoff, competition and stage-1 trees (2026-12-19, run 01, in-protein entrapment, seeds 7 and 11)

- `FASTDIA_DUMP_TRACE=<file>` writes, per precursor, its candidate apexes, the stage-1 winner and q before competition, whether competition removed it, whether it entered stage 2, the final peak and q, plus `<file>.feat` (stage-1 winner's features). `tools/diagnostics/attrition.py` puts each missed DIA-NN ID in the first stage where it fails:
  - agreed (DIA-NN and Spectronaut) misses 2,671 of 15,546: right peak not among candidates 7%, stage 1 picked another candidate 13%, removed by competition 12%, right peak but stage-1 q > 0.3 (never in stage 2) 42%, in stage 2 but final q > 1% 26%.
  - DIA-NN-only misses 2,180 of 3,139: 8% / 20% / 3% / 47% / 22%.
- Real-1% IDs (mean of 2 seeds; baseline 14,755): stage-2 handoff q 0.5 14,937 (+1.2%), q 0.8 14,819; competition apex window ±2 cycles (`FASTDIA_COMP_APEX=2`) 14,463 and higher real FDR, so the ±6 rule removes more false than true hits; stage 1b boosted trees instead of the network (`FASTDIA_S1_GBT=<trees>`, 15 leaves, same 37 inputs) 100 trees 13,956, 300 trees 14,632 with seed spread 58 (network ~190).
- Bucket 3 profile: sparse (3 matched, corr 0.33, apex ratio ~0), MS1 present in 84%. In a box that fits them (MS1 present, corr > 0.3, angle > 0.5, >= 3 matched, RT error <= 15 cycles) at stage-1 q > 0.3: 1,810 targets vs 1,169 decoys, so about 65% of such targets are false.
- `FASTDIA_CORE=1` (core-window correlations over apex +-2 against the cleanest fragment's trace, median and library-weighted |ppm|, joint count of co-eluting fragments within tolerance/3; +6 s): 14,712 vs 14,755, real FDR 1.07-1.10%. No gain.
- `FASTDIA_HARD_NEG=1` (half of the stage-1b negatives are the top-scoring decoys): 14,650, real FDR 1.09-1.26%. No gain.

## 2026-12-19: joint test of the positives, new defaults

Arabidopsis foreign entrapment (Swiss-Prot human + UP000006548), IDs at a real 1% FDR, mean of seeds 7 and 11, 4 threads.

| Setting | Run 01 | Run 02 | Run 03 | Wall time (run 01) |
|---|---|---|---|---|
| Old defaults | 16,330 | 15,890 | 14,070 | 148 s |
| + protein expectation, matched filter, ladder, stage-2 q 0.5 | 18,140 | 16,930 | 15,790 | 177 s |
| + MS2/MS1 ratio vs expected (**new defaults**) | 18,380 | 17,250 | 15,980 | 183 s |
| + best-fragment reference + capped angle in stage 1 (`FASTDIA_S1_REF`) | 18,540 | 17,450 | 15,980 | ~197 s |

Real FDR at nominal 1%: 0.3-0.6% throughout. Each of the four gave +1.2-1.8% alone (seed noise), together +6.5-12%.
Run 01 only, on top of the four: cascade (refit on the remainder) 18,150; elution width 18,060; 18-model
stage-1 ensemble 18,430 (+70 s); stage-1b shallow trees (100 x 15) 17,760. Ratio models (CV RMS of log MS2/MS1 on
15.6k confident IDs, raw sd 0.68): linear 0.67, + composition 0.63, boosted trees 0.61.
Alex chose (2026-12-19) the four plus the ratio as defaults; `FASTDIA_S1_REF` stays opt-in.

## 2026-12-20: stage-2 top-3 peaks, network feature set, protein FDR

Same entrapment set-up (Arabidopsis, real 1%, mean of seeds 7 and 11). Baseline = 2026-12-19 defaults.

| Setting | Run 01 | Run 02 | Run 03 | Wall time |
|---|---|---|---|---|
| 2026-12-19 defaults | 18,380 | 17,250 | 15,980 | 183 s |
| network without matched counts and cross-candidate deltas, intensity scores back in | 18,650 | 17,420 | 16,130 | 195 s |
| + stage 2 on the top-3 peaks per precursor, handoff q 0.8 (**new defaults**) | 18,810 | 17,590 | 16,480 | 230 s |
| DIA-NN 2.7, same library, one run per search | 22,300 | 19,390 | 18,580 | 590 s |

Also tested on run 01 (no gain): correlations at 0.45x/0.2x ppm (`FASTDIA_TIGHT`, DIA-NN 1.7.12 idea) +0.2%;
top-3 at q 0.5 +0.8%; top-3 at q 1.0 out of memory (1.3M rows); minimum ppm 3 instead of 4: -2.7%; leaving
one feature group out of the network: no group clearly noise (detection -2.4%, fragment correlations -1.6%).
Note: `FASTDIA_NN_DROP` replaces `nn_exclude`, so these runs also had the intensity scores back in the network.

**Protein-group FDR.** At nominal 1% the real protein-group FDR was 0.9-1.4% (entrapment groups = groups of
Arabidopsis proteins only, r = 0.874 from library groups, groups explained by I/L-identical human peptides not
counted). Every false group had one precursor. Two fixes: decoys take their target's proteins (11% of predicted
decoys carried none and dropped out), and q-values are computed separately for one- and multi-precursor groups.
Real protein FDR now 0.78 / 0.20 / 0.82% with 3,555 / 3,165 / 3,155 groups (DIA-NN 0.56 / 0.81 / 1.00% with
3,848 / 3,716 / 3,630, same estimator).
