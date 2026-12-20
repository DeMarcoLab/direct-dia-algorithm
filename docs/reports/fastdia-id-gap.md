# Why fastdia finds fewer IDs than DIA-NN (HeLa 250 pg, 2026-12-16)

Follow-up to [fastdia-vs-diann-hela.md](fastdia-vs-diann-hela.md). Same run (HeLa_250pg_01, Exploris 480, 25 min,
8 x 51 m/z windows), same DIA-NN 2.7 predicted Swiss-Prot library, 1 % precursor FDR, 4 threads.
DIA-NN: 20,225 precursors. fastdia: 7,057.

## Where DIA-NN's 20,225 precursors go in fastdia

| What happens in fastdia | Precursors | Share |
|---|---:|---:|
| Right peak picked as best candidate, but scored too low | 17,080 | 84 % |
| A different peak picked (median 1.4 min away) | 2,392 | 12 % |
| No candidate at all | 753 | 4 % |

With the top-3 candidates instead of only the best one, 19,747 (98 %) of DIA-NN's precursors have a fastdia candidate
on the same peak (within 0.15 min). **So peak finding is not the problem. The problem is telling true peaks from decoys.**

## Ranked causes (each tested, IDs at 1 % FDR)

The experiments ran with competition off (fastdia's own result with competition off is 6,159) so that each change
stands alone. The rescoring is semi-supervised, 3-fold cross-validated by target/decoy pair, the same scheme as
mokapot/Percolator.

| # | Cause | Test | IDs gained | Recovers of the 13k gap |
|---|---|---|---:|---:|
| 1 | **MS2 features too weak at low abundance** | the rest of the gap after 2-5; see below | ~9,700 still missing | ~70 % (not yet fixed) |
| 2 | **No MS1 features** | 6 MS1 features (M0 intensity, ppm error, M1/M0 vs averagine, M0-M1 profile correlation, MS1 peak shape, scans with signal) | +2,549 (LDA), +2,494 (GBM) | ~19 % |
| 3 | **Linear classifier (LDA)** | gradient boosting on the same features | +1,615 (no MS1), +1,560 (with MS1) | ~12 % |
| 4 | Candidate competition | on vs off | +898 (it helps, keep it) | already in fastdia |
| 5 | RT calibration (147 calibration IDs, ±3 min window) | replace fastdia's RT curve with one fitted on DIA-NN's own IDs | +64 | < 1 % |
| 6 | Search settings | RT window 0.6/1/3 min, MS2 tol 4.7/10 ppm, 6/12 fragments, 1/3/6 candidates, LDA iterations, smoothing | best +110 (sigma 2) | < 1 % |

Steps 2 + 3 together: 6,312 (LDA, MS2 only) to **10,421** (GBM, MS2 + MS1), +65 %. 9,796 of those 10,421 (94 %)
are also DIA-NN IDs.

### 1. What is left: low-abundance precursors

Share of DIA-NN's IDs that fastdia (GBM + MS1) also finds, by DIA-NN's precursor quantity (quintiles):

| Quantity quintile | lowest | 2 | 3 | 4 | highest |
|---|---:|---:|---:|---:|---:|
| Found by fastdia | 7 % | 22 % | 49 % | 75 % | 95 % |

Median features of DIA-NN's IDs at the right peak (fastdia found vs missed) and of the best decoy candidate:

| Feature | found | missed | decoy |
|---|---:|---:|---:|
| fragments with signal at apex (of 12) | 7 | 4 | 2 |
| mean fragment correlation | 0.87 | 0.43 | 0.17 |
| fragments with r > 0.6 | 7 | 3 | 1 |
| library intensity fraction matched | 0.96 | 0.74 | 0.26 |
| apex / edge ratio (log) | 3.8 | 1.7 | 0.9 |
| MS1 M0 intensity (log) | 10.9 | 9.3 | 0 |

The missed ones sit between found and decoy on every feature. DIA-NN still calls them, so it pulls more evidence out
of the same spectra. From the published DIA-NN methods (Demichev 2020) the differences in this part are:

- **Many more scores per candidate** (dozens vs fastdia's 12), each fragment scored on its own: correlation with the
  best fragment's profile rather than the summed profile, per-fragment peak shape, and scores that skip fragments with
  interference.
- **Per-fragment elution profile and interference removal**: a fragment shared with another precursor is down-weighted
  instead of dragging the mean correlation down. At 250 pg with 51 m/z windows this matters a lot.
- **A neural-network ensemble** as the classifier (point 3 shows a non-linear model alone is worth ~+25 %).
- **Iterative refinement**: DIA-NN runs a first pass, re-calibrates (mass accuracy optimised to 5 ppm, scan window
  radius 5) and searches again. fastdia's calibration and peak width settings were checked in 5 and 6 and matter little
  here.

## What this means for fastdia (in line with docs/goals.md)

1. **Add MS1 features in the C++ engine** (`run.hpp` already has a TODO for an MS1 index). About +2,500 IDs, and it
   also fixes the FDR worry noted earlier (MS1 tells Met-ox variants apart).
2. **Replace LDA with a small non-linear classifier written in C++** (gradient-boosted trees or a small MLP; R1 rules
   out calling Python). About +1,600 IDs.
3. **Stronger per-fragment MS2 scores** (best-fragment correlation, interference down-weighting, more fragments in
   scoring than in selection). This is the biggest remaining piece and is a research step, not a parameter.
4. Not worth doing for IDs: retuning windows and tolerances; a better RT calibration.

Expected after 1 + 2: about 10,000-10,500 precursors in about the same ~40 s (MS1 extraction adds one pass over
MS1 spectra). Closing the rest needs 3.

## Caveats

- The classifier and MS1 tests ran in Python on fastdia's candidate dump (scikit-learn, pyteomics). That was only to
  measure the effect, in a scratch folder, and nothing of it is in the repository (R1, R3, R16).
- **R12: these gains are not yet checked with entrapment.** A stronger classifier can overfit and inflate IDs. 6 % of
  the new IDs are not DIA-NN IDs (3.5 % before). Before any of this goes into fastdia, it needs the
  Swiss-Prot + shuffled entrapment run, as for the scout.
- One run, one instrument, one load (250 pg). At higher loads the gap is probably smaller (95 % of the top
  quintile is already found).
- Wrong-peak (12 %) and no-candidate (4 %) cases were not chased further: with top-3 candidates nearly all are recovered
  once scoring gets better.

## Follow-up: Alex's ideas 2 and 3 (2026-12-16)

Alex proposed three MS2 ideas; 2 and 3 were tried together. Both were added as extra scores in C++ (the
experiment harness, same XIC extraction as `src/scoring.cpp`), on top of the MS1 features above:

- **Idea 2, co-elution against the cleanest fragment** (5 scores): reference = the fragment with the highest summed
  correlation with the others; mean of its top-3 correlations, library-weighted mean correlation, fragments with
  r > 0.6 and r > 0.8 against it, library intensity of the reference.
- **Idea 3, mass-error consistency** (4 scores), on the fragments that co-elute with the reference: pooled
  within-fragment ppm SD across the peak, fragments whose error stays within half the tolerance in every scan,
  mean |ppm|, ppm range over apex ± 1.

Cost: 6.5 s for 8.5 M candidates on 4 threads as a separate pass (it re-extracts the XICs; inside the engine it would
share them with scoring, so less).

Swiss-Prot library, precursors at 1 % FDR (3-fold CV, competition off):

| Scores | LDA | GBM |
|---|---:|---:|
| engine (12 MS2) | 6,312 | 7,927 |
| engine + ideas 2 + 3 (no MS1) | 6,821 | 8,289 |
| engine + MS1 | 8,861 | 10,421 |
| engine + MS1 + idea 2 | 9,404 | **11,022** |
| engine + MS1 + idea 3 | 8,897 | 10,302 |
| engine + MS1 + ideas 2 + 3 | 9,456 | 10,985 |

Share of DIA-NN's IDs found, by DIA-NN quantity fifth (lowest to highest): MS1 baseline 6 / 21 / 47 / 74 / 95 %,
with idea 2 7 / 24 / 51 / 79 / 96 %. Idea 2 helps the middle, not the faintest fifth.

**Entrapment** (Swiss-Prot + shuffled 1:1 library, same run, r = 1.05, combined estimator):

| Scores | IDs at 1 % | entrapment hits | estimated FDP |
|---|---:|---:|---:|
| fastdia today (engine LDA, competition off) | 5,120 | 59 | 2.3 % |
| engine + MS1, LDA | 6,726 | 72 | 2.1 % |
| engine + MS1, GBM | 8,004 | 65 | 1.6 % |
| engine + MS1 + idea 2, LDA | 7,094 | 66 | 1.8 % |
| engine + MS1 + idea 2, GBM | 7,938 | 84 | 2.1 % |

Reading:

- **Idea 3 adds nothing** (-1 % to +1 %). The existing mean-|ppm| score already carries what it measures at this
  tolerance (±4.7 ppm).
- **Idea 2 is a modest gain, +5-6 %, not the big step.** With LDA it holds up under entrapment (+5 % IDs, FDP 2.1 to
  1.8 %). With GBM it does not: on the doubled library it gives no more IDs and a higher FDP. With 60-85 entrapment
  hits per row the FDP estimates are ±0.25 points, so the GBM difference may be noise.
- **Every variant, including today's fastdia, is above 1 % real FDP** (1.6-2.3 %), while DIA-NN measured 0.48 % on
  the same entrapment. This is a separate problem and comes before chasing more IDs: at an honest 1 % all counts above
  would drop. Likely causes to check: decoys that are easier to reject than real false targets, and the target/decoy
  competition per precursor rather than per peak group.
- Most of the gap to DIA-NN is still in the faintest 40 % of precursors, and neither idea reaches it.

Suggested next steps: (1) find why the real FDP is about 2x the nominal one; (2) MS1 features in C++; (3) idea 2 in
C++ if we keep LDA; (4) idea 1 (smoothing + wider scoring window) aimed at the faint precursors.

## Protein / gene-level entrapment, and idea 1 (2026-12-16)

### Is DIA-NN's FDR real?

Same Swiss-Prot + shuffled (1:1) search with DIA-NN 2.7, one run, combined estimator:

| Level (DIA-NN) | Reported at 1 % | Entrapment only | Estimated FDP |
|---|---:|---:|---:|
| Precursor (`Q.Value`) | 19,882 | 49 | 0.49 % |
| Peptide | 19,565 | 49 | 0.50 % |
| Protein group (`PG.Q.Value` and `Q.Value`) | 3,835 | 11 | 0.57 % |
| Gene (`GG.Q.Value` and `Q.Value`) | 3,833 | 11 | 0.57 % |
| Gene, taken from precursors at 1 % without a protein q filter | 3,994 | 47 | 2.35 % |

| Level (fastdia today, competition on) | Reported at 1 % | Entrapment only | Estimated FDP |
|---|---:|---:|---:|
| Precursor | 5,781 | 59 | 2.0 % |
| Protein / gene (from precursors, fastdia has no protein FDR) | 2,064 | 59 | 5.7 % |

So on this run DIA-NN holds 1 % at every level when its protein/gene q-values are used, and **the protein-level q
filter matters**: without it DIA-NN's gene list is at 2.35 %. Wen et al. 2025 found DIA-NN's protein-level FDR
too high on most of their datasets with older versions; this one run does not show that for 2.7, but it is one
run and 11 entrapment proteins. fastdia needs a protein/gene-level FDR (it has none: R9-R11 only cover the scout
gate) and a fix for its precursor-level calibration.

### Idea 1: smoothed traces, wider window, sub-cycle apex

7 more C++ scores: Gaussian-smoothed (σ = 1 cycle) fragment XICs over ±5 cycles (scoring uses raw ±3 today); mean
correlation with the summed smoothed trace and the count above 0.6; the best-fragment scores of idea 2 on the smoothed
traces; apex/edge ratio; |sub-cycle apex (parabolic) - expected RT|; peak width at half height. Cost as a separate
pass: about 10 s more for 8.5 M candidates.

| Scores (all with MS1) | Swiss-Prot, LDA | Swiss-Prot, GBM | Entrapment LDA: IDs / FDP | Entrapment GBM: IDs / FDP |
|---|---:|---:|---:|---:|
| baseline | 8,861 | 10,421 | 6,726 / 2.1 % | 8,004 / 1.6 % |
| + idea 1 | 8,626 | 10,234 | 6,968 / 2.3 % | 7,726 / 2.1 % |
| + idea 2 | 9,404 | 11,022 | 7,094 / 1.8 % | 7,938 / 2.1 % |
| + ideas 1 + 2 | 9,409 | 11,106 | 7,311 / 1.8 % | 8,213 / 2.0 % |

Idea 1 adds nothing on its own and little next to idea 2 (+1 %). With 65-85 entrapment hits per row, differences
under ~0.3 points of FDP are noise.

**Conclusion of ideas 1-3:** at most +5-7 % precursors, mostly from idea 2, and not in the faintest fifth. None of
them is the missing piece. What the tests do show consistently: fastdia's real precursor FDR is ~2x nominal in
every variant, and its gene list has no protein-level FDR. Those two come first; the next ID experiment worth doing
is a per-scan spectrum match (matched filter against the predicted spectrum), see the thread discussion.

## Protein FDR added, and why the precursor FDR is ~2x (2026-12-16)

### Protein/gene-level FDR (R17)

fastdia now reports `protein_group`, `pg_qvalue`, `genes`, `gg_qvalue` (picked target-decoy on each group's best
precursor, see [usage.md](../usage.md#report-columns)). Same HeLa run, Swiss-Prot + shuffled entrapment:

| fastdia | Reported at 1 % | Entrapment only | Estimated FDP |
|---|---:|---:|---:|
| precursors | 5,781 | 59 | 2.0 % |
| protein groups, union of precursor IDs (before) | 2,064 | 59 | 5.7 % |
| protein groups, `pg_qvalue` and `qvalue` | 1,793 | 23 | 2.6 % |
| genes, `gg_qvalue` and `qvalue` | 1,792 | 23 | 2.6 % |

Swiss-Prot only (no entrapment): 7,057 precursors, 2,007 protein groups, 2,006 genes at 1 %. The protein filter
removes most of the inflation; what is left comes from the precursor scores (next section).

### Why the precursor FDR is ~2x

Shuffled (known false) precursors that pass each q cut-off, divided by what the decoys predict:

| q cut-off | 0.5 % | 1 % | 2 % | 5 % | 10 % | 30 % | all |
|---|---:|---:|---:|---:|---:|---:|---:|
| ratio | 2.15 | 2.25 | 2.06 | 1.68 | 1.51 | 1.16 | 1.02 |

The decoys model the bulk of false targets, but not the best-scoring ones. Checked and ruled out:

- classifier overfitting: 3-fold cross-validated LDA and GBM give the same ~2 %;
- the competition step (2.3 % off, 2.0 % on) and DIA window coverage (65 % of targets and decoys alike);
- false hits borrowing fragments from co-eluting real IDs: decoy hits at 1 % have as many of their top-12 fragments
  matching a co-eluting real ID (11 %) as entrapment hits (10 %).

**Test with different decoys.** Half of the shuffled peptides (chosen by a hash of the sequence) were used as decoys
and the other half as entrapment. Unlike fastdia's decoys, these have their own DIA-NN-predicted spectra and RT.
The decoy count was scaled to the size of the target pool. Result (engine features only):

| Decoys | Classifier | Precursors at 1 % | Estimated FDP |
|---|---|---:|---:|
| fastdia's (mutated target, target spectrum and RT) | LDA | 5,120 | 2.3 % |
| shuffled peptides with their own prediction | LDA | 3,483 | 1.2 % |
| shuffled peptides with their own prediction | GBM | 5,069 | 1.0 % |

With decoys that have their own prediction, the 1 % is held. So the cause is most likely **the decoys**: fastdia
mutates two residues and moves the target's predicted intensities and RT onto the mutated sequence
(`src/library.cpp:277`), and at the top of the score range those decoys are easier to reject than real false
peptides, which have spectra and RT predicted for their own sequence. Caveat: decoys and entrapment came from the
same shuffled set here, so their agreement is partly by construction; what the test shows is that fastdia's mutated
decoys are the odd one out. DIA-NN also uses mutated decoys and gets 0.49 %, so how it builds their spectra probably
differs (not documented in detail; not checked).

**Suggested fix:** predict the decoys too. Make a decoy FASTA (shuffled or reversed proteins, C-terminal K/R kept),
have DIA-NN predict it in the same step as the targets (R7: DIA-NN stays the only predictor), and import it as the
decoy set. Cost: the one-time prediction and import per FASTA roughly double. Expect fewer IDs at a real 1 % than
today's counts, which are at a real ~2 %.

## Decoys: cheaper fixes (B) vs predicted decoys (A) (2026-12-16)

Same entrapment library and run, engine as shipped (LDA, competition on). Real FDR from entrapment at a reported 1 %.

| Decoys | Precursors at 1 % | Entrapment hits | Precursor FDP | Gene FDP (`gg_qvalue`) |
|---|---:|---:|---:|---:|
| mutated (today) | 5,631 | 57 | 2.0 % | 3.2 % |
| B: mutated, RT of another precursor | 5,755 | 70 | 2.4 % | 3.5 % |
| B: mutated, intensities shuffled | 6,573 | 92 | 2.7 % | 3.4 % |
| B: pseudo-reversed | 6,501 | 100 | 3.0 % | 4.1 % |
| B: pseudo-reversed, own RT and shuffled intensities | 7,189 | 158 | 4.3 % | 6.3 % |
| **A: shuffled FASTA predicted by DIA-NN** | **4,820** | **31** | **1.3 %** | **1.1 %** |

Every cheap change made the decoys easier to reject (more IDs, higher real FDR). Decoys predicted by DIA-NN from a
shuffled FASTA hold the 1 % within the noise of 31 entrapment hits. fastdia now uses them by default (R18,
`--decoys predicted`, usage.md section 4).
