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
