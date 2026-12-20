# Proposal: a pretrained HeLa network for QC and fast HeLa searches

Status (2026-12-20): **code written, not yet run on real data.** Alex chose the goal ("a fully analyzed Hela
digest run within seconds, as we use this to evaluate how is the mass spec doing") and the R7 exception (goals
R7a). `fastdia qc`, `fastdia subset-lib` and `tools/qc/` implement L1 (QC metrics, reference z-scores, flags) and
L2 (panel library + frozen scorer) together; usage in [usage.md](../usage.md) section 10. Tested only on simulated
runs. Training on real runs waits for Alex's data and OK. Written 2026-12-20 from Alex's idea:

> as long as we know we run hela digest, the gradient should not matter [...] the inference would be super quick
> and cheap after enough training. i would have as input the raw files from let's say 500 runs and the results from
> spectronaut/diann/fastdia. the network should find the results from the raw files

## 1. Short answer

The idea is sound, and someone has already shown a version of it works: **DIA-BERT** (Nat Commun 2025) pretrained a
scoring network on 952 public DIA files, labelled with DIA-NN and Spectronaut results and DIA-NN decoys, and reports
22 % more precursors than DIA-NN with a library, and 56 % more library-free, at controlled FDR. A HeLa-only version is
an easier problem than theirs, because the peptide universe is fixed and well known.

Three things need care:

1. **The gradient does matter, but it can be normalised** (section 2). It changes peak width, interference and which
   peptides are visible, not the peptides themselves.
2. **"Find the results" must not mean "reproduce the tools' list".** A network that only imitates DIA-NN cannot beat
   it and has no FDR of its own. It has to be a *scorer* whose output still goes through target-decoy q-values and the
   entrapment check (G2, R12).
3. **R7 forbids training inside fastdia** (section 6). Recommended: build it as a separate model in `tools/qc/` with
   C++ inference, and decide later whether to amend R7.

## 2. Does the gradient matter?

The library already does not depend on the gradient (R8): RT is relative and calibrated per run. What a gradient
change still alters is:

| Changes with gradient | Effect on a pretrained net | Handling |
|---|---|---|
| Peak width in seconds and in cycles | Trace shapes look wider or narrower | Resample traces to a fixed number of points per expected peak width (fastdia already measures width per run) |
| Co-elution density (short gradient = more interference) | More shared fragments, worse correlations | Give the net the gradient length and measured peak width as inputs; train on every gradient we use |
| Which peptides are detectable | Fewer, lower-signal IDs on short gradients | Labels come per run, so this is learned, not assumed |
| Absolute RT | None after calibration | Per-run iRT calibration, as now |

Other factors matter **more** than the gradient and must be inputs or kept fixed: **sample load** (Alex's test runs
are 250 pg, near single-cell; a model trained on 200 ng QC runs will not transfer), **instrument** (Exploris vs Astral
vs timsTOF), **DIA window scheme**, **FAIMS** and **resolution**. DIA-BERT says its model is tuned for Orbitrap data
and is not recommended for timsTOF or TripleTOF, which shows how strong the instrument effect is.

## 3. Three levels of "find the results from the raw files"

### L1. Run-level QC predictor (recommended first)

- **Input:** a fixed **anchor panel** of ~2-5k HeLa precursors that are seen in nearly every run, extracted from the
  raw file with fastdia's existing extraction, plus run summaries (TIC, MS1/MS2 signal, mass error, RT shift, peak
  width, cycle time).
- **Output:** predicted precursor, peptide and protein counts that DIA-NN would report, plus flags (mass calibration
  drift, RT shift, broad peaks, low spray, carry-over).
- **Model:** small gradient-boosted trees or an MLP. Seconds per run.
- **Labels:** DIA-NN (and Spectronaut) results on the training runs.
- **Why first:** it is the actual QC use case, it is cheap, it does not claim identifications, so it raises no FDR
  question, and it tells us quickly whether 500 runs carry enough signal.

### L2. Pretrained HeLa precursor scorer (Alex's main idea)

- **Library:** a fixed HeLa precursor universe (union of confident IDs across the 500 runs), with empirical RT.
- **Search:** fastdia extraction in narrow, calibrated RT windows, then a **frozen** network scores each candidate
  peak. No per-run classifier training, no second pass.
- **FDR:** decoys go through exactly the same extraction and the same network; q-values by target-decoy competition
  per run; protein FDR as now; entrapment (R12) before any number is trusted.
- **Evidence it can work:** DIA-BERT (above). Our own earlier test of a trace network trained on DIA-NN∩Spectronaut
  labels (`tools/diagnostics/rich_net.py`, PR 5/7) got 14.4k vs fastdia's 14.8k, but it was trained on **2 runs**.
  500 runs is ~250x more data, which is the regime where DIA-BERT saw gains.
- **Where the time goes:** extraction cost stays; the saving is the per-run stage-1/stage-2 training and second pass.
  We have not measured how much of the current ~230 s that is, so no speed claim yet.

### L3. End-to-end, raw spectra in, ID list out

Not recommended. Each run is GBs of spectra, the net would have no decoy control, and there is no way to check why it
calls an ID. L2 gets the benefit with extraction as a fixed front end.

## 4. Labels, and the traps

- **Positives:** precursors that DIA-NN **and** Spectronaut report at 1 % (optionally fastdia too), at their reported
  peak. Disagreements are dropped from training or down-weighted.
- **Negatives:** **decoys**, scored at their best peak. Not "targets the tools missed": many of those are real and
  low-abundance, which is exactly the sensitivity we want to gain.
- **No identity leakage:** the net must not see the precursor's sequence, ID or how often it was seen in other runs.
  If it does, it learns "this peptide is usually in HeLa", which decoys never have, and the q-values become
  meaningless. It sees only signal (traces, mass errors, spectra vs library, RT deviation).
- **Target/decoy symmetry (main technical risk):** anything the empirical library gives targets (real RT, real fragment
  intensities) must be given to decoys in an equivalent form. We already saw that easier decoys roughly doubled the
  real FDR (memory of 2026-12-16: mutated decoys 2 %, predicted decoys ~1.2 %). The entrapment proteome entries need
  the same treatment. This is settled only by entrapment (R12), so it is a go/no-go gate in the pilot.
- **Splits:** by run, and one instrument or one month held out completely, so the test reflects a new day on the
  instrument, not a memorised one.

## 5. Data and compute (estimates, not measured)

| Item | Estimate |
|---|---|
| Runs | 500 HeLa DIA runs from Alex's instruments (Alex, 2026-12-20: mostly Exploris 480 at 250 pg, some at higher loads such as 1 ng, some Astral Zoom, with more Astral Zoom runs coming next month). Public HeLa sets exist but the large one (PXD042233, 7,444 runs) is almost all DDA, so it does not fit. |
| Metadata per run | instrument, gradient length, load, window scheme, FAIMS CV, date, column |
| Conversion | ThermoRawFileParser `-f=2` (indexed mzML), as now; ~1-3 GB per mzML, so 0.5-1.5 TB |
| DIA-NN labels | ~590 s per run on 4 cores today, about 82 h for 500 runs on one 4-core box; about 5 h on a 64-core machine running 16 jobs |
| Spectronaut labels | run by Alex (licence, Windows) |
| Training set | ~20k positives and ~20k+ decoys per run, so ~20-25 M examples for L2 |
| Hardware (Alex) | Windows workstation, i9 with 36 threads, NVIDIA A6000 (48 GB); or the lab cluster through Slurm |
| Training | L1: minutes on CPU. L2: hours on the A6000 |
| Inference | L1: seconds per run. L2: extraction + one forward pass per candidate; C++ MLP inference already exists in fastdia |

## 6. How this fits docs/goals.md

| Rule | Fit | Proposal |
|---|---|---|
| **R7** "No predictor of our own, no training" | **Conflicts** if the network lives inside the fastdia search | Keep it outside the search: training in Python in `tools/qc/` (allowed as a helper by R3), weights shipped as a file, inference in C++ behind an opt-in flag. If L2 beats the per-run classifier, amend R7 then (new rule: "frozen pretrained scoring models are allowed if the training data, labels and entrapment result are documented"). PR 8 (AlphaPeptDeep inside fastdia) already moves R7 for predictors; this would be the scoring side. |
| **R2** no required dependencies | Fits | Inference is a small net in plain C++; PyTorch only in the training environment (`environment.yml`, R16) |
| **R6** no DIA-NN code | Fits | DIA-NN and Spectronaut **outputs** are labels, not code. Worth checking the Spectronaut licence on using its reports as training data. |
| **G2 / R10-R12** FDR | Fits only with the decoy and entrapment rules in section 4 | Entrapment is a gate, not a follow-up |
| **R13** DIA-NN comparison | Fits | Held-out runs are compared with `compare_with_diann.py` |
| **G1** speed | L2 could remove per-run training; L1 is a new use (QC), not a search speed-up | Flagged: L1 is outside G1 as written |

## 7. Plan with go/no-go gates (each step needs Alex's OK)

1. **Decide** the questions in section 8. No compute.
2. **Pilot, 40 runs** (30 train, 10 test, Exploris 480 only, 250 pg and 1 ng mixed with load as an input; DIA-NN labelling as a Slurm array job): DIA-NN labels, L1 model, L2 scorer.
   - L1 go: predicted precursor count within ~5 % of DIA-NN on held-out runs, and flags catch known bad runs.
   - L2 go: on held-out runs, more precursors than fastdia's current classifier at **real** 1 % (Arabidopsis
     entrapment), and real FDR ≤ 1 % at precursor and protein level.
3. **Scale to 500 runs** only if the pilot passes; add Spectronaut labels. Instrument is a model input; the incoming Astral Zoom runs are the natural held-out test (does an Exploris-heavy model transfer, or does Astral need its own fine-tune?).
4. **Integrate**: `fastdia qc <run.mzML>` (L1) and `--scorer pretrained-hela` (L2), opt-in; update usage.md and
   goals.md.

## 8. Questions for Alex

1. Is the goal **instrument QC** (pass/fail, "this run looks 20 % low") or **fast HeLa IDs** with full numbers, or both?
2. ~~Where do the runs come from?~~ Answered: Alex's Exploris 480 (mostly 250 pg, some ~1 ng) and Astral Zoom. Still
   open: do gradient and window scheme vary between runs?
3. Separate QC tool first (recommended), or amend R7 now?
4. ~~GPU?~~ Answered: A6000 workstation or Slurm cluster.

## 9. First pilot: 3 HeLa runs, leave-one-out (2026-12-20)

Alex approved a first try on the three HeLa 250 pg runs (Exploris 480, FAIMS, 25 min) to measure speed on real
files and test the plumbing. **Two training runs are far too few to judge the accuracy of a pretrained model**;
the numbers below are a plumbing and speed check.

Setup: library = human Swiss-Prot + Arabidopsis (entrapment), predicted by DIA-NN 2.7 with predicted decoys
(4.1 M precursors). Labels = DIA-NN 2.7 (same library, 3 runs) ∩ Spectronaut (Alex's batch report). Per fold: panel =
precursors DIA-NN reported in either training run (~21-22k), observed RT scaled per run; plus as many
Arabidopsis-only precursors (predicted RT) for entrapment; model trained on the 2 runs (48 features, 64-32 MLP,
20 epochs), tested on the third. 4 threads, cloud VM.

| Test run | 01 | 02 | 03 |
|---|---|---|---|
| DIA-NN, full library | 19,905 | 18,634 | 17,216 |
| DIA-NN IDs that are in the panel | 17,354 | 17,029 | 16,157 |
| fastdia `search`, full library (human) | 16,869 (200 s) | 15,939 (199 s) | 14,526 (190 s) |
| `fastdia qc`, per-run classifiers on the panel | 18,563 (26 s) | 18,522 (28 s) | 17,966 (28 s) |
| **`fastdia qc`, frozen model** (human) | **17,737 (7.9 s)** | **17,441 (8.1 s)** | **16,902 (8.0 s)** |
| Frozen: entrapment FDP at 1 % (precursors) | 0.53 % | 0.50 % | 0.52 % |
| Frozen: shared with DIA-NN | 16,375 | 15,894 | 15,112 |

Timing of the frozen run: read + index 0.2-0.3 s, **calibration 6.4-6.6 s**, selection + scoring 0.9 s, frozen
classification ~0.3 s. The per-run classifiers take 18-21 s on the same panel; the frozen model removes that.
Calibration is now ~80 % of the time.

What this shows and does not show:

- Speed: a full HeLa run in ~8 s on 4 cores, end to end, vs ~200 s for the normal fastdia search and ~10 min for
  DIA-NN here. With empirical RT, calibration could start narrow and be cut further.
- IDs: the frozen model (2 training runs) gives 4-6 % fewer precursors than per-run classifiers on the same panel,
  as expected with so little training data; whether ~40-500 runs close or reverse that gap is the open question.
  The panel caps IDs at precursors seen before (by design for QC).
- Precursor FDR: entrapment at 0.5 % for 1 % nominal. Caveat: the Arabidopsis precursors have predicted RT while
  the human panel has empirical RT, so they may be easier to reject than a real absent HeLa precursor; the real
  FDR could be higher than this estimate.
- **Protein level is not yet trustworthy in QC mode**: 4.5k protein groups at 1 % vs 3.2-3.6k for the full search,
  with 0.8-1.0 % of the reported groups Arabidopsis-only, so the real protein FDR is at or above 1 % (against the
  rule that it never exceeds 1 %). The panel pre-selects proteins, which the picked protein FDR does not expect.
  To fix before protein counts are used for QC.
- Fixed during the pilot: DIA-NN 2.x writes the library iRT in its report's iRT column (identical in every run),
  so the panel now uses observed RT scaled per run (frozen IDs 15.9-17.0k with the library iRT, 16.9-17.7k with observed RT);
  Spectronaut decoy rows are now dropped from labels.

## References

- DIA-BERT: pre-trained end-to-end transformer models for enhanced DIA proteomics data analysis. Nat Commun 16 (2025).
  https://pmc.ncbi.nlm.nih.gov/articles/PMC11997033 , code https://github.com/guomics-lab/DIA-BERT
- Mass spectrometry-based proteomics data from thousands of HeLa control samples. Sci Data (2024), PRIDE PXD042233.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC10806275/
- Wen et al., entrapment for FDR assessment, Nat Methods 2025 (as in R12).
