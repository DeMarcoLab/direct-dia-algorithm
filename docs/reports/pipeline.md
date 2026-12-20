# Direct-DIA search, step by step

Each step has the same shape:

- **Goal**: what the step must achieve, independent of any tool.
- **DIA-NN**: what is publicly known.
- **AlphaDIA**: what the code does, with the file that does it.
- **Cost**: rough scaling and whether it is a hotspot (details in [hotspots.md](hotspots.md)).

Notation: `P` = number of precursors in the library (targets + decoys), `F` = fragments used per precursor,
`W` = RT window in DIA cycles, `C` = candidate peak groups kept per precursor, `N_runs` = raw files.

Tags: **[code]** AlphaDIA source, **[paper]** publication, **[docs]** DIA-NN README/notes,
**[inferred]**, **[guess]**. See the [README](../../README.md#how-to-read-the-claims).

---

## Stage A: build the search space (once per experiment)

### 1. In-silico digestion: FASTA → precursor list

**Goal.** Enumerate every peptide the enzyme can produce, apply fixed and variable modifications, and expand to
precursor charge states, keeping only precursors whose m/z the DIA method actually isolates.

**DIA-NN.** Digests the FASTA with the chosen protease, missed cleavages, peptide length, charge and m/z range,
fixed and variable mods, and max variable mods per peptide. A human tryptic digest is about 5 million precursors
for charges 1 to 4 **[docs]**. The README advises restricting the precursor m/z range to the DIA isolation range and
keeping variable mods to a minimum, because "the time to search a file with a large library is approximately
proportional to the size of the library" **[docs]**.

**AlphaDIA.** `FastaDigest` in [`libtransform/fasta_digest.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/libtransform/fasta_digest.py),
called from `SearchStep.load_library` in [`search_step.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/search_step.py) **[code]**.
Defaults in [`constants/default.yaml`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/constants/default.yaml): trypsin, 1 missed cleavage,
length 7 to 35, charge 2 to 4, precursor m/z 400 to 1200, fixed Carbamidomethyl@C, variable
Oxidation@M and Acetyl@Protein_N-term, max 2 variable mods **[code]**. Digestion itself is done by AlphaBase.

**Cost.** Linear in proteome size; seconds to minutes. Not a hotspot, but **its settings set `P`, which
multiplies every later per-run step** **[inferred]**.

### 2. Property prediction: RT, ion mobility, fragment spectrum

**Goal.** For each precursor, predict its retention time, its ion mobility (timsTOF only) and the relative
intensities of its fragment ions (b/y, charge 1 to 2).

**DIA-NN.** Deep-learning predictors for spectra, RT and IM, built into the binary; output is a
`.predicted.speclib` that can be reused for every experiment with the same organism **[docs]**. "Library
generation typically completes in under 2 minutes per million precursors on a modern 16-core desktop CPU" **[docs]**.
2.3.0 added `--light-models` for about 10x faster prediction **[docs]**. The original 2020 version used an MS
Simulator-style fragment model and a linear RT model **[paper]**. Models can be fine-tuned on user data **[docs]**.

**AlphaDIA.** `PeptDeepPrediction` in [`libtransform/prediction.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/libtransform/prediction.py)
wraps AlphaPeptDeep (PyTorch, GPU optional) for MS2, RT, IM and optionally charge **[code]**. Then
`PrecursorInitializer`, `AnnotateFasta`, `IsotopeGenerator(n_isotopes=4)` and `RTNormalization` in
[`libtransform/harmonize.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/libtransform/harmonize.py) **[code]**. An optional **transfer
step** first searches the data, fine-tunes the PeptDeep models on the identifications and predicts again
([`search_plan.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/search_plan.py), [`transferlearning/train.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/transferlearning/train.py)) **[code]**.

**Cost.** Linear in `P`, neural-network inference. Runs once and can be cached and reused across experiments, so it
is not a per-run hotspot **[inferred]**.

### 3. Decoy generation

**Goal.** For every target, make a decoy that looks like a peptide but cannot be in the sample, so the rate at which
decoys score well estimates the false discovery rate.

**DIA-NN.** Default decoys mutate residues next to the termini with a fixed substitution pattern
(`GAVLIFMPWSCTYHKRQEND` → `LLLVVLLLLTSSSSLLNDQE`) and shift fragment m/z accordingly; pseudo-reverse is an
option **[paper]**. The 2.0 "Proteoforms" scoring mode mutates a single residue, giving decoys that share many
fragment masses with the target but differ in precursor mass **[docs]**.

**AlphaDIA.** `DecoyGenerator` in [`libtransform/decoy.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/libtransform/decoy.py), default
`decoy_type: diann` (a DIA-NN-style mutation decoy), alternatives `diann_inner` and `pseudo_reverse` **[code]**.

**Cost.** Doubles `P`. Cheap to make, but **every per-run step pays for the decoys too** **[inferred]**.

### 4. Flatten and index the library

**Goal.** Store precursors and fragments in flat arrays sorted for fast lookup, keep only the top-k fragments.

**DIA-NN.** Its own binary `.speclib`; about 0.5 GB RAM per million precursors **[docs]**.

**AlphaDIA.** `FlattenLibrary` in [`libtransform/flatten.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/libtransform/flatten.py) keeps the
top 12 fragments (`top_k_fragments_selection` / `_scoring`) above `min_fragment_intensity` **[code]**. The
Rust backend then converts it into `SpecLibFlat` (`RustSpectralLibrary.from_speclib` in
[`workflow/peptidecentric/rust/library.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/workflow/peptidecentric/rust/library.py)) **[code]**.
Per run, `for_run` drops precursors outside the run's isolation m/z range and rescales library RT to the run's RT
range **[code]**.

---

## Stage B: per-run search (repeated for every raw file)

The orchestration of one run is `SearchStep._process_raw_file` in [`search_step.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/search_step.py):
`load` → `search_parameter_optimization` → `extraction` → optional requantification **[code]**.

### 5. Load raw data and transpose it

**Goal.** Make "all intensities of m/z X in isolation window Y over time" a contiguous read, since every later step
asks exactly that question millions of times.

**DIA-NN.** Reads vendor raw files, mzML, and its own pre-converted `.dia` format; the README recommends converting
to `.dia` on a fast local disk for speed **[docs]**. Internal layout not public **[guess: some m/z-sorted index per
window]**.

**AlphaDIA.** AlphaRaw / AlphaTims readers in [`raw_data/`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/raw_data) **[code]**. The Rust
`DIAData` then transposes the run: per MS2 isolation window, peaks are binned onto a global 1-ppm m/z grid
(150 to 2000 m/z, ~2.6 M bins) and sorted by (m/z bin, cycle), with a `slice_starts` array so one XIC is one
slice. MS1 scans get their own structure. Explained in
[`src/dia_data/DOCS.md`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/dia_data/DOCS.md) **[code]**. The Rust backend does not yet support timsTOF;
timsTOF goes through the older Python/Numba backend **[code]**.

**Cost.** Linear in raw file size; done once per run. Memory-bound **[inferred]**.

### 6. Calibration and parameter optimisation

**Goal.** Before the full search, learn this run's (a) RT mapping from library RT to observed RT, (b) MS1 and MS2
mass error, (c) IM mapping, and (d) the tolerances (RT window, ppm windows) to use. Tighter tolerances make the main
search both faster and more specific.

**DIA-NN.** Automatic mass correction and RT window; no RT standards needed **[paper]**. MS1/MS2 accuracy are taken
from instrument metadata when available, otherwise optimised on the first run; the scan window (peak width in
cycles) is optimised on the first run and reused for all runs unless "Unrelated runs" is set **[docs]**. Calibration
starts with a wide "calibration mass accuracy" that an internal check may tighten; fixing it at 25 ppm speeds things
up **[docs]**. A small "calibration library" (`--ref`) can be used instead of the full library **[docs]**.
2.8.0: "much faster calibration with large predicted libraries" **[docs]**. Exactly which precursors and how many
iterations are used is not public **[guess: a subset of the library searched repeatedly with shrinking tolerances,
similar in spirit to AlphaDIA's]**.

**AlphaDIA.** `OptimizationHandler.search_parameter_optimization` in
[`workflow/peptidecentric/optimization_handler.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/workflow/peptidecentric/optimization_handler.py)
**[code]**:
1. Start with wide tolerances from `search_initial` (30 ppm MS1/MS2, RT tolerance 0.5 of the gradient length, IM 0.1 1/K0).
2. Search an **optimization lock**: a growing subset of elution groups, batch sizes 1000 × 2^step
   ([`workflow/optimizers/optimization_lock.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/workflow/optimizers/optimization_lock.py)).
3. Run steps 7 to 9 on that subset (with a smaller "Calibration" feature set), keep 1 % FDR hits.
4. Fit LOESS calibration curves for RT, m/z and IM on the hits
   ([`calibration/estimator.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/calibration/estimator.py), numerics in Rust
   [`src/calibration/loess.rs`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/calibration/loess.rs)).
5. Set each tolerance to a multiple of a quantile of the calibrated residuals; phases **expand → warm-up →
   converge**; stop when tolerances change less than a threshold, IDs drop, or `max_steps` (20) is hit.
6. Main search uses the best checkpoint's tolerances, plus a Student-t RT prior around the calibrated RT.

**Cost.** Runs the search on a subset, several times. Roughly constant per run (does not grow much with `P`), but can
be a large share of total time for short runs or small libraries **[inferred]**.

### 7. Candidate peak-group selection (the core search)

**Goal.** For each precursor, find the few RT positions where its fragments co-elute in the predicted ratios. This is
the step that "looks at the data" for every query.

**DIA-NN.** For each target and decoy, extract chromatograms of the precursor and fragments and find putative elution
peaks near the expected RT **[paper]**. For each peak, the "best" fragment is the one among the top-6 library fragments
whose profile correlates best with the others; it becomes the reference elution profile **[paper]**. "Speed: peak
filtering" controls how many candidate peaks are kept; the Ultra-fast mode is "up to 5x faster" with fewer IDs
**[docs]**. "Speed: RT/IM filtering" (Tight/Balanced/Relaxed) controls how far from the aligned predicted RT/IM peaks
may be **[docs]**. **InfinDIA** (2.3+) replaces this as a pre-search for huge spaces: "a novel spectral representation
that allows peptides to be scored against all the spectra in a run at very high throughput", hundreds of millions of
targets per minute on Orbitrap/Astral, much slower on PASEF **[docs]**. Its algorithm is not published
**[guess: a spectrum-centric index, i.e. spectra → fragment m/z buckets, scored by counting/weighting shared fragments,
the reverse of the peptide-centric loop; this is how fragment-index search engines such as MSFragger reach such rates]**.

**AlphaDIA.** `PeakGroupSelection` → `search_generic` in
[`src/peak_group_selection/algorithm.rs`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/peak_group_selection/algorithm.rs) **[code]**. Per precursor, in
parallel (Rayon):
1. RT window: cycles within the calibrated RT ± tolerance (`rt_index.get_cycle_idx_limits`).
2. Build a **dense XIC matrix** `F × W`: top-12 fragments (y1, b1/b2, y2 filtered out) summed within the MS2 ppm
   tolerance, in the isolation window(s) containing the precursor
   ([`src/dense_xic_observation/mod.rs`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/dense_xic_observation/mod.rs)).
3. **Smooth** each XIC by convolution with a Gaussian kernel whose width comes from the calibrated peak FWHM
   ([`src/kernel/mod.rs`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/kernel/mod.rs), SIMD in [`src/convolution/`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/convolution)).
4. **Score each cycle**: `score[t] = Σ_f w_f · ln(1 + xic_f[t])`, `w_f` = library intensity
   ([`src/score/`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/score), `axis_log_dot_product`), plus a Student-t RT log-prior.
5. Take local maxima, keep the top `C` that are separated by a valley (`separate_peaks`); `C = 1` during calibration
   (`search_initial.num_candidates`) and `C = 3` in the main search (`search.target_num_candidates`, set in
   [`peptidecentric.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/workflow/peptidecentric/peptidecentric.py)). Each candidate is an apex cycle ± `quant_window` (3) cycles.

AlphaDIA calls this "feature-free" search: no MS1 feature detection, the library drives the extraction
**[paper]**. The older Python/Numba backend (still used for timsTOF) does the same with a 2-D (RT × IM) kernel and
FFT convolution ([`search/python/selection/`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/search/python/selection)) **[code]**.

**Cost.** `O(P × F × W)` reads of the transposed data plus the convolution. **Hotspot #1.** Memory-access
bound **[inferred]**. See [hotspots.md](hotspots.md).

### 8. Candidate scoring (feature extraction)

**Goal.** For each candidate, compute the evidence a classifier needs to separate true from false matches.

**DIA-NN.** About 70 scores in the 2020 paper (73 in the published version), grouped as: MS2 fragment co-elution (18),
MS1 co-elution (3), isotopologue co-elution (11), total signal (1), relative fragment intensities vs library (7), MS2
mass accuracy (6), RT (2), elution-profile shape (5), presence of other putative peaks (2), library characteristics of
the precursor (14) **[paper]**. Version 2.x likely has more **[guess]**. Enterprise "Knowledge base" adds scores from
similarity to external data **[docs]**.

**AlphaDIA.** `PeakGroupScoring` in [`src/peak_group_scoring/algorithm.rs`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/peak_group_scoring/algorithm.rs)
**[code]**. Feature blocks ([`feature_set.rs`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/peak_group_scoring/feature_set.rs)): **Core** (selection score,
fragment-profile correlations, hyperscores, mass error, RT error, longest b/y series, FWHM, ...), **IonCoverage**,
**LibraryAgreement**, **WindowShare** (how many other precursors share the window), **FragmentIsotope** (M+1 of
fragments), **MS1** (precursor isotope pattern and profile), **Detection** (faint-signal / background tests),
**ApexCoincidence**, **ScanContext** **[code]**. Calibration rounds compute only the Core block; the final search
computes all **[code]**.

**Cost.** `O(P × C × F × peak_width)` plus per-feature work. **Hotspot #2**, especially with `C > 1` and MS1
features **[inferred]**.

### 9. Target-decoy classification and FDR

**Goal.** Combine features into one score per candidate, keep the best candidate per precursor, and convert scores to
q-values using decoys.

**DIA-NN.** Pick the best peak per precursor; train a linear classifier (LDA or a custom one, whichever gives more IDs)
on targets vs decoys; re-pick best peaks; iterate a few times **[paper]**. Then an ensemble of 12 feed-forward networks,
5 tanh hidden layers (25-20-15-10-5), softmax output, cross-entropy, Adam; inputs are standardised scores; averaged
prediction is the final score **[paper]**. Current default "NNs (cross-validated)": each net trained 4 epochs on a
subset and only scores PSMs outside its training set; "NNs (fast)": all data, 1 epoch, "several seconds" vs "15s-30s"
for ~100k detectable precursors **[docs]**. Interference: when two precursors claim the same signal, only the
higher-scoring one is reported **[paper]**. FDR = decoys above threshold / targets above threshold, no π0 correction
**[paper]**. Both run-specific and global (experiment-wide) q-values **[docs]**.

**AlphaDIA.** `perform_fdr` in [`fdr/fdr.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/fdr/fdr.py) **[code]**: 80/20 train/test split;
optionally train only on the best candidate per precursor; MLP with hidden layers 128-64-32
([`fdr/classifiers.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/fdr/classifiers.py)), now trained in Rust with a quantile-normal feature transform
([`fdr/rust_classifier.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/fdr/rust_classifier.py),
[`src/fdr_classifier/`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/fdr_classifier)); competitive target-decoy (keep the better of a pair); then
**fragment competition**: within one isolation window, candidates closer than an RT tolerance that share ≥3 fragments
compete and only the better keeps the signal ([`src/fragment_competition/DOCS.md`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/fragment_competition/DOCS.md));
then q-values **[code]**.

**Cost.** Linear in candidates × features × epochs; a small network. Usually seconds to tens of seconds per run
**[docs, inferred]**. Not a main hotspot.

### 10. Quantification of identified precursors

**Goal.** For confident identifications, turn fragment (and MS1) signal into an intensity that is comparable across
runs.

**DIA-NN.** Legacy mode: pick a reference ("best") fragment, correct other fragments for interference against the
reference profile (correlation < 0.8 → replace; clip above 1.5× scaled reference), integrate; precursor = sum of top
fragments; cross-run, keep the 3 fragments with the best average correlation **[paper]**. Default is **QuantUMS**,
a learned model that weights fragment and MS1 evidence to minimise quantitative error; parameters can be trained on a
subset of runs and reused (`--quant-params`) **[docs, paper]**. Per-run results are cached in `.quant` files **[docs]**.

**AlphaDIA.** In the Rust backend, only candidates passing FDR are quantified (`quantify_candidates` in
[`workflow/peptidecentric/rust/extraction_handler.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/workflow/peptidecentric/rust/extraction_handler.py),
`PeakGroupQuantification` in [`src/peak_group_quantification/algorithm.rs`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/peak_group_quantification/algorithm.rs)):
fragment XICs over the peak (`quant_window` = ±3 cycles), with M+1 isotope fragments, correlation to the median profile
**[code]**. Results are written per run into a `quant/` folder that can be reused (`reuse_quant`) **[code]**.

**Cost.** Only identified precursors (~1-5 % of `P`). Small **[inferred]**.

---

## Stage C: cross-run steps

### 11. Match-between-runs (MBR) / two-pass search

**Goal.** Recover identifications in runs where they were missed, by re-searching every run with an empirical library
built from all runs.

**DIA-NN.** MBR = pass 1 with the predicted library over all runs → an empirical library of what was identified (global
q-values) → pass 2 over all runs with that small library **[docs]**. The README notes the second pass is much smaller
(and suggests doing it explicitly for big experiments: build the library from 20 to 100 best runs, then search everything
with MBR off) **[docs]**. Speed settings (Ultra-fast peak filtering) affect only pass 1 **[docs]**.

**AlphaDIA.** Optional `mbr_step` in [`search_plan.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/search_plan.py): `MbrLibraryBuilder` in
[`libtransform/mbr.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/libtransform/mbr.py) builds a library from 1 % FDR hits with observed RT, then the
whole search runs again with that library and the tolerances found in pass 1 **[code]**.

**Cost.** Pass 2 repeats steps 5 to 10 for every run, but with `P` shrunk from millions to ~10^4-10^5, so it is much
cheaper than pass 1 **[inferred]**.

### 12. Protein inference and protein FDR

**Goal.** Map precursors to protein groups and control the protein-level FDR.

**DIA-NN.** Maximum parsimony via greedy set cover; protein q-values from proteotypic precursors only **[paper]**.
Proteotypicity defined by genes by default **[docs]**. 2.3.0 adds an experimental module that feeds protein information
back into precursor identification (`--no-refine-q` to disable) **[docs]**.

**AlphaDIA.** `perform_grouping` in [`outputtransform/grouping.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/outputtransform/grouping.py)
(`heuristic`, `maximum_parsimony` or `library`); protein FDR in
[`outputtransform/protein_fdr.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/outputtransform/protein_fdr.py): logistic regression on mean / best /
worst precursor logit per group, then q-values **[code]**.

**Cost.** Small; scales with identifications **[inferred]**.

### 13. Normalisation and label-free quantification

**Goal.** Remove run-wide technical variation and roll precursor quantities up to proteins.

**DIA-NN.** Global, RT-dependent and signal-dependent normalisation; MaxLFQ-style protein quantities; QuantUMS quality
scores **[docs]**.

**AlphaDIA.** [`outputtransform/quantification/`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/outputtransform/quantification): directLFQ, a variance-model
directLFQ (`varmodel_directlfq`, default) and QuantSelect; RT-dependent intensity-drift correction in Rust
([`src/intensity_drift/`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/intensity_drift)) **[code]**.

**Cost.** Small compared with the search **[inferred]**.
