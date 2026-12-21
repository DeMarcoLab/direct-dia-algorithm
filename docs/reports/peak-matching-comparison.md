# Peak matching and scoring: fastdia vs AlphaDIA, Spectronaut, DIA-NN and CHIMERYS

Written 2026-12-16 for Alex's question: "what we are currently doing in fastDIA, what is known that AlphaDIA is
doing, what is Spectronaut doing and what is done by DIA-NN", plus CHIMERYS. This is a survey only; no engine code
was changed. The FDR is assumed fixed (predicted decoys). The ID numbers quoted come from Alex's HeLa 250 pg
run (docs/reports/fastdia-id-gap.md).

## Licence note on the DIA-NN source (needs Alex's decision)

- **No DIA-NN 2.0 engine source exists on GitHub.** vdemichev/DiaNN (and the fork alex-demarco/DiaNN) holds
  the GUI, headers (Eigen, MiniDNN) and `src/cpu_info.h` only. The engine itself is closed.
- **The last public engine file is `src/diann.cpp` from DIA-NN 1.7.12**: commit cff04086 (2020-10-01), deleted in
  f2c8a78f (2021-07-08).
- **That file is CC BY 4.0, not "all rights reserved".** The repository's LICENSE.txt at the time said "The file
  /src/diann.cpp is licensed under the Creative Commons Attribution 4.0 International License".
- **The project's rule on DIA-NN code is therefore based on a wrong premise for that one file**: CC BY 4.0 allows reuse with attribution.
- **What I did**: to describe DIA-NN's matching below, I read the 1.7.12 file. No code was copied into fastdia.
  That rule says only methods from DIA-NN's papers and documentation are reimplemented, so reading the source is
  already a small departure, which I am flagging here. The DIA-NN section below is labelled by where each
  statement comes from.
- **Options for Alex**:
  - (a) Keep the rule as it is. Use the DIA-NN papers only, and drop the source-derived items from the plan below.
  - (b) Amend the rule: allow ideas from the CC BY 4.0 1.7.12 file, cited, with attribution in NOTICE. Still no
    copying from anything newer, which is closed.
- 1.7.12 is five years and many versions old. It shows the design, not what 2.7 does today.

## Summary

| | fastdia today | AlphaDIA | Spectronaut | DIA-NN (1.7.12 source + papers) | CHIMERYS |
|---|---|---|---|---|---|
| Unit of search | precursor, XIC | precursor, XIC | precursor (elution group), XIC | precursor, XIC | **spectrum** (all candidates at once) |
| Candidate peaks | library-weighted log sum of smoothed fragment XICs, top 3 | conv. kernel + log dot product with library, RT prior, prominence | not published in detail | peaks where fragments co-elute with a **best fragment**; apex test | regression coefficient > 0 per spectrum |
| Elution reference | summed trace of top-6 fragments | **median profile** of fragments | not published | **best fragment's smoothed trace** | coefficient trace across scans |
| Interference handling | winner-takes-all on shared fragment bins | apex-coincidence chance rate, window share | "automatic interference correction" (drops fragments) | per-fragment correlations, tight-tolerance XICs, min-of-3-scan correlation, residual fragments | explicit: non-negative LASSO splits shared ions |
| MS1 | none in engine | 14 features | mass error, isotope pattern, XIC shape, intensity | MS1 corr, isotopes 1-2, tight variants | not used for DIA scoring |
| Features | 12 | ~50 | not published | ~60 incl. 12 per-fragment corr. | few (matched peaks, spectral angle) after shadow rescoring |
| Classifier | semi-supervised LDA | MLP (quantile transform) | ML discriminant + kernel density | NN ensemble (12 nets) + linear | mokapot (Percolator) |

What stands out: **fastdia finds the right peak** (98% of DIA-NN's IDs have a top-3 candidate on the same peak),
but it **describes the peak with far fewer, coarser features**, and its classifier is linear. Every other tool scores
each fragment against a single reference elution profile and adds features that catch interference.

## fastdia today

- **Selection** (src/selection.cpp):
  - Extract the top-12 fragment XICs; Gaussian smoothing σ = 1.5 cycles.
  - At each cycle, score = library-weighted sum of log1p(intensity) × fraction of fragments present.
  - Keep the 3 highest local maxima.
- **Scoring** (src/scoring.cpp), 12 features on raw XICs over ±3 cycles:
  - corr_mean: top-6 fragments vs their summed trace
  - spectral angle at apex, log area, mean mass error, RT error, number matched, fraction of library matched,
    apex ratio, hyperscore, selection score
- **Classifier**: semi-supervised LDA. Then winner-takes-all competition on shared fragments, q-values, picked
  protein/gene FDR.
- **Already measured offline** (not yet in the engine):
  - MS1 features: +2.5k precursors
  - nonlinear classifier (gradient boosting): +1.6k
  - best-fragment co-elution (idea 2): +0.6k
  - Together: 11.1k vs DIA-NN 20.2k.
  - Ppm consistency (idea 3) and smoothing/sub-scan apex (idea 1): no gain.

## AlphaDIA (open source, Apache-2.0; alphadia 032740a, alphadia-search-rs 51627d7)

- **Selection**:
  - Dense XICs, convolved with a peak kernel.
  - Score = log dot product with library intensities, optionally times a Student-t RT prior.
  - Local maxima, separated by minimum prominence.
  - b1, b2, y1 and y2 are dropped.
- **Scoring**, about 50 features in blocks:
  - *core*:
    - correlation of each fragment with the **median profile**: mean, median, std, number over 0.8
    - hyperscores, longest b/y series, weighted mass error, FWHM
  - *library agreement*:
    - std of the log intensity ratio, cosine with the library, entropy similarity
    - per-fragment fit to the median profile
  - *ion coverage*:
    - short vs long ions
    - a Fisher-type noise model of how likely the matched ions are by chance
  - *faint-peak detection*: likelihood ratio for one-scan peaks of low-abundance precursors
  - *shadow*: M−1 isotope of each fragment, which should be empty for a true fragment
  - *apex coincidence*: per fragment, how often an apex lands there by chance (estimated from flank cycles)
  - *fragment isotopes*: M+1 correlation and ratio
  - *MS1*: 14 features
  - *cross-candidate and window share*: how this candidate compares to the precursor's other candidates and to
    neighbours in the window
- **Classifier**: MLP on quantile-transformed features.
- **Validation**: their docs say the features were developed against ARATH entrapment. Since fastdia judges by
  entrapment too, these are the most directly transferable ideas.

## Spectronaut (closed; manual and papers only)

- **Search**: peptide-centric; XICs per elution group.
- **MS1 is a first-class score**: mass accuracy, isotope pattern, XIC shape and intensity, combined with the MS2
  scores.
- **Scoring and FDR**: machine-learned discriminant score. Target and decoy distributions are fitted with kernel
  densities to give q-values and PEP per run. Protein FDR is run-wise and experiment-wide; protein inference uses
  IDPicker.
- **Interference**: "automatic interference correction" removes fragments (and MS1 signal) that disagree with the
  consensus profile before quantification.
- **Defaults**: precursor q 0.01, precursor PEP 0.2, protein q 0.01 (experiment) and 0.05 (run).
- **Caveat**: with defaults, carrying IDs across runs produced false positives. PMC11165578 found 1,514
  C. albicans peptides in samples without C. albicans; stringent settings cut this to 164.
- The feature list itself is not public, so little is directly reusable beyond "MS1 matters" and "drop
  interfered fragments".

## DIA-NN

- **From the papers** (Demichev 2020, Nat Methods; 2.0 docs):
  - peptide-centric
  - a best-fragment elution profile
  - interference removal
  - about 70 scores
  - an ensemble of deep neural networks as the classifier
  - MS1 scores
  - two passes: the second pass is calibrated on the first
- **From the 1.7.12 source (CC BY 4.0; see the licence note)**:
  - **Peak picking**, at each scan:
    - Take the fragments with signal.
    - Correlate every fragment trace with every other over a window of 2S+1 scans (S = scan-window radius,
      estimated per run).
    - The **best fragment** is the one most correlated with the others; MS1 can be added to this sum.
    - Keep a peak if the correlation sum is ≥ 0.5, the scan is the apex of the smoothed best-fragment trace, and
      the apex evidence test passes.
    - Keep every peak within 2.0 of the best correlation sum, not only the top one.
  - **Scoring**: 6 top fragments, 12 auxiliary. Main features:
    - each fragment's correlation with the elution profile: mean, local (±S/2), and the minimum over 3 adjacent
      scans (robust to spikes); 12 per-fragment correlations kept as separate features
    - correlations recomputed on XICs extracted at **0.45× and 0.2× the mass tolerance** (interference shows up
      as a drop)
    - per-scan cosine with the library, weighted by the elution profile
    - log total signal, MS1/MS2 ratio
    - **M−1 shadow** of each fragment, and its correlation
    - unfragmented precursor seen in MS2
    - MS1 correlation, MS1 isotopes 1-2, with tight-tolerance variants
    - correlation of the fragments beyond the top 6
    - per-fragment normalised signal, library intensities, correlation-weighted mass error
    - elution shape in 5 bins
    - peptide traits: m/z, charge, length, number of fragments
    - how this peak compares with the precursor's other peaks
  - **Classifier**: NN ensemble of 12 small nets, plus a linear classifier.

## CHIMERYS (Nature Methods 2025; PMC12074992)

- **Spectrum-centric**: each MS2 spectrum is modelled as a non-negative sum of predicted spectra (INFERYS).
- **Candidates** for a spectrum: predicted RT inside a window (the largest RT error of first-pass 1% FDR PSMs,
  times 2.5), and isotope envelope overlapping the isolation window. Ranked with a fragment-ion index.
- **Fit**:
  - **Non-negative LASSO**; λ chosen by corrected AIC.
  - Shared fragment ions are split by the fit, so co-eluting peptides don't steal each other's signal.
  - More than 82% of identified DIA spectra contained more than one precursor.
- **Scoring**:
  - few features: matched peaks and spectral angle
  - each candidate is rescored on a "shadow" spectrum with the other candidates' predicted contribution removed
  - minimum 3 matched fragments, including the base peak and one of the top 3
- **FDR**: shuffled decoys, mokapot. Entrapment shows its q-values hold. Under run-specific entrapment, DIA-NN
  and Spectronaut lose more IDs: replicate completeness falls from 78% to 30% and from 86% to 61%; CHIMERYS stays
  at 41%.
- **Speed**: 4.9× faster than DIA-NN, 1.7× slower than Spectronaut (including library prediction).
- **Quantification**: coefficients traced across scans form a pseudo-XIC.
- **Relevance**: the only published deconvolution approach shown to hold FDR. It costs a regression per
  spectrum, which needs care for speed.

## What to try first in fastdia (proposal for discussion)

Ordered by measured or expected gain per unit of work. Each step is judged with the entrapment test, not
only by ID counts.

1. **Put the measured wins into the engine.**
   - MS1 features (+2.5k) and a nonlinear classifier (+1.6k) are the two biggest measured gains. Every tool
     above has both.
   - The classifier has to be C++. A small MLP or gradient-boosted trees, both easy to write without
     dependencies.
2. **Score against one reference elution profile**, the median or best-fragment profile.
   - Replaces the summed trace.
   - Add per-fragment correlations as separate sorted features, plus minimum-of-3-scan and local correlation.
   - Idea 2 was a first piece of this (+0.6k). Shared by AlphaDIA and DIA-NN, and described in DIA-NN's paper.
3. **Interference features**:
   - correlation on tight-tolerance XICs
   - correlation of the fragments beyond the top 6
   - AlphaDIA's apex-coincidence chance rate
   These target the low-abundance precursors fastdia loses, which have a median of 4 of 12 fragments with
   signal.
4. **Isotope features**: fragment M−1 shadow and M+1, as in AlphaDIA and DIA-NN. Cheap, since the XICs are
   already being extracted.
5. **Keep more than one peak per precursor** into scoring, with cross-candidate features (AlphaDIA, DIA-NN),
   instead of a fixed top 3 by selection score.
6. **Later**: CHIMERYS-style non-negative deconvolution, as a second pass on the spectra of the leftover
   precursors, judged on entrapment.

Steps 2-5 do not depend on the licence decision: all of them are in AlphaDIA (Apache-2.0) or in DIA-NN's paper.
The source-only DIA-NN details (0.45×/0.2× tolerance factors, the 0.5 and 2.0 thresholds) are what option (a)
would exclude.

## Sources

- AlphaDIA: github.com/MannLabs/alphadia (032740a), github.com/MannLabs/alphadia-search-rs (51627d7);
  Wallmann et al., Nat Biotechnol 2025.
- Spectronaut: Spectronaut 20 manual (Biognosys); Bruderer et al., MCP 2015; PMC11165578 (ID transfer false
  positives).
- DIA-NN: Demichev et al., Nat Methods 2020 (PMC6949130); github.com/vdemichev/DiaNN commit cff04086,
  `src/diann.cpp` (1.7.12, CC BY 4.0).
- CHIMERYS: Frejno et al., Nat Methods 2025 (PMC12074992; bioRxiv 10.1101/2024.05.27.596040).
- Entrapment: Wen et al. 2025 (PMC12240826).
