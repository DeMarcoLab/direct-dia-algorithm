# How fastdia works

fastdia is a peptide-centric, library-free DIA search engine. It predicts the fragment spectrum and retention time of
every peptide the FASTA can give, then looks for each prediction in the recorded data. Decoys (peptides that are not in
the sample) are searched in the same way and give the error rate.

```mermaid
flowchart TD
    F[FASTA] --> D[1 Digest]
    D --> P[2 Predict RT and fragments]
    P --> Y[3 Add decoys]
    Y --> L[(4 Library .fdlib<br/>made once)]
    M[Run: .raw or mzML] --> I[5 Index peaks]
    L --> C[6 Calibrate RT and mass]
    I --> C
    C --> X[7 Find candidate peaks]
    X --> S[8 Score them]
    S --> E[9 Classify, compete, q-values]
    E --> Q[10 Quantify, protein and gene FDR]
    Q --> R[Report]
```

Steps 1-4 run once per FASTA and settings. Steps 5-10 run for each raw file.

## Building the library

**1. Digest.** Trypsin (after K/R, not before P), by default 1 missed cleavage, 7-52 residues, charge 2-3, m/z 400-1200.
Proteins that start with Met are digested with and without it. Carbamidomethyl (C) is fixed; Acetyl (Protein N-term)
and Oxidation (M) are variable, at most 5 per peptide. These are Spectronaut's directDIA defaults for modifications and
length. Any UniMod modification can be used.

**2. Predict.** Retention time and b/y fragment intensities (charge 1-2) come from a pre-trained predictor; fastdia
trains nothing itself.

- **AlphaPeptDeep** (`fastdia predict-lib`): fastdia runs the released MS2 transformer and the RT CNN-LSTM in C++, with
  AVX-512, AVX2 or portable kernels chosen at run time. Results match the Python original to 1e-6 (RT) and 3e-5
  (intensity). Modifications are encoded by elemental composition, so any of them can be predicted.
- **DIA-NN**: its predicted library is imported.

**3. Decoys.** The FASTA is shuffled inside each tryptic segment, with K/R kept in place, and predicted by the same
predictor. The same peptide gets the same decoy in every protein. Each decoy is paired with a target of equal
composition and charge and takes that target's proteins. The alternative, `--decoys mutated`, changes two residues of
each target (the scheme of the DIA-NN paper) and keeps its predicted intensities and RT; those decoys are easier to
reject than real false hits and make the reported error rate too low.

**4. Flatten.** The 12 most intense fragments per precursor are kept (m/z 200-1800, without b1/b2/y1/y2), sorted by
precursor m/z. The `.fdlib` stores the result with its settings and origin.

## Searching a run

**5. Index.** Spectra are assigned to isolation windows and cycles. Peaks go into logarithmic m/z buckets (10 ppm) per
window, sorted by cycle, so extracting a chromatogram reads only the peaks it returns. MS1 has its own index.

**6. Calibrate.** Random subsets of the library, starting at 2,000 targets, are searched with a linear classifier until
the tolerances stop shrinking. A last round searches a random 10 % of the library with the full classifier. The hits
give a piecewise-linear RT curve (up to 50 knots) and the MS1 and MS2 mass offsets. Tolerances are 1.5 times the 95 %
quantile of the residuals, with minima of 0.2 min and 4 ppm.

**7. Find peaks.** For each precursor, its fragment chromatograms are extracted in the RT window and smoothed (Gaussian,
1.5 cycles). Each cycle gets an intensity-weighted co-elution score, scaled by the fraction of fragments present. The
best 3 separate apexes become candidates.

**8. Score.** Each candidate is scored over 3 cycles on either side of its apex:

| Group | Scores |
|---|---|
| MS2 | fragment co-elution, spectral angle, matched fragments, mass error, intensity, apex-to-edge ratio |
| MS1 | precursor intensity, mass error, isotope pattern, co-elution with the fragments |
| Retention time | distance from the calibrated prediction |
| Peak shape | apex alignment of fragments and MS1, sharpness, width |
| Sparse peaks | how likely the seen and missed fragments are by chance, given the background of each channel; share of the window's signal |
| Other candidates | difference from the precursor's other candidates; b/y ladder continuity |
| Overlap | non-negative least-squares fit of up to 4 overlapping precursors: own share, cosine after subtraction, residual |
| Matched filter | joint fit of one elution profile to all MS2 and MS1 channels |
| Protein context | number of confident precursors of the same protein, and the intensity they lead to expect |

**9. Classify.**

1. A linear discriminant is trained on targets against decoys in 3 rounds.
2. Small neural networks (32 and 16 hidden units) refine it: 2 networks for each of 3 folds, and each candidate is scored
   only by networks that never saw it or its decoy partner.
3. Precursors in the same window that claim the same signal (3 or more shared fragments within 6 cycles) compete, and
   the higher score keeps the peak.
4. The protein-context scores are computed from the confident hits, and steps 1-3 run again. A decoy gets the same
   protein context as its target, so decoys keep modelling false peptides of real proteins.
5. The top 3 peaks of precursors with q up to 0.8 are rescored by gradient-boosted trees (300 trees, 31 leaves, 5-fold
   cross-validated by target-decoy pair) with additional peak scores.
6. q-value = decoys / targets above the score.

**10. Report.** Quantity is the sum of the 3 largest fragment areas. Protein groups and genes are scored by their best
precursor; target and decoy of a group compete (picked FDR). q-values are computed separately for groups with one and
with several precursors, because nearly all false protein hits have one.

## Scout-then-expand search

`--scout-top N` searches in two steps. The *scout* searches only the N most detectable proteotypic peptides of each
protein, ranked by simple sequence rules (no missed cleavage, no Met, length near 13, ...). A protein passes if any
of these precursors reaches q 0.05. The *expand* step then searches every peptide of the proteins that passed. Targets
and decoys go through the same gate, so the decoys still represent false targets. With several runs, proteins seen in
any run are searched in all of them.

## Measuring the real error rate

q-values rest on the decoys behaving like false targets. To check this, add proteins that cannot be in the sample
(*entrapment*, for example Arabidopsis in a human sample) and count how many are reported. With *r* the ratio of
entrapment to sample precursors in the library, the real rate is about `N_entrapment × (1 + 1/r) / N` (Wen et al. 2025).
Results: [Performance](performance.md). How to run it: [entrapment](usage.md#7-check-the-fdr-with-entrapment).

## Not included

Match-between-runs, cross-run normalisation, LFQ protein quantities, parsimony-based protein inference, ion mobility.

## References

- **DIA-NN**: Demichev et al., Nat Methods 17, 41-44 (2020),
  [doi](https://doi.org/10.1038/s41592-019-0638-x): decoy mutation, target-decoy classification, competition for shared
  signal. The additional peak scores of step 9.5 reimplement ideas from `src/diann.cpp` of DIA-NN 1.7.12
  ([commit cff04086](https://github.com/vdemichev/DiaNN), CC BY 4.0, Vadim Demichev). No DIA-NN code is used.
- **AlphaDIA**: Wallmann et al., Nat Biotechnol (2025), [doi](https://doi.org/10.1038/s41587-025-02791-w), Apache-2.0:
  pipeline design, calibration loop, scores for one-scan peaks.
- **AlphaPeptDeep**: Zeng et al., Nat Commun 13, 7238 (2022), Apache-2.0: RT and MS2 models and their weights.
- **CHIMERYS**: Frejno et al., Nat Methods (2025), [doi](https://doi.org/10.1038/s41592-025-02663-w): explaining
  overlapping spectra as a non-negative sum of predictions.
- **Percolator / mokapot**: semi-supervised, cross-validated scoring.
- **Picked protein FDR**: Savitski et al., Mol Cell Proteomics (2015).
- **Entrapment**: Wen et al., Nat Methods (2025).
- **UniMod**: Creasy & Cottrell, Proteomics (2004); modification table from AlphaBase (MannLabs, Apache-2.0).

Licenses and attributions: [NOTICE](../NOTICE).
