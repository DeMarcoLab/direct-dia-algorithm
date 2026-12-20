# DIA-NN vs AlphaDIA, step by step

| Step | DIA-NN | AlphaDIA |
|---|---|---|
| Language / openness | C++, closed engine **[docs]** | Python orchestration + Rust compute (`alphadia-search-rs`), Apache-2.0 **[code]** |
| 1 Digest | Built in; defaults set in GUI | AlphaBase via `FastaDigest`; 1 missed cleavage, len 7-35, z 2-4, m/z 400-1200 **[code]** |
| 2 Prediction | Built-in DL predictors, `.predicted.speclib`, optional light models and fine-tuning **[docs]** | AlphaPeptDeep (PyTorch); optional transfer-learning step that fine-tunes on the run **[code]** |
| 3 Decoys | Terminal-residue mutation; single-residue mutation in Proteoforms mode **[paper, docs]** | `diann`-style mutation by default, or pseudo-reverse **[code]** |
| 5 Raw data | Vendor/mzML/`.dia` **[docs]** | AlphaRaw/AlphaTims → Rust m/z-major transposed index; Rust path has no timsTOF yet **[code]** |
| 6 Calibration | Automatic; mass accuracy from instrument metadata or first run; scan window from first run; optional `--ref` library **[docs]** | Explicit loop on a growing subset (1000 × 2ⁿ), LOESS fits, tolerance from residual quantiles, per run **[code]** |
| 7 Selection | Chromatograms + peak detection near expected RT; reference "best" fragment from top 6 **[paper]**; speed modes; InfinDIA pre-search **[docs]** | Gaussian-smoothed fragment XICs, log-weighted dot product with library intensities per cycle, RT prior, top local maxima **[code]** |
| 8 Scoring | ~70 hand-made scores in 10 groups (2020) **[paper]** | ~10 feature blocks in Rust; fewer features during calibration **[code]** |
| 9 Classifier | Linear classifier iterations, then ensemble of 12 small tanh MLPs, cross-validated by default **[paper, docs]** | One ReLU MLP (128-64-32), quantile-normalised inputs, best-candidate training, fragment competition **[code]** |
| Interference | Correction of fragment profiles against a reference fragment; only best precursor kept when signal is shared **[paper]** | Fragment competition between candidates in the same window and RT **[code]** |
| 10 Quant | QuantUMS (default) or legacy top-fragment sums **[docs]** | Fragment areas over ±3 cycles incl. M+1; directLFQ / variance-model directLFQ **[code]** |
| 11 MBR | Two passes; pass 2 with empirical library **[docs]** | Optional `mbr` step with library from pass 1 **[code]** |
| 12 Proteins | Greedy maximum parsimony; proteotypic precursors for protein q-values **[paper]** | Heuristic / parsimony grouping; logistic-regression protein FDR **[code]** |
| Huge search spaces | InfinDIA spectrum-centric pre-search (unpublished method) **[docs]** | None; time grows with library size **[inferred]** |

## Why AlphaDIA is slower [inferred, unverified]

- Python orchestration and pandas DataFrames between steps; the Rust backend covers the inner loops but data still crosses
  the Python boundary per batch.
- A per-run calibration loop that re-searches a growing subset several times.
- No equivalent of DIA-NN's peak-filtering speed modes or InfinDIA pre-search, so cost scales fully with `P × W`.
- On timsTOF, the Rust backend is not available and the Python/Numba backend with 2-D convolution is used.

These are the first things to measure when profiling.
