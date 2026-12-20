# Where the time goes

Neither tool publishes a per-step time breakdown for a library-free search, so this page combines what is stated with
back-of-envelope scaling. Everything marked **[inferred]** or **[guess]** should be checked by profiling (AlphaDIA
writes per-step timings through its `TimingManager`, see
[`workflow/managers/timing_manager.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/workflow/managers/timing_manager.py); DIA-NN prints timestamps per step
in its log).

## What the sources say

- DIA-NN: search time per file is "approximately proportional to the size of the library" **[docs]**. So the per-precursor
  loop (steps 7 and 8) dominates.
- DIA-NN: "Ultra-fast" peak filtering is "up to 5x faster", so how many candidate peaks are kept and scored is a large
  part of the cost **[docs]**.
- DIA-NN: Tight RT/IM filtering makes searches faster **[docs]**, so the RT window `W` matters directly.
- DIA-NN: the NN classifier takes "several seconds" (fast) to "15s-30s" (cross-validated) for ~100k detectable precursors
  **[docs]**: small next to a search that takes minutes.
- DIA-NN: predicted-library generation is under 2 min per million precursors on 16 cores **[docs]**, and it is done once.
- DIA-NN InfinDIA: 29 to 440 million targets per minute depending on instrument (64-core AMD 7980X); timsTOF is 5 to 10x
  slower than Orbitrap/Astral **[docs]**.
- AlphaDIA: fully predicted libraries on timsTOF "take a long time" (README) **[docs]**; its Rust backend exists to speed up
  extraction and does not yet cover timsTOF **[code]**.

## Back-of-envelope for one run [inferred]

Example: human tryptic, 1 missed cleavage, charge 2-3 → ~3 M targets, **P ≈ 6 M with decoys**; top **F = 12** fragments;
0.5 s DIA cycle; calibrated RT window ±1 min → **W ≈ 240 cycles**.

| Step | Work per run | Order of magnitude | Rank |
|---|---|---|---|
| 7 Selection: build dense XICs | P × F × W lookups into the transposed run | 6M × 12 × 240 ≈ **1.7 × 10¹⁰** cells | **#1** |
| 7 Selection: smoothing + per-cycle score | × kernel width (~5-10) multiply-adds | ≈ 10¹¹ flops, SIMD-able | **#1** |
| 8 Scoring | P × C × (F × ~7 cycles) + feature maths, C = 3 | ≈ 10⁹ cells, but many features each, with MS1 and isotopes | **#2** |
| 6 Calibration | the above on 10³-10⁵ precursors, ~5-20 rounds | small per round, adds up for short runs | #3 |
| 9 Classifier | ~P × C rows × ~100 features × few epochs | 10⁹-10¹⁰ flops, seconds | #4 |
| 10 Quantification | identified only (~10⁵) | small | - |
| 2 Prediction | P inferences, once per experiment | minutes, cacheable | (once) |

The total is driven by **P × W** (how many precursors, how wide a window each), with F and C as multipliers.
Halving any one of them roughly halves the two biggest steps **[inferred]**.

## Levers a faster engine could pull [guess, to test]

These are ideas for the later "write faster code" phase, not claims about how either tool works.

1. **Shrink P before touching the data.** Restrict precursor m/z to the isolation scheme (AlphaDIA's `for_run` already
   does), charge 2-3, 0-1 variable mods. Cheapest win; also the main DIA-NN advice **[docs]**.
2. **Shrink W.** Better RT prediction (fine-tuned models) and better calibration → tighter RT window. Linear payoff.
3. **Two-stage selection.** Score every precursor with a very cheap test (for example 3 to 6 most intense fragments,
   coarse m/z bins, no smoothing), then run the full `F`-fragment selection only on survivors. Speed settings like
   DIA-NN's Ultra-fast mode suggest it does something of this kind **[guess]**.
4. **Spectrum-centric pre-search** (InfinDIA-like). Index fragment m/z → precursors once, then walk the spectra and
   accumulate evidence per precursor, so cost scales with data size rather than with `P × W`. Build a small empirical
   library from the survivors, then do a normal search. This is how DIA-NN reaches 10⁸ targets/min **[docs]**; the exact
   method is unpublished **[guess]**.
5. **Share work between a target and its decoy and between charge states** of the same peptide (same RT window, many
   shared fragment m/z) **[guess]**.
6. **Memory layout and SIMD.** AlphaDIA's transposed m/z-major layout ([`src/dia_data/DOCS.md`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/dia_data/DOCS.md))
   and SIMD convolution/scoring ([`src/convolution/`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/convolution), [`src/score/`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/src/score)) are the
   starting point; [`design_documents/performance_optimizations.md`](https://github.com/MannLabs/alphadia-search-rs/blob/51627d77727531085cc56fa48f3423e8cb1dc4d5/design_documents/performance_optimizations.md)
   lists their own known inefficiencies **[code]**.
7. **Batch by isolation window.** All precursors in one window read the same slice of data; processing window by window
   keeps that slice in cache **[guess]**.
8. **GPU** for steps 7 and 8: the work is a large batch of small dense matrix ops **[guess]**.
9. **Calibrate on a small fixed library** (DIA-NN's `--ref`) instead of the full predicted library **[docs]**.
