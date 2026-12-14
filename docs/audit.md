# Audit against goals.md

Each audit checks the code and docs against [goals.md](goals.md). Newest first.

## 2026-12-14 (branch of PR 3, after the library-import commit)

Result: **5 deviations found. 4 are fixed in this PR, 1 needs work (engine FDR), and 2 need a decision from Alex.**

| Rule | Status | Evidence |
|---|---|---|
| G1 speed | OK | Selection and scoring are new C++ kernels; synthetic 708 k-target search 19 s full, 12 s with `--scout-top 3` (4 cores). |
| **G2 trustworthy FDR** | **Deviation, open** | On synthetic data the engine's real false rate at a reported 1 % is **1.5 %** (`fastdia bench`, ground truth known). An entrapment check (1,000 proteins + 1,000 shuffled entrapment proteins) estimates **2.2 %** for the full search. Main cause seen so far: Met / Met-ox forms of the same peptide sharing fragments, with no MS1 score to separate them (architecture.md). Fix planned: MS1 features, then re-check with `tools/entrapment.py`. |
| R1 all C++, one binary | OK | `fastdia` holds steps 1-10; no Python in the search path. |
| R2 builds anywhere | OK (macOS pending) | CI green on Linux and Windows for this branch. The macOS jobs were **cancelled by GitHub** ("not acquired by runner", capacity), not failed; the last macOS run that started (PR 2) passed. Re-checked on the next push. No required dependencies; miniz vendored (MIT). |
| R3 helper scripts | **Needs Alex** (D1) | `tools/*.py` drive DIA-NN, convert `.parquet`, compare and run entrapment. The search is C++ only. |
| R4 slow parts fresh | OK | `src/selection.cpp`, `src/scoring.cpp` written from scratch. |
| R5 AlphaDIA attribution | OK | No AlphaDIA code ported yet; `NOTICE` lists AlphaDIA as design reference. |
| R6 no DIA-NN code | OK | Only the published decoy scheme (`src/library.cpp`, cites Demichev 2020); DIA-NN is called as an external program and never copied. |
| R7 library from DIA-NN | OK | `fastdia search --lib`, `tools/diann_library.py`. The built-in `HeuristicPredictor` remains only for `--fasta` test runs and the synthetic tests; docs say so. Not yet tried with a real DIA-NN binary. |
| R8 default location + ask | OK | `~/.fastdia/libraries` / `$FASTDIA_LIB_DIR`; asks before generating or importing; `--yes` fails instead of searching without a library (tested in `tools/test_workflow.py`). |
| R9 `--scout-top N` | OK | Any N ≥ 1; tested for 1, 2, 3, 5. |
| **R10 symmetric decoy gating** | **Deviation, fixed here** | Before: only *target* hits opened a protein; decoy proteins could never pass the gate (the Jeong 2012 bias). Now `mark_seen` (`src/scout.cpp`) opens a protein when a target **or** a decoy proteotypic precursor passes, and the expand search keeps both. Synthetic: true false rate with top 3 = 1.37 %, top 5 = 1.48 %, full = 1.50 %, so the scout is no worse than the full search. Entrapment: 0.7 % (scout top 3) vs 2.2 % (full). |
| **R11 lenient gate** | **Deviation, fixed here** | Before: gate at 1 %. Now 5 % (`--scout-q`, default 0.05). |
| **R11 union over runs** | **Deviation, fixed here** | Before: each run scouted and expanded alone. Now all runs are scouted first, seen proteins are pooled, and one expand library is searched in every run. |
| **R12 entrapment** | **Deviation, fixed here** | Before: no tool. Now `tools/entrapment.py make/evaluate` (Wen et al. 2025 combined estimate), and `fastdia bench` prints the real false rate from the simulation truth. Still to do: an entrapment run on real data (needs Alex's data and DIA-NN). |
| R13 DIA-NN comparison | OK | `tools/compare_with_diann.py`, same library for both tools; self-test in CI. |
| R14 Thermo via mzML | OK | `docs/usage.md` §3. |
| R15 docs | OK | `docs/usage.md` updated for `--scout-q`, multi-run scout and entrapment. |
