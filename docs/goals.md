# Goals and rules (single source of truth)

Every change to this repository is checked against this page (see the PR checklist in
`.github/pull_request_template.md`). If a change needs to break a rule, change this page first, in the same
PR, and say why. Decisions are Alex's unless marked otherwise; dates are when they were made.

## Goal

**G1. The fastest library-free (direct-DIA, FASTA-only) search we can build**, as an alternative to DIA-NN,
whose engine is closed. (2026-12-14)

**G2. Results must stay trustworthy while getting faster.** Speed never comes from loosening FDR control:
reported q-values must mean what they say, and every speed-up is validated against DIA-NN on the same data.
(Follows from G1 and the validation rules below.)

**G3. Speed up DIA-NN itself with the scout-then-expand search**, as a DIA-NN-only workflow
(`tools/diann_scout.py`) next to fastdia, with the same scout ranking and the same FDR rules (R9-R12). (2026-12-15,
Alex: "can we also do the speedup by only running DIA-NN with the scouting approach?")

## Rules

### Language, build and portability

- **R1. All C++, one binary** (`fastdia`). C++17, CMake. (2026-12-14, Alex chose this over Python + C++.)
- **R2. Compiles easily on any machine.** Linux, macOS and Windows with a stock compiler; no required third-party
  libraries (small permissively licensed code may be vendored in `third_party/`); optional speed-ups (OpenMP,
  `-march=native`) must fall back cleanly. CI builds and tests on all three systems with warnings as errors,
  plus the oldest supported toolchain (GCC 9, CMake 3.16) and a build without OpenMP; the build downloads nothing.
  Requirements and minimum versions are listed in [usage.md](usage.md) §1. (2026-12-14: "as long as we
  can compile it easily on any machine. consider portability and environment".)
- **R3. Helper scripts are allowed around the binary, not inside the search.** Driving DIA-NN (including the DIA-NN-only
  scout search of G3, where DIA-NN does the searching), converting its `.parquet` library and comparing reports are
  done by Python scripts in `tools/`, because they orchestrate
  another program and read a format that would need a large C++ dependency. The search itself (steps 1-13 of
  [pipeline.md](reports/pipeline.md)) runs in the C++ binary. (Confirmed by Alex, 2026-12-14.) Converting AlphaPeptDeep's
  released PyTorch weights into fastdia's `.fdmodel` (`tools/apd_weights.py`, once) is such a helper too; running the
  model is not: it is in the binary (R7). (2026-12-20)

### Reuse and licensing

- **R4. Keep what exists and works; write the slow parts fresh.** Candidate selection and scoring (the hotspots in
  [hotspots.md](reports/hotspots.md)) are written from scratch for speed. (2026-12-14)
- **R5. AlphaDIA (Apache-2.0) may be reused or ported, with attribution** in `NOTICE` and in the header of every
  file that contains ported code. (2026-12-14) The same holds for AlphaPeptDeep (Apache-2.0): `src/apd.cpp`
  reimplements its model architectures and loads its released weights, attributed in its header and in `NOTICE`.
  (2026-12-20)
- **R6. DIA-NN: cite every idea, copy no closed code.** DIA-NN 2.x is closed; only methods from its papers and
  documentation are used from it. The one engine file DIA-NN ever published, `src/diann.cpp` of DIA-NN 1.7.12
  (vdemichev/DiaNN commit cff04086, 2020, removed in f2c8a78f), was licensed CC BY 4.0: ideas from it may be
  reimplemented, each with a comment naming the file and function, a line in NOTICE and a note in the docs that
  says it comes from 1.7.12. (2026-12-14; relaxed 2026-12-16, Alex: "We can relax R6. as long as we describe in
  the documentation and properly cite.")

### Predicted library

- **R7. No predictor of our own, no training.** Spectra, RT (and IM) come from a library predicted once by a
  published **pre-trained** predictor. The user chooses it (`--predictor`): **DIA-NN's** built-in predictor
  (default; its library is imported into fastdia) or **AlphaPeptDeep** (MannLabs, Apache-2.0, its released models),
  which may suit PTMs better. AlphaPeptDeep's models run **inside fastdia** (`fastdia predict-lib`, a C++
  reimplementation of their inference with the released weights, no PyTorch), so a library can be made without
  DIA-NN; results must match peptdeep to float rounding (`tools/apd_check.py`, run in CI). peptdeep itself remains
  available as a Python helper (`--apd-backend python`, R3) in its own pinned environment (R16). Weights are never
  changed: no fine-tuning, no training. (2026-12-14; AlphaPeptDeep added 2026-12-16, Alex: "provide a choice
  between DIA-NN and AlphaPeptDeep which may be better for PTMs"; inference moved into fastdia 2026-12-20, Alex:
  "go ahead with coding it and deploy the code. if it is much worse we will keep the option to use DIANN open
  anyway".)
- **R7a. Exception: the HeLa QC mode (`fastdia qc`) may use a scoring network trained by us.** Only for QC runs
  of a known digest (HeLa) on known instruments: a fixed panel library built from many earlier runs, and one
  frozen network, trained offline (`tools/qc/`, R3) on DIA-NN/Spectronaut results of those runs and shipped as a
  `.fdqc` file, scores the candidates instead of the per-run classifiers. The predicted library itself still comes
  from R7, the normal `search` is untouched, and the QC mode keeps target-decoy q-values on decoys scored by the
  same network (G2, R10-R12): no QC model is trusted until an entrapment run shows its real FDR. The model file
  records its training runs, labels and entrapment result. (2026-12-20, Alex: "i know it is in contrast with R7,
  but this would be a very specific use"; goal: "a fully analyzed Hela digest run within seconds, as we use this
  to evaluate how is the mass spec doing".)
- **R8. One library per FASTA + settings, in a default location** (`~/.fastdia/libraries` or `$FASTDIA_LIB_DIR`).
  The workflow looks there first; if the library is missing it **asks** whether to generate it with DIA-NN or to
  import an existing one, and never silently searches without it. (2026-12-14)
  A ready `.fdlib` (steps 1-4 done) can be selected directly, by path or by a label such as "HeLa", with no FASTA
  or DIA-NN; it records how it was made, and fastdia warns when the command line asks for different digest
  settings. The library does not depend on the gradient (RT is relative, calibrated per run). (2026-12-15, Alex:
  "if we run the same fasta with the same gradient we don't need to recalculate this step".)

### Search strategy and FDR

- **R9. Scout-then-expand search with `--scout-top N`**, N = 2, 3, 4, 5 or any n, as described in
  [proposal-protein-guided-search.md](reports/proposal-protein-guided-search.md). (2026-12-14)
  The DIA-NN-only version (G3) ranks peptides with the same rules, checked by a shared test list, and limits DIA-NN
  with its own `--fasta-filter` (or a filtered predicted library), never with a FASTA of peptides. (2026-12-15) It ranks
  per gene by default (per FASTA entry fails with TrEMBL), and a scout precursor must also pass the final FDR in the
  scout search (`Scout.Q.Value`), because the expand search promoted false scout hits in an entrapment test
  ([diann-scout-results.md](reports/diann-scout-results.md), 2026-12-16).
- **R10. Symmetric decoy gating in the scout.** Decoy proteins go through the same scout gate as target proteins,
  and whatever passes the gate enters the expand search with its target/decoy partners, so the decoys keep
  mirroring false targets (Jeong, Kim & Bandeira 2012). (Proposal, 2026-12-14)
- **R11. Lenient scout gate, final FDR only in the expand stage** (proposal: scout q-value 5-10 %), and seen proteins
  are the **union across all runs** before expanding. (Proposal, 2026-12-14)
- **R12. Entrapment checks.** No FDR-relevant mode (scout, new scores, new classifiers) is trusted until an
  entrapment experiment (foreign proteome added to the FASTA; Wen et al., Nat Methods 2025) shows the reported 1 %
  is close to the real false rate. (Proposal, 2026-12-14)
- **R17. Protein- and gene-level FDR.** Protein-group and gene lists are reported only with their own q-value
  (picked target-decoy on the best precursor), next to the precursor q-value, never as the union of precursor IDs.
  (2026-12-16, Alex, after the entrapment test showed 5.7 % at gene level without it.)
- **R18. Decoys are predicted, not transplanted.** By default the decoys are a shuffled copy of the FASTA (inside
  tryptic segments) predicted by the same predictor as the targets (DIA-NN by default, AlphaPeptDeep with
  `--predictor alphapeptdeep`, R7). fastdia's mutated decoys remain as `--decoys mutated`. (2026-12-16, Alex: "try B [cheaper decoy changes], if it does not
  work try A [predicted decoys]"; B failed, A held ~1 % in entrapment. Same-predictor wording added 2026-12-19 when
  the AlphaPeptDeep choice of PR 6 was merged with PR 5; only the DIA-NN-predicted decoys have been entrapment-tested.)

### Validation

- **R13. Keep the DIA-NN comparison** (`tools/compare_with_diann.py`): same input files, same predicted library,
  matched settings; it reports run time, IDs, overlap, RT and quantity agreement. (2026-12-14)
- **R14. Input: Thermo data through mzML** (ThermoRawFileParser or msconvert) until a native reader is worth it.
  (2026-12-14)
- **R15. Installation and usage are documented** in [usage.md](usage.md) and kept in step with the CLI. (2026-12-14)
- **R16. One reproducible environment.** Every tool and library the project uses (Python libraries for `tools/`
  and `feasibility/`, CMake, compiler, OpenMP) is declared with pinned versions in
  [`environment.yml`](../environment.yml); ThermoRawFileParser is the optional extra `environment-raw.yml`.
  A new import must be added there in the same change (CI runs `tools/check_env.py --imports`), and a helper that
  misses a library stops with a message naming it and how to install it, not a traceback. CI creates the
  environment and runs everything in it on Linux, macOS and Windows. The engine itself still needs no
  third-party library (R2). (2026-12-15, Alex: "make sure a proper conda environment is created and that the
  documentation is present".) AlphaPeptDeep needs numpy < 2 and pandas < 3, so it has a second pinned environment,
  `environment-alphapeptdeep.yml` (env `fastdia-apd`), used only by `tools/alphapeptdeep_library.py`; CI creates
  it and tests it on all three systems too. (2026-12-16)

## Open decisions

| # | Question | Default until Alex decides |
|---|---|---|
| D1 | Which entrapment proteome and size ratio to use for R12 (e.g. Arabidopsis or a shuffled human proteome, 1:1)? | Shuffled target proteome, 1:1, made by `tools/entrapment.py`. |
