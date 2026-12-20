## Summary

<!-- What changes and why. -->

## Checked against docs/goals.md

Tick each line, or explain the deviation and update `docs/goals.md` in this PR.

- [ ] **G1 / G3 speed**: the change makes the search (fastdia, or DIA-NN through the scout workflow) faster, or is needed to make or measure it faster.
- [ ] **G2 / R10-R12 FDR**: q-values still mean what they say. If scoring, classification or the scout changed: decoys
      still mirror false targets (symmetric gating), and an entrapment or DIA-NN comparison result is attached or
      listed as a follow-up.
- [ ] **R1-R3 C++ / portability**: search code is C++17 in the binary, no new required dependency, and CI is green
      on Linux, macOS and Windows.
- [ ] **R4-R6 reuse**: no DIA-NN code; any ported AlphaDIA code is attributed in `NOTICE` and the file header; papers
      for reimplemented methods are cited.
- [ ] **R7-R8 library**: predictions still come from a published pre-trained predictor (DIA-NN's library, or
      AlphaPeptDeep's released weights run by fastdia or peptdeep; no training); the default library location and the
      "ask before generating or importing" behaviour still work.
- [ ] **R9 scout**: `--scout-top N` still works for any N.
- [ ] **R13 comparison**: `tools/compare_with_diann.py` still runs with the change.
- [ ] **R15 docs**: `docs/usage.md` and `docs/architecture.md` match the change.
- [ ] **R16 environment**: any new Python import or tool is pinned in `environment.yml` (or, for the AlphaPeptDeep
      helper, `environment-alphapeptdeep.yml`) (`python tools/check_env.py --imports`).

## Test plan

- [ ] `ctest` passes (built inside `conda activate fastdia`)
- [ ] `python tools/test_workflow.py build/fastdia` passes
