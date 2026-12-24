# Command reference

`fastdia help` prints every option. All commands and scripts also have a form in the [browser interface](gui.md).

| Command | Purpose |
|---|---|
| `fastdia predict-lib` | make a library from a FASTA with AlphaPeptDeep |
| `fastdia search` | search runs with a library |
| `fastdia qc` | [HeLa QC check](qc-mode.md) |
| `fastdia import-lib` | import a library made by another program |
| `fastdia lib-info` | show how a library was made |
| `fastdia subset-lib` | keep selected precursors of a library |
| `fastdia digest` | write the precursors of a FASTA as a table |
| `fastdia mods` | list the modifications (`--all`: all of UniMod) |
| `fastdia bench`, `fastdia simulate` | [synthetic data](#8-try-it-without-data) |
| `fastdia convert` | [Thermo `.raw` to mzML](#3-prepare-the-input), for other programs |
| `fastdia version` | version, and whether `.raw` files can be read |

| Helper script | Purpose |
|---|---|
| `tools/fastdia_run.py` | find or make the library, then search |
| `tools/diann_library.py` | find, make or import a library only |
| `tools/compare_with_diann.py` | [compare with DIA-NN](#6-compare-with-dia-nn) |
| `tools/entrapment.py` | [check the error rate](#7-check-the-fdr-with-entrapment) |
| `tools/diann_scout.py` | [scout-then-expand search with DIA-NN](#9-scout-then-expand-with-dia-nn) |
| `tools/qc/` | [train a QC model](qc-training.md) |

## 1. Set up the environment

[Installers and container image](install.md). The helper scripts of a source checkout need the
[conda environment](install.md#python-environment-for-the-helper-scripts).

## 2. Build

[Building from source](install.md#building-from-source).

## 3. Prepare the input

| Format | Notes |
|---|---|
| Thermo `.raw` | read directly by `fastdia-raw`, which the installers and the container image include ([source checkout](install.md#thermo-raw-reader)) |
| mzML | centroided, uncompressed or zlib; MS-Numpress is not supported |
| Bruker `.d`, Sciex `.wiff` | not supported |

**Convert `.raw` to mzML**, for other programs:

```bash
fastdia convert --raw raw_folder/ --out-dir mzml/      # a folder, or files: --raw a.raw --raw b.raw
```

This writes indexed, centroided mzML with 64-bit values, next to the `.raw` files if there is no `--out-dir`. Files that
are already converted are skipped (`--overwrite` converts them again). Only MS1 and MS2 spectra are written. It needs
`fastdia-raw`, like reading `.raw` directly.

mzML from other converters works too. DIA-NN silently skips mzML files without an index;
`tools/mzml_index.py plain.mzML indexed.mzML` adds one. With msconvert:

```bash
msconvert run1.raw --mzML --zlib --filter "peakPicking vendor msLevel=1-" -o mzml/
```

For overlapping (staggered) windows, add `--filter "demultiplex optimization=overlap_only"` before the peak picking.

**FASTA:** UniProt format. Gene names come from the `GN=` field. Contaminants can be added to the same file.

## 4. The predicted library

A library depends on the FASTA, the digest settings and the predictor. It is made once and serves every run and every
gradient length, because retention times are relative and calibrated for each run.

### Predicting with AlphaPeptDeep

```bash
fastdia predict-lib --fasta human.fasta --out-lib human.fdlib --instrument Exploris480 --nce 28 --label human
```

| Option | Default | Meaning |
|---|---|---|
| `--instrument NAME` | `Lumos` | instrument type of the fragment model: QE, QE+, QEHF, QEHFX, Exploris, Exploris480; Lumos, Astral, Eclipse, Fusion; timsTOF; SciexTOF; ThermoTOF |
| `--nce X` | 30 | normalised collision energy of your method |
| `--decoys MODE` | `predicted` | `predicted`: shuffled FASTA, same model; `mutated`: two residues changed, target intensities kept (error rates come out too low) |
| `--label NAME` | | name stored in the library |
| `--model FILE` | bundled | converted AlphaPeptDeep weights; also `$FASTDIA_MODEL_DIR` or `~/.fastdia/models/` |

All digest options of [section 5](#5-run-a-search) apply.

### Find or make the library automatically

`tools/fastdia_run.py` keeps libraries in `~/.fastdia/libraries` (or `$FASTDIA_LIB_DIR`, or `--lib-dir`), named after the
FASTA and a key of its content and settings. If the library exists it is reused; otherwise the script makes it, then
searches:

```bash
python tools/fastdia_run.py --fasta human.fasta --run run1.raw --predictor alphapeptdeep --generate \
    --apd-instrument Exploris480 --apd-nce 28 --out report.tsv
python tools/fastdia_run.py --library human --run run2.raw      # select a saved library by label
python tools/fastdia_run.py --list                              # what is saved
```

| Option | Meaning |
|---|---|
| `--predictor` | `diann` (default) or `alphapeptdeep` |
| `--diann FILE` | the DIA-NN program, for `--predictor diann` |
| `--generate` | make a missing library without asking; needed in scripts |
| `--library X` | use this library: label, name from `--list`, `.fdlib`, or a DIA-NN `.predicted.speclib`, `.parquet` or `.tsv` |
| `--apd-instrument`, `--apd-nce`, `--apd-model` | as `--instrument`, `--nce`, `--model` above |
| `--apd-backend python` | predict with the original AlphaPeptDeep in PyTorch, with `--apd-device cpu`, `gpu` or `mps` ([environment](install.md#python-environment-for-the-helper-scripts)) |

With `--predictor diann`, DIA-NN digests the FASTA and predicts targets and shuffled decoys; the result is converted to
`.fdlib`. DIA-NN is not needed after that.

### Modifications

`fastdia mods` lists the common modifications with their names, `fastdia mods --all` all of UniMod. Names follow
Spectronaut:

- residues: `Phospho (S)`, or several at once: `Phospho (STY)`
- termini: `Acetyl (Protein N-term)`, `Acetyl (Peptide N-term)`, `Amidated (Protein C-term)`
- a terminus with a given residue: `Gln->pyro-Glu (Peptide N-term Q)`

```bash
fastdia predict-lib --fasta human.fasta --out-lib phospho.fdlib \
    --variable-mods "Acetyl (Protein N-term), Oxidation (M), Phospho (STY)" --var-mods 3
```

A residue carries at most one modification. At most 4,096 forms are generated per peptide. DIA-NN cannot express
terminal modifications restricted to one residue; they are left out of DIA-NN libraries with a warning.

### Library size and time

Prediction and search time grow with the number of precursors, which `predict-lib` prints before it starts.

- **Variable modifications multiply it.** Compared with the defaults, adding `Deamidated (NQ)` gives about 5 times as many
  precursors and `Phospho (STY)` about 16 times (at 5 per peptide). Lower `--var-mods` or add only what you need.
- **TrEMBL entries** add many near-copies of the same proteins. Use reviewed (Swiss-Prot) entries unless you need them.
- **Charge and m/z range:** set `--min-mz` and `--max-mz` to your DIA range. Charge 4 adds about half as many
  precursors again to charges 2-3.

The reviewed human proteome with default settings gives 2.77 million target precursors, and as many decoys.

### Import a library

```bash
fastdia import-lib --lib library.tsv --decoy-lib decoys.tsv --out-lib library.fdlib --fasta human.fasta
fastdia lib-info library.fdlib
```

The table needs DIA-NN's column names (`Modified.Sequence`, `Precursor.Charge`, `RT`, `Protein.Ids`, `Product.Mz`,
`Relative.Intensity`, `Fragment.Type`, `Fragment.Series.Number`, `Fragment.Charge`) or the older DIA-NN / Spectronaut names
(`ModifiedPeptide`, `PrecursorCharge`, `Tr_recalibrated`, `ProductMz`, `LibraryIntensity`, ...). Precursors with unknown
modifications are skipped and counted. Without `--decoy-lib`, mutated decoys are added. `--fasta` adds gene names.

`fastdia subset-lib --lib library.fdlib --keep precursors.tsv --out-lib small.fdlib` keeps the precursors of a table with a
`Precursor.Id` column, and their decoys. An optional `iRT` column replaces the predicted retention times.

A `.fdlib` stores its settings. If a search asks for different digest settings, fastdia warns and uses the library as it is.

## 5. Run a search

```bash
fastdia search --lib human.fdlib --run run1.raw --run run2.raw --out report.tsv --threads 16
```

**Input and output**

| Option | Default | Meaning |
|---|---|---|
| `--lib FILE` | | library: `.fdlib`, or a table as in [Import a library](#import-a-library) |
| `--run FILE` | | `.raw` or `.mzML`; repeat for more runs |
| `--out FILE` | `report.tsv` | report, one file for all runs |
| `--threads N` | all cores | |
| `--fdr Q` | 0.01 | precursor q-value cut-off of the report |
| `--fasta FILE` | | adds gene names to a library without them. Without `--lib`, a simple built-in predictor makes the library: for testing only |
| `--save-lib FILE` | | save the library built for this search |

**Digest** (used when a library is made)

| Option | Default | Meaning |
|---|---|---|
| `--missed-cleavages N` | 1 | trypsin: after K/R, not before P |
| `--min-length N`, `--max-length N` | 7, 52 | peptide length |
| `--min-charge N`, `--max-charge N` | 2, 3 | precursor charge |
| `--min-mz X`, `--max-mz X` | 400, 1200 | precursor m/z |
| `--fixed-mods LIST` | `Carbamidomethyl (C)` | comma-separated, `none` for none |
| `--variable-mods LIST` | `Acetyl (Protein N-term), Oxidation (M)` | comma-separated, `none` for none |
| `--var-mods N` | 5 | variable modifications per peptide |
| `--no-met-excision` | | keep the initiator Met only |
| `--top-fragments N` | 12 | fragments per precursor |

**Search mode**

| Option | Default | Meaning |
|---|---|---|
| `--scout-top N` | off | [scout-then-expand](how-it-works.md#scout-then-expand-search) with N peptides per protein; 3 to 5 is a good start |
| `--scout-q Q` | 0.05 | q-value at which the scout accepts a protein |
| `--second-pass` | off | recalibrate on all hits and search again: slower, a few percent more precursors |

**Parts of the scoring** (all on by default; each option turns one off, see [How it works](how-it-works.md#searching-a-run))

| Option | Turns off |
|---|---|
| `--no-stage2` | rescoring with boosted trees, including the borderline model |
| `--no-borderline` | the second model for peaks near the 1 % cutoff |
| `--no-ext-features` | the additional peak scores in that step |
| `--no-protein-evidence` | the second classification with protein context |
| `--no-protein-expectation` | the intensity expected from the protein |
| `--no-deconvolve` | the fit of overlapping precursors |
| `--no-matched-filter` | the MS1 + MS2 matched filter |
| `--no-detection-features` | the scores for sparse peaks |
| `--no-ladder` | b/y ladder continuity |
| `--no-ratio-dev` | the MS2/MS1 ratio against its expected value |

### Log and progress

Every step prints a line with the time since the start:

```
[0:26] Reading run 1 of 2: a.mzML
[0:28] Calibrating
[0:44] Searching the whole library
[0:59] 4,543 precursors at 1% FDR, search 31.6 s
```

Long steps also print lines such as `progress: [18.3%] predicting spectra, ... about 21 min left`, every 30 s.
`FASTDIA_PROGRESS=N` sets the seconds between them; 0 turns them off. Everything goes to stderr.

### Report columns

| Column | Content |
|---|---|
| `run` | run name |
| `modified_sequence` | sequence with modifications, for example `M(UniMod:35)` |
| `stripped_sequence`, `charge` | sequence without modifications, charge |
| `precursor_id` | modified sequence + charge, as DIA-NN's `Precursor.Id` |
| `mz` | precursor m/z |
| `decoy` | 0 = target, 1 = decoy |
| `proteins` | proteins of the precursor in the library |
| `rt_pred_norm`, `rt_obs` | predicted retention time (relative), observed retention time (minutes) |
| `score`, `qvalue` | classifier score, precursor q-value |
| `quantity` | sum of the 3 largest fragment areas |
| `protein_group`, `pg_qvalue` | proteins of the precursor, `;`-separated (no parsimony), and their q-value |
| `genes`, `gg_qvalue` | gene names (the accession if unknown), and their q-value |

**Filter targets (`decoy` = 0), and on both levels for proteins:** `qvalue <= 0.01` and `pg_qvalue <= 0.01` for protein
groups, `qvalue <= 0.01` and `gg_qvalue <= 0.01` for genes. The log prints both counts.

## 6. Compare with DIA-NN

```bash
python tools/compare_with_diann.py --fasta human.fasta --run run1.mzML --run run2.mzML \
    --fastdia build/fastdia --diann /path/to/diann --threads 16 --out-dir comparison
```

Both programs search the same predicted library with matched settings, so the comparison is about the search and not the
predictor. `summary.md` and `summary.tsv` give time, identifications, overlap, and agreement of retention times and
quantities per run; `precursors.tsv` lists every precursor with both results.

| Option | Meaning |
|---|---|
| `--diann-run run1.raw` | give DIA-NN the original file instead of the mzML (same base name) |
| `--diann-report FILE`, `--fastdia-report FILE` | use an existing result |
| `--diann-extra "..."` | more DIA-NN options |
| `--scout-top N` | run fastdia in scout mode |
| `--stand-in` | no shared library: DIA-NN predicts its own, fastdia uses its test predictor |

## 7. Check the FDR with entrapment

```bash
python tools/entrapment.py make --fasta human.fasta --out human_entrap.fasta
python tools/fastdia_run.py --fasta human_entrap.fasta --run run1.raw --predictor alphapeptdeep --generate --out rep.tsv
python tools/entrapment.py evaluate --report rep.tsv
```

`make` adds a shuffled copy of every protein. `evaluate` reads a fastdia or DIA-NN report, prints the estimated real error
rate and warns when it is more than twice the reported one. The [method](how-it-works.md#measuring-the-real-error-rate)
also works with a foreign proteome, which is a more realistic test.

## 8. Try it without data

```bash
fastdia bench --proteins 2000                                                 # simulate, search, print timings
fastdia simulate --proteins 500 --out-mzml syn.mzML --out-fasta syn.fasta     # write a synthetic run
```

Synthetic data tests the program, not its sensitivity on real samples.

## 9. Scout-then-expand with DIA-NN

`tools/diann_scout.py` runs the [scout-then-expand search](how-it-works.md#scout-then-expand-search) with DIA-NN as the
search engine (1.9 or later, Linux or Windows):

```bash
python tools/diann_scout.py --diann /path/to/diann --fasta human.fasta --run run1.raw --run run2.raw \
    --scout-top 3 --threads 16 --out-dir scout_out
```

1. **Scout:** DIA-NN predicts and searches the top N peptides of every gene.
2. **Gate:** a gene passes when one of its proteotypic precursors, target or decoy, reaches `--scout-q` in any run.
3. **Expand:** DIA-NN predicts and searches all peptides of these genes with the scout's mass accuracy and scan window.

The result is `report.parquet` in the output folder. **Filter precursors on `Scout.Q.Value`, not `Q.Value`:** the expand step
searches the scout peptides a second time among mostly present proteins, which makes their plain q-values too low.

| Option | Default | Meaning |
|---|---|---|
| `--scout-top N`, `--scout-q Q`, `--fdr Q` | 3, 0.05, 0.01 | peptides per gene, gate, final cut-off |
| `--scout-by` | `gene` | `protein`: top N per FASTA entry; not for a FASTA with TrEMBL |
| `--scores FILE` | | your own peptide ranking (peptide, score) |
| `--via` | `fasta-filter` | `library`: filter one full predicted library instead of predicting in both steps; for repeated searches with one FASTA |
| `--no-reuse-calibration` | | let DIA-NN optimise mass accuracy again in the expand step |
| `--compare-full` | | also run the normal search and compare |
| `--diann-extra`, `--expand-extra` | | more DIA-NN options for all searches, or for the expand step only |
| `--dry-run` | | write the scout list and show the first command |

The protein-level error rate of this workflow has not been validated. Check it with entrapment, and pass the ratio
that `summary.md` prints to `entrapment.py evaluate --ratio`.

## 10. HeLa QC mode

[QC mode](qc-mode.md) describes `fastdia qc`; [Training the QC model](qc-training.md) describes how to make the model.

| Option of `fastdia qc` | Default | Meaning |
|---|---|---|
| `--lib FILE` | | panel library |
| `--model FILE` | | frozen network (`.fdqc`); without it, classifiers are trained on the run |
| `--run FILE` | | repeat for more runs |
| `--out FILE` | `report.tsv` | precursor report |
| `--qc-json FILE` | `<run>.qc.json` | metrics, verdict and flags |
| `--dump-features FILE` | | write every candidate's scores, to train a model |

## Limitations

- No ion mobility (timsTOF).
- No match-between-runs, cross-run normalisation or LFQ protein quantities.
- A whole run is held in memory.
