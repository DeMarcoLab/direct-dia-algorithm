# Getting started

From raw files to a results table. This page uses an [installed package](install.md), which includes everything it
needs.

## 1. What you need

- **Runs:** Thermo `.raw` files, or centroided mzML ([other formats](usage.md#3-prepare-the-input)).
- **A FASTA:** the reviewed (Swiss-Prot) proteome of your organism from UniProt. Avoid TrEMBL unless you need it:
  the unreviewed human proteome is more than ten times larger and makes every step slower.
- **Your method's collision energy** (NCE) and instrument.

## 2. Search in the browser

1. Open **fastdia** (desktop icon, Start menu or Applications). Your browser shows the interface.
2. Choose **Analyse runs** and add your runs: files, a folder or a wildcard.
3. Give the FASTA: a file, or a name such as `human`, which downloads the reviewed proteome from UniProt.
4. Set the instrument and collision energy, and check the modifications.
5. Press **Run**.

The first search with a FASTA predicts its library, which is the longest step. A bar shows the time left. The library
is saved in `~/.fastdia/libraries` and reused by every later search with the same FASTA and settings.

## 3. Or on the command line

```bash
fastdia predict-lib --fasta human.fasta --out-lib human.fdlib --instrument Exploris480 --nce 28
fastdia search --lib human.fdlib --run run1.raw --run run2.raw --out report.tsv
```

## 4. Read the report

`report.tsv` has one row per precursor (peptide + charge) and run. The main columns:

| Column | Meaning |
|---|---|
| `run` | the raw file |
| `stripped_sequence`, `charge` | the peptide and its charge |
| `decoy` | 0 for real peptides, 1 for decoys; ignore the decoy rows |
| `qvalue` | error rate at which this precursor is accepted; the report keeps 0.01 or lower |
| `quantity` | signal, for comparing runs |
| `protein_group`, `genes` | proteins and genes the peptide belongs to |
| `pg_qvalue`, `gg_qvalue` | the same error rate for the protein group and the gene |

**To count proteins, keep rows with `decoy` 0 and both `qvalue` and `pg_qvalue` at 0.01 or lower.** Counting every protein in the
precursor list gives more false proteins than 1 %. All columns: [report columns](usage.md#report-columns).

## If something goes wrong

- **A step is slow:** the log says how many precursors are being predicted. Many variable modifications or a TrEMBL
  FASTA multiply them ([library size](usage.md#library-size-and-time)).
- **`needs the Python library ...`** (source checkout): run `conda activate fastdia`.
- **`python tools/check_env.py`** (source checkout) lists what is installed and what is missing.
