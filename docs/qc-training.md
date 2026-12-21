# Training the HeLa QC model on a full dataset

```mermaid
flowchart LR
    A[QC runs<br/>mzML] --> C[1 Build the HeLa panel]
    B[DIA-NN and Spectronaut<br/>reports] --> C
    C --> D[2 Extract features<br/>from every run]
    D --> E[3 Train the network]
    E --> F[4 Test on held-out runs<br/>with entrapment]
    F -->|below 1 % real error| G[5 Add reference ranges]
    G --> H[Model file for<br/>the instrument PC]
    F -->|above 1 %| X[Do not use:<br/>add runs or check labels]
```

## The short way: one command, or the interface

In the [browser interface](gui.md), open **Train the QC model**. Or in a terminal:

```bash
# 1. the FASTA: proteome + entrapment proteome, each a file or a UniProt ID/name (downloaded once)
python tools/qc/train_qc.py --proteome human --entrapment arabidopsis --workdir D:/qc/model --until fasta
# 2. search the QC runs in Spectronaut and/or DIA-NN with the FASTA it printed (D:/qc/model/fasta/human+arabidopsis.fasta)
# 3. library, config and training (same settings as your label searches)
python tools/qc/train_qc.py --proteome human --entrapment arabidopsis --workdir D:/qc/model \
    --diann "C:/DIA-NN/diann.exe" --runs D:/qc/mzml --labels D:/qc/spectronaut/Report.tsv \
    --min-length 7 --max-length 52 --missed-cleavages 2 --reference-runs "*250pg*" --until train
```

It runs the steps below for you and resumes where it stopped. The rest of this page explains them one by one.


This page takes you from a folder of QC runs to a trained model that `fastdia qc` uses to analyse a new HeLa run
in seconds. It is written so someone else in the lab can retrain it, for example for a new instrument. Why the
QC mode exists, how it works and its pilot results are in
[proposal-pretrained-hela-model.md](reports/proposal-pretrained-hela-model.md). The command-line reference is in
[usage.md](usage.md), section 10.

One model fits one **instrument + method + load range**, for example "Exploris 480, FAIMS, 25 min, 250 pg-1 ng".
A model trained on Exploris runs is not expected to work on Astral runs. Train a separate model for each, or
test it on held-out runs from the other instrument before you trust it.

## What you need

| | |
|---|---|
| Runs | Centroided, indexed mzML (ThermoRawFileParser `-f=2`, usage.md section 3). 30 runs is enough for a first model; hundreds is the goal. Use one file name per run: the name without its extension is the run name. |
| Labels | Search results for the same runs from DIA-NN (`report.parquet` or `.tsv`) and/or Spectronaut (normal report with `EG.PrecursorId`, `EG.Qvalue`, `EG.ApexRT`, `R.FileName`). One file can hold many runs, or use one file per run. Search them with the **same FASTA** as the library below. |
| Library | A fastdia `.fdlib` of the HeLa FASTA **plus an entrapment proteome** (we use Arabidopsis), made once with DIA-NN-predicted decoys (usage.md section 4). |
| fastdia | Built from this branch (`fastdia qc` and `fastdia subset-lib` must exist: `fastdia help`). |
| Python | The `fastdia` conda environment (numpy, pandas, pyarrow). No GPU and no PyTorch are needed. |
| Machine | One workstation is enough: with 36 threads and `jobs: 4`, `threads: 8`, the per-run step takes about 40 s per run, so 500 runs take about 1.5 h. Training takes minutes to an hour. A Slurm cluster also works (below). Plan for 64 GB of memory when training on 500 runs; less for fewer. |

## Step by step

### 1. The library, once

```bash
# HeLa (human) FASTA + Arabidopsis entrapment in one FASTA
cat human_swissprot.fasta arabidopsis_reviewed.fasta > human_ath.fasta
python tools/diann_library.py --fasta human_ath.fasta --diann /path/to/diann --generate --decoys predicted \
    --threads 32 --label human_ath
# -> ~/.fastdia/libraries/human_ath.<key>.pdecoy.fdlib  (and .parquet)
python tools/qc/entrapment_ids.py --library ~/.fastdia/libraries/human_ath.<key>.parquet \
    --entrap-fasta arabidopsis_reviewed.fasta --out human_ath.entrap_ids.txt
```

Search the label runs with DIA-NN and Spectronaut using `human_ath.fasta` too, so the labels and the library
describe the same peptides. (Without entrapment you can still train, with `"entrapment_ids": ""`, but nothing
then checks the model's real FDR, so the model's q-values are not yet validated.)

### 2. The config

```bash
python tools/qc/train_pipeline.py --config qc_train.json init      # writes an example to edit
```

```json
{
  "fastdia": "build/fastdia",
  "library": "C:/fastdia/libraries/human_ath.0123abcd.pdecoy.fdlib",
  "runs": ["D:/qc/exploris/*.mzML"],
  "labels": ["D:/qc/diann/report.parquet", "D:/qc/spectronaut/*_Report.tsv"],
  "label_mode": "consensus",
  "entrapment_ids": "C:/fastdia/libraries/human_ath.entrap_ids.txt",
  "test_runs": [],
  "test_frac": 0.1,
  "reference_runs": [],
  "panel_min_frac": 0.5,
  "workdir": "D:/qc/model_exploris_2026-12",
  "threads": 8,
  "jobs": 4,
  "model_name": "hela_qc_exploris",
  "label": "HeLa-QC Exploris 480 FAIMS 25min 250pg-1ng",
  "note": "labels: DIA-NN 2.7 + Spectronaut 20, human SP + Arabidopsis entrapment",
  "train": {"hidden": "64,32", "epochs": 20, "neg_ratio": 5}
}
```

Relative paths are relative to the config file. The keys:

- `label_mode`: `consensus` uses a precursor as a positive only when every label source reports it for that run.
  This is the cleanest choice. `any` uses the union. A run with only one source is labelled by that source.
- `test_runs`: runs held out from everything (panel, training) and used only to test. Name them explicitly to
  hold out a whole month, a new column or another instrument. Leave it empty to hold out a random `test_frac`.
- `reference_runs`: runs whose QC metrics become the "normal" range for the z-scores and flags. The default is
  every training run. Leave out runs you know were bad.
- `panel_min_frac`: a precursor joins the panel when it is reported in at least this share of training runs.
  Use 0.5 for many runs. Lower it to keep more low-abundance precursors.
- `threads` × `jobs` should be at most the number of cores.

### 3. Run it

On a workstation (Windows, macOS or Linux):

```bash
python tools/qc/train_pipeline.py --config qc_train.json all
```

On a Slurm cluster:

```bash
python tools/qc/train_pipeline.py --config qc_train.json slurm    # writes <workdir>/slurm/*.sh
bash <workdir>/slurm/submit.sh
```

`submit.sh` runs step 1 (panel), then an array job with one task per run (at most `jobs` at once), then one job
that trains, tests and adds the reference. Set the partition, time and memory under `"slurm"` in the config.

Every step can be run alone (`panel`, `dump`, `train`, `test`, `reference`), and every step is **resumable**:
finished runs are skipped, so after a crash or a failed run just run the same command again. The split into
training and test runs is fixed the first time (`<workdir>/split.json`). Delete that file to draw a new split.

### 4. Check the result before using it

Look at `<workdir>/test_summary.tsv` and `<workdir>/logs/train.log`:

| Column | What you want to see |
|---|---|
| `precursors` | Close to the label tools (`label_source*`) on the same runs. On the 3-run pilot, the frozen model gave 89-98 % of DIA-NN's count. |
| `entrapment_fdp_percent` | **Below 1 %** on every test run. If it is higher, do not use the model. Train with more runs or `label_mode: consensus`, and report it. |
| `seconds` | About 8 s per run on 4 cores in the pilot. Most of that is calibration. |

`train.log` also prints the trainer's own estimate for each test run (IDs at 1 % with fastdia's rule) and the
loss per epoch. The test loss should go down and then level off. If it rises while the training loss keeps
falling, lower `epochs`.

The model file (`<workdir>/model/<model_name>.fdqc`) is plain text. Its `info` lines record the training runs,
labels, test results and the entrapment result. `fastdia qc` warns when a model has no entrapment line.

### 5. Use it

Copy two files to the instrument PC: `<workdir>/panel.fdlib` and `<workdir>/model/<model_name>.fdqc`. Then, for
every QC run:

```bash
fastdia qc --lib panel.fdlib --model hela_qc_exploris.fdqc --run QC_2026-12-21.mzML --out qc_report.tsv
```

`QC_2026-12-21.qc.json` holds the verdict: `status` (`ok` or `check`), `flags` (metrics more than 3 robust SDs from
the reference runs), all metrics and timings. Precursor counts are reliable. **Protein-group counts in QC mode
are not yet FDR-controlled** (pilot: real protein FDR at or above 1 %), so do not use them for decisions yet.

### 6. Retrain when things change

Retrain, or at least re-run `test` and `reference` on new runs, when the instrument, column, gradient, window
scheme or load range changes, and after major service. To add runs, add their mzML and labels and run `all`
again. Runs already done are reused. The panel and the split are kept unless you delete `panel.tsv`,
`panel.fdlib` and `split.json` in the workdir. Delete them when the new runs change what "a normal run" is.

## Files in the work folder

| Path | What |
|---|---|
| `split.json` | training and test runs |
| `labels/<run>.src<k>.tsv` | the label reports split per run (precursor, q-value, RT) |
| `panel.tsv`, `panel.fdlib` | the panel (training runs only, plus entrapment precursors) and its library |
| `train/<run>.npz` | training data per run (features and labels); `dump/` holds the per-run reports and QC JSON without a model |
| `model/<name>.fdqc` | the model |
| `test/`, `test_summary.tsv` | the model on the test runs |
| `reference/` | the model on the reference runs (source of the z-scores) |
| `logs/` | one log per command; the first place to look when a run fails |

## Known limits (2026-12-20)

- Validated so far only on 3 runs (2 for training). The numbers above are a plumbing and speed check, not
  evidence that a pretrained model beats per-run classifiers.
- Protein-level FDR in QC mode is not controlled yet (see above).
- The entrapment precursors use predicted RT, while the panel uses observed RT. If anything, the entrapment
  estimate may be optimistic.
- One model per instrument and method. The model does not adapt to a new instrument, so test it on held-out runs
  from that instrument first.
