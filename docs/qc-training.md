# Training the HeLa QC model

```mermaid
flowchart LR
    A[QC runs] --> C[1 Panel: precursors seen<br/>in most training runs]
    B[DIA-NN and Spectronaut<br/>reports] --> C
    C --> D[2 Peak groups<br/>from every run]
    D --> E[3 Train the network]
    E --> F[4 Test on held-out runs<br/>with entrapment]
    F -->|below 1 % real error| H[Model and panel for<br/>the instrument PC]
    F -->|above 1 %| X[Do not use:<br/>add runs or check labels]
```

`fastdia qc-train` does all four steps. What the model is and how to use it: [HeLa QC mode](qc-mode.md).

One model fits one **instrument + method + load range**, for example "Exploris 480, FAIMS, 25 min, 250 pg-1 ng". Train a
separate model for each, or test the model on held-out runs from the other instrument before you trust it.

## What you need

| | |
|---|---|
| Runs | Thermo `.raw` or centroided mzML. 30 runs are enough for a first model; hundreds are better. The file name without its extension is the run name, and must be unique. |
| Labels | Search results of the same runs from DIA-NN and/or Spectronaut, as `.tsv` or `.csv` with a decimal point. DIA-NN: `Run`, `Precursor.Id`, `Q.Value`, `RT`. Spectronaut: `R.FileName`, `EG.PrecursorId`, `EG.Qvalue`, `EG.ApexRT`. One file can hold many runs. |
| Library | A fastdia `.fdlib` of the HeLa FASTA **plus an entrapment proteome** (for example Arabidopsis), with predicted decoys ([library](usage.md#4-the-predicted-library)). Search the label runs with the **same FASTA**. |

DIA-NN 2 writes `.parquet` reports. `tools/qc/train_qc.py` (below) converts them; it needs `pyarrow`, which is in the
conda environment.

## From a FASTA, in one command

In the [browser interface](gui.md), open **Train the QC model**. Or in a terminal:

```bash
# 1. the FASTA: proteome + entrapment proteome, each a file or a UniProt ID/name (downloaded once)
python tools/qc/train_qc.py --proteome human --entrapment arabidopsis --workdir D:/qc/model --until fasta
# 2. search the QC runs in Spectronaut and/or DIA-NN with the FASTA it printed (D:/qc/model/fasta/human+arabidopsis.fasta)
# 3. library and training (same settings as your label searches)
python tools/qc/train_qc.py --proteome human --entrapment arabidopsis --workdir D:/qc/model \
    --diann "C:/DIA-NN/diann.exe" --runs D:/qc/runs --labels D:/qc/spectronaut/Report.tsv \
    --min-length 7 --max-length 52 --missed-cleavages 2 --reference-runs "*250pg*" --until train
```

## With a library you have

```bash
fastdia qc-train --lib human_ath.pdecoy.fdlib --entrapment arabidopsis.fasta --run D:/qc/runs \
    --labels diann.tsv --labels spectronaut.tsv --out-dir D:/qc/model --label "HeLa QC Exploris 480 25 min"
```

| Option | Default | Meaning |
|---|---|---|
| `--lib FILE` | | full library, entrapment proteins included |
| `--run FILE` or folder | | repeat for more; from a folder, every `.mzML` and `.raw` file |
| `--labels FILE` | | repeat for more. A precursor is a positive when every report that covers the run has it |
| `--any-label` | off | a precursor is a positive when any report has it |
| `--entrapment FILE` | | FASTA of the proteins that cannot be in the sample; without it, the real error rate is not checked |
| `--out-dir DIR` | | folder for the results |
| `--test-runs NAME` | random 10 % | runs kept out of the panel and the training, used only to test; wildcards allowed |
| `--reference-runs NAME` | all training runs | runs that define the normal range for the flags; leave out runs that were bad |
| `--min-frac F` | 0.5 | a precursor joins the panel when it is in this share of the training runs |
| `--epochs N` | 20 | passes over the training data |
| `--seed N` | 1 | random test runs, entrapment sample and network start |
| `--job K/N` | | prepare only every Nth run, see below |

Run the same command again to continue after an interruption, or after adding runs. A finished run is reused as long as
its file, its labels, the panel and the settings are the same.

**Several computers, or a Slurm cluster:** N jobs share the work, then one run without `--job` trains the model.

```bash
#SBATCH --array=0-9
fastdia qc-train ... --job $SLURM_ARRAY_TASK_ID/10
```

## Check the result before using it

`test.tsv` in the output folder has one row per test run:

| Column | What you want to see |
|---|---|
| `precursors` | close to `reported_in_panel` |
| `reported_in_panel` | panel precursors that the label reports have for this run |
| `entrapment_fdp` | the real error rate, estimated from entrapment: **below 1 %** on every test run. If it is higher, do not use the model; train with more runs, or without `--any-label` |

The log shows the training and test loss of every epoch. The test loss should go down and then level off. If it rises
while the training loss keeps falling, lower `--epochs`.

## Use it

Copy `panel.fdlib` and `model.fdqc` from the output folder to the instrument PC. Then, for every QC run:

```bash
fastdia qc --lib panel.fdlib --model model.fdqc --run QC_run.raw --out qc_report.tsv
```

The model file is plain text. Its `info` lines hold the training runs, the labels and the entrapment result. `fastdia qc`
warns when a model has no entrapment result.

To set a new normal range without training again, for example after a column change:

```bash
fastdia qc --lib panel.fdlib --model model.fdqc --set-reference --run good1.raw --run good2.raw --run good3.raw
```

Train again when the instrument, gradient, window scheme or load range changes, and after major service.

## How it trains

- **Panel:** the reported precursors at their median retention time, scaled to each run's range, plus as many entrapment
  precursors at their predicted retention time.
- **Positives:** the peak group closest to the reported retention time, within 0.3 min.
- **Negatives:** peak groups of decoys, and those of a reported precursor more than 0.9 min away; five per positive.
- **Left out:** precursors that are not in the reports, because they may be real, and entrapment precursors.
- **Network:** two hidden layers (64 and 32 units), both classes weighted equally, Adam. The result does not depend on
  the number of threads.

## Known limits

- Validated on 3 runs only (2 for training). A pretrained model has not been shown to beat classifiers trained on each
  run.
- Protein-level FDR in QC mode is not controlled.
- The entrapment precursors use predicted retention times, while the panel uses observed ones, so the entrapment estimate
  may be optimistic.
- With few training runs the normal range is too narrow, because the panel was made from the same runs.
