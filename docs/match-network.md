# The matching network: how to run it

An experiment on `branch-optim`, separate from the fastdia releases. It trains a network to decide whether raw signal
matches an entry of a predicted library, whatever the sample. What it does inside is in
[match-network-technical.md](match-network-technical.md).

```mermaid
flowchart LR
    A[Runs .mzML +<br/>DIA-NN / Spectronaut reports] --> B[extract] --> C[train<br/>on the GPU] --> D[test<br/>unseen runs and species] --> E[rules<br/>what did it learn?]
```

## What you need

| | |
|---|---|
| Programs | `fastdia-match.exe` and `fastdia.exe` from the ready-made package, or built from this branch ([usage.md](usage.md), section 1) |
| Runs | Centroided mzML. Convert Thermo files with `ThermoRawFileParser -d=raw_folder -o=mzml_folder -f=2` |
| Labels, for training | The DIA-NN `report.parquet` and/or the Spectronaut report of the same runs. Spectronaut needs the columns `R.FileName`, `EG.PrecursorId`, `EG.Qvalue` and **`EG.ApexRT`** |
| Library | One `.fdlib` per species, with Arabidopsis added so the real error can be measured (step 2) |
| Disk | About 0.2 GB per training run (0.3 GB with pretraining), plus 20 GB |

Test samples do not need labels. Without them you still get the number of precursors and the real error.

## Step 1. Install PyTorch for the GPU, once

In the Anaconda or Miniforge Prompt:

```bat
conda create -n match python=3.12 numpy pandas pyarrow -c conda-forge
conda activate match
pip install "torch==2.14.*" --index-url https://download.pytorch.org/whl/cu126
python -c "import torch; print(torch.cuda.is_available(), torch.cuda.get_device_name(0))"
```

The last line must print `True` and the name of the card. If it prints `False` or an error, update the NVIDIA driver.

## Step 2. Make the libraries, once per species

`fastdia.exe` here is the installed one, because it brings the prediction model. From the folder of this package:

```bat
python tools\fetch_fasta.py human --out D:\match\human.fasta
python tools\fetch_fasta.py mouse --out D:\match\mouse.fasta
python tools\fetch_fasta.py arabidopsis --out D:\match\arabidopsis.fasta
copy /b D:\match\human.fasta+D:\match\arabidopsis.fasta D:\match\human_ath.fasta
copy /b D:\match\mouse.fasta+D:\match\arabidopsis.fasta D:\match\mouse_ath.fasta
fastdia predict-lib --fasta D:\match\human_ath.fasta --out-lib D:\match\human_ath.fdlib --instrument Exploris480 --missed-cleavages 2
fastdia predict-lib --fasta D:\match\mouse_ath.fasta --out-lib D:\match\mouse_ath.fdlib --instrument Exploris480 --missed-cleavages 2
```

An `.fdlib` you already have with Arabidopsis in it works too. Use the digest settings of your label searches.

## Step 3. A first try with the three 250 pg HeLa runs

This takes little data and shows that everything works on the machine. Save it as `D:\match\first.json`, with your own file
names. Use `/` in the paths:

```json
{
  "fastdia_match": "C:/match-package/bin/fastdia-match.exe",
  "fastdia": "C:/match-package/bin/fastdia.exe",
  "workdir": "D:/match/first",
  "samples": [
    {"name": "HeLa_250pg", "role": "train",
     "library": "D:/match/human_ath.fdlib", "entrapment_fasta": "D:/match/arabidopsis.fasta",
     "runs": ["D:/match/hela/*.mzML"],
     "labels": ["D:/match/hela/report.parquet", "D:/match/hela/*_Report.tsv"]}
  ],
  "networks": ["set", "graph"],
  "test_runs": ["*_03"],
  "threads": 16,
  "jobs": 2
}
```

```bat
python tools\match\match.py check D:\match\first.json
python tools\match\match.py all D:\match\first.json
```

`check` finds wrong paths, names that do not match and a missing GPU before anything long starts. If `all` stops, run it again:
finished runs are skipped. Two training runs are too few to judge the idea. They only show that it runs.

## Step 4. The real training

Use a new `workdir` and all the samples. Train on the human ones and only test on mouse and Drosophila:

```json
  "samples": [
    {"name": "HeLa_digest", "role": "train", "library": "...", "entrapment_fasta": "...", "runs": ["..."], "labels": ["..."]},
    {"name": "HEK",         "role": "train", "library": "...", "entrapment_fasta": "...", "runs": ["..."], "labels": ["..."]},
    {"name": "U2OS",        "role": "train", "library": "...", "entrapment_fasta": "...", "runs": ["..."], "labels": ["..."]},
    {"name": "mouse_oocytes", "role": "test", "library": "...", "entrapment_fasta": "...", "runs": ["..."], "labels": ["..."]},
    {"name": "Drosophila",    "role": "test", "library": "...", "entrapment_fasta": "...", "runs": ["..."], "labels": []}
  ],
  "test_runs": []
```

With `test_runs` empty, 10 % of the runs of each training sample (at most 5) are also held out. A training sample needs labels;
leave it out if it has none yet.

## The networks you can compare

| `networks` | What it is |
|---|---|
| `set` | sees each fragment's signal and prediction |
| `graph` | the same, plus which fragments are neighbours in the peptide, which are b/y pairs, and which rise and fall together |
| `set+pretrain`, `graph+pretrain` | first learns without labels: one fragment, or MS1, is hidden and predicted from the rest (Noise2Void idea) |
| `set+pretrain+errors`, `graph+pretrain+errors` | also sees how wrong those predictions are. Up to 13 extra passes per peak, so much slower |

`set` and `graph` are trained by default. All of them learn from the same labels and are tested on the same held-out runs.

**To try the pretraining**, add this to the config of step 3 or 4, then run `all` again:

```json
  "networks": ["set", "graph", "set+pretrain", "graph+pretrain"],
```

Leave the two `+errors` networks for later, if the pretraining helps. **To see how much is chance**, set `"repeats": 3` in `train`: every
network is then trained three times, with other random numbers and the same held-out runs. That takes three times as long:

```json
  "train": {"repeats": 3}
```

You can use the same `workdir`. Trained networks are kept. The runs are cut out again when a network needs something the old files lack: the
ion numbers (`graph`), or targets that nobody reported (`pretrain`).

## Reading the result

Look at these tables in the `workdir`. `network` in them is the set network:

- **`test_summary.tsv`**. `real_error_percent` must be below 1; if not, ignore the other numbers. Then compare `precursors` with
  the `fastdia` line of the same run, and `found_percent_shared` with `found_percent_only_in_this_species`: about equal means it
  learned to match, not to remember.
- **`compare.tsv`**: each network against the simpler one it is built on, for every run and seed. `gain_percent` counts only if
  `real_error_percent` is below 1. A gain of 1-2 % can be chance: trust it only if all repeats show it.
  `found_percent_weakest_tenth` is the share found of the weakest tenth of the labels, where fastdia loses most.
- **`model\pretrain_..._check.tsv`**: did the pretraining learn anything? `signal_explained_percent` should be above 0 (the
  simulated runs give 2-10 % for reported peaks after a short training). `invented_percent` for wrong peaks should be low; if not, it makes noise look like a peak.
- **`rules.tsv`**: what is still found when one rule is broken on purpose.

The files `model\..._history.tsv` have the loss of every epoch. If the validation loss rises while the training loss falls, it needs more runs.

## Settings you may want to change

| Setting | Default | Meaning |
|---|---|---|
| `networks` | `["set", "graph"]` | which networks to train and test |
| `unlabelled` | 40,000 | unreported targets per run, only for the pretraining |
| `train.repeats` | 1 | trainings of each network, with seeds `train.seed`, `train.seed` + 1, ... |
| `train.pretrain_rows` | 30,000,000 | how long the pretraining runs |
| `label_mode` | `consensus` | `consensus`: only what all tools report. `any`: what at least one reports |
| `threads`, `jobs` | 16, 2 | runs extracted at once and threads for each; their product should not exceed the number of cores |
| `train.rows_total` | 60,000,000 | how long it trains |
| `train.batch` | 2048 | lower it if the GPU runs out of memory |
| `train.shard_gb` | 4 | training data read at a time; up to about 4 times this much RAM is used |
| `train.start_from` | empty | a trained network (`model\match.pt`, ...) to go on from, for example to fine-tune on one sample (use a new `workdir` with only that network in `networks`, and a lower `train.lr`, such as 0.0001) |

To search one new run with a trained model:

```bat
python tools\match\match.py score D:\match\first.json --run NEW.mzML --library D:\match\human_ath.fdlib --out new_report.tsv --network graph
```

The whole path is tested on simulated runs with `python tools/match/test_match.py build/fastdia build/fastdia-match`.
