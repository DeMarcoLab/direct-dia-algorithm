# HeLa QC mode

`fastdia qc` analyses a HeLa quality-control run in about 8 seconds (4 cores) and reports whether the instrument
performs as usual. It searches a **panel** of about 20,000 precursors that earlier QC runs contained, and scores them
with a **network trained once** on those runs, so nothing is trained per run.

```mermaid
flowchart LR
    subgraph once [Once: train on earlier QC runs]
        A[HeLa runs and their<br/>DIA-NN / Spectronaut results] --> T[Training]
        T --> M[Model .fdqc]
        T --> P[Panel library .fdlib]
    end
    subgraph daily [Every QC run]
        R[New HeLa run] --> Q[fastdia qc]
        M --> Q
        P --> Q
        Q --> J[Verdict, metrics, flags]
    end
```

## Use

```bash
fastdia qc --lib hela_panel.fdlib --model hela_qc.fdqc --run QC_run.raw --out qc_report.tsv
```

In the browser interface: **HeLa QC check**. The command writes the precursor report and `QC_run.qc.json`:

| Entry | Content |
|---|---|
| `status` | `ok`, `check` (something is unusual) or `no reference` (the model holds no reference runs) |
| `flags` | metrics more than 3 robust standard deviations from the reference runs |
| `metrics` | precursors, peptides, protein groups and genes at 1 %, share of the panel found, MS1/MS2 mass error, retention-time error and position, peak width, cycle time, quantity, MS1/MS2 signal, spectrum counts |
| `reference` | the reference range and z-score of each metric |
| `timing_s` | time per step |

## Limits

- **One model per instrument and method**, for example "Exploris 480, 25 min, 250 pg". Test a model on held-out runs
  before using it elsewhere.
- **Use the precursor count, not the protein count.** In a test on three runs (leave-one-out, Arabidopsis entrapment)
  the real precursor error rate was 0.5 % at a reported 1 %, but the protein-level error rate was at or above 1 %: the
  panel pre-selects proteins, which the protein FDR does not account for.
- It finds only peptides in the panel. It is not a replacement for a full search.

## How the model stays honest

The network sees only a candidate's signal, never which precursor it is. Decoys go through the same extraction and the
same network, and q-values come from target-decoy competition as in a normal search. Labels for training: positives are
panel precursors that DIA-NN and Spectronaut both report, at the reported retention time; negatives are decoy
candidates and wrong peaks of labelled precursors; other target candidates are left out. Always test a new model with an
entrapment proteome: [Training the QC model](qc-training.md) does this by default.
