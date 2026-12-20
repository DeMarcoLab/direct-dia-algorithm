# QC mode: check the instrument with a HeLa run in seconds

Many labs run a HeLa digest every day to see whether the mass spectrometer performs as usual. The QC mode
analyses such a run in about **8 seconds** and tells you whether it looks normal.

It is fast because it does not start from zero each time. It searches only for the ~20,000 peptides that earlier
HeLa runs always showed, and it uses a scoring model trained once on those earlier runs.

```mermaid
flowchart LR
    subgraph once [Once: train on earlier QC runs]
        A[Hundreds of HeLa runs] --> T[Training script]
        B[Their DIA-NN / Spectronaut results] --> T
        T --> M[Model file .fdqc]
        T --> P[Panel library .fdlib]
    end
    subgraph daily [Every QC run]
        R[New HeLa run .mzML] --> Q[fastdia qc<br/>~8 s]
        M --> Q
        P --> Q
        Q --> J[Verdict: ok / check<br/>+ numbers and flags]
    end
```

## Daily use

You need two files from whoever trained the model: the **panel library** (`.fdlib`) and the **model** (`.fdqc`).

```bash
fastdia qc --lib hela_panel.fdlib --model hela_qc.fdqc --run QC_2026-12-21.mzML
```

The program writes `QC_2026-12-21.qc.json`. Open it in any text editor:

- `status`: **ok**, or **check** if something is unusual.
- `flags`: what is unusual, for example `precursors lower than the training runs (14,100 vs median 17,500)`.
- `metrics`: the numbers. **precursors** (peptides found), mass error (`ms2_ppm_median`), retention-time shift
  (`rt_at_lib_50_min`), peak width (`fwhm_median_s`), signal (`ms1_tic_log10`, `ms2_tic_log10`) and more.

A flag means a value is more than 3 standard deviations from the training runs.

## Good to know

- One model fits one instrument and method (for example "Exploris 480, 25 min, 250 pg"). Do not use it for
  another instrument without testing.
- Peptide counts are reliable: the real error rate was 0.4-0.5 % at the nominal 1 % in the pilot.
  **Protein counts in QC mode are not yet reliable**, so use the peptide count.
- It only finds peptides seen in the training runs. That is fine for QC, but it is not a full analysis.

## Training a model

See [Training the QC model](qc-training.md). In short: one config file and one command, on a workstation or a
cluster. The design and the first results are in the [design report](reports/proposal-pretrained-hela-model.md).
