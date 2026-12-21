# Step 2 predictors: AlphaPeptDeep vs DIA-NN

Question (Alex, 2026-12-16): what is the quality and the speed of AlphaPeptDeep compared with DIA-NN's built-in
predictor, as the step 2 predictor for fastdia?


## Setup

| | |
|---|---|
| Machine | cloud container, 4 cores, 16 GB RAM, no GPU |
| Data | HeLa_250pg_01 (Exploris 480, FAIMS CV -45, 25 min, 8 x 51 m/z windows over 400-800, HCD 28) |
| FASTA | UniProt human UP000005640, 2026-12-15 (263,886 entries incl. TrEMBL) |
| Search space | trypsin (no cut before P), 1 missed cleavage, length 7-30, charge 2-3, m/z 400-1200, CAM C fixed, Met-ox ≤ 1 |
| DIA-NN | 2.7.0 Academia, Linux, built-in predictor (RT, IM, MS2), top 12 fragments |
| AlphaPeptDeep | peptdeep 1.5.1, alphabase 1.11.0, pretrained_models_v3, instrument Exploris480 (QE model), NCE 28, CPU, b/y 1+/2+, top 12 fragments after fastdia's fragment filters |
| Same precursors | AlphaPeptDeep predicted DIA-NN's own precursor list (3,476,534), so only the predictor differs |

| DIA-NN search | `--lib <library> --f HeLa_250pg_01.mzML --threads 4 --qvalue 0.01`; MS1/MS2 mass accuracy and scan window automatic, quant MS2 (DIA-NN default), no MBR, one run |

## Answer in short

- **Speed:** AlphaPeptDeep on CPU took **2.5x longer** than DIA-NN's predictor on the same 3.48 M precursors
  (2,675 s vs 1,054 s on 4 cores). Peak memory was about the same (4.6 GB vs 5.2 GB).
- **Quality:** with the pretrained models, AlphaPeptDeep is **slightly worse** than DIA-NN on this run. RT is
  practically equal. Fragment intensities match the observed spectra a little less well (median cosine 0.92 vs
  0.94). Searching with its library gives **3.3 % fewer precursors** (19,526 vs 20,194) and 3.3 % fewer protein
  groups. 89 % of the precursors are found with both libraries.
- **So:** for tryptic, unmodified + Met-ox searches DIA-NN stays the better default. AlphaPeptDeep's value is
  elsewhere: open source (Apache-2.0), PTM models (phospho, GlyGly, acetyl, ...), GPU support, and fine-tuning
  on your own data. Fine-tuning is the main lever; published results show fine-tuned libraries beating both.
  Fine-tuning counts as training, which the project's no-training rule rules out today, so it would need Alex's decision.

## Speed and memory (step 2 only, full human FASTA)

| | DIA-NN 2.7 predictor | AlphaPeptDeep, 1 process x 4 threads | AlphaPeptDeep, 4 processes |
|---|---|---|---|
| Precursors predicted | 3,476,534 (RT, IM, MS2) | 100,000 subset (RT, MS2) | 3,476,534 (RT, MS2) |
| Wall time | **1,054 s** (incl. digest ~60 s) | 117 s per 100 k → ~4,100 s extrapolated | **2,675 s** (prediction 2,482 s + writing the TSV) |
| Rate | ~3,300 precursors/s | 853 precursors/s | 1,400 precursors/s |
| Peak memory | 5.2 GB | 1.8 GB | 4.6 GB (largest process) |
| Output | `.predicted.speclib` 0.97 GB | | `.tsv` 6.4 GB (DIA-NN loads it in 62 s vs 15 s for its own) |

- AlphaPeptDeep's single process keeps only ~2 of 4 cores busy. Its own multiprocessing mode is 1.5x faster, and
  the workflow uses it by default on CPU (`--processes`).
- Not measured here: GPU (`--apd-device gpu`, or `mps` on Apple silicon). The AlphaPeptDeep paper reports ~10x
  GPU vs CPU for a human library (~10 min vs ~100 min for 7.9 M precursors), which would make it faster than
  DIA-NN's CPU predictor.
- DIA-NN's timing ran while fastdia was compiling on 2 cores for about a minute, so it is slightly pessimistic for
  DIA-NN. An earlier clean run took 937 s.
- Either way this is a one-off per FASTA and digest settings: the library is cached.

## Prediction accuracy against the HeLa run

These are the 18,060 precursors identified at 1 % FDR with **both** libraries, which avoids favouring the library
that made the IDs. Observed values come from the DIA-NN search: apex RT, and fragment intensities summed over
the 3 MS2 scans nearest the apex in the precursor's isolation window, matched at 10 ppm. Fragments are the
union of both libraries' top-12 b/y ions; a predictor that leaves a fragment out gets 0 for it.

| | DIA-NN | AlphaPeptDeep |
|---|---|---|
| RT Pearson r / Spearman | 0.984 / 0.996 | 0.983 / 0.995 |
| RT median abs. error after calibration | 16.7 s | 17.6 s |
| RT 95th percentile abs. error | 57.2 s | 58.6 s |
| RT window holding 95 % (% of gradient) | 9.5 % | 9.7 % |
| MS2 median cosine (17,524 precursors) | **0.943** | 0.923 |
| MS2 median normalised spectral angle (sqrt) | **0.748** | 0.723 |
| MS2 share with cosine ≥ 0.9 | **63 %** | 57 % |
| Observed intensity in the predicted top 6 (median) | 92 % | 91 % |
| Precursors where this predictor has the higher cosine | 61 % | 39 % |

## Search result (DIA-NN 2.7, same run, same settings, only the library differs)

| | DIA-NN library | AlphaPeptDeep library |
|---|---|---|
| Precursors, run q ≤ 1 % | **20,194** | 19,526 (-3.3 %) |
| Precursors, global q ≤ 1 % (log) | 20,928 | 19,989 (-4.5 %) |
| Stripped peptides | 19,731 | 19,252 |
| Protein groups, PG q ≤ 1 % | 3,998 | 3,866 |
| Shared precursors | 18,060 (89 % / 92 %) | |
| Search time (after library load) | ~6.8 min | ~7.3 min |
| Peak memory | 4.1 GB | 5.4 GB |

Protein-level numbers are only roughly comparable. DIA-NN annotated its own library from the FASTA, while the
AlphaPeptDeep table carried DIA-NN's protein columns without FASTA re-annotation, so gene-level q-values were
not computed for it.

## Caveats

- One run, one instrument (Orbitrap, HCD 28), tryptic, no PTMs besides Met-ox. AlphaPeptDeep's pretrained MS2
  model has no Exploris class; it uses the QE model, and NCE was set from the mzML.
- DIA-NN's scoring was developed with DIA-NN's own predictions, which may favour its library a little in the
  search comparison (not in the accuracy table, which uses the same observed spectra for both).
- DIA-NN also predicts ion mobility. That is unused here (no FAIMS IM dimension) but matters on timsTOF, where
  AlphaPeptDeep's CCS model would have to be compared too.

## Published benchmarks

- AlphaPeptDeep paper (Zeng et al., Nat Commun 2022): human library of 7.9 M precursors in ~10 min on a GPU and
  ~100 min on CPU with multiprocessing. Pretrained MS2: 97 % of ProteomeTools PSMs reach PCC ≥ 0.9 (Lumos).
  RT R² 0.93 pretrained, 0.99 after fine-tuning. No head-to-head against DIA-NN's predictor.
  [nature.com/articles/s41467-022-34904-3](https://www.nature.com/articles/s41467-022-34904-3)
- Carafe (Wen et al., Nat Commun 2025) searched with DIA-NN using several libraries. Its fine-tuned library gave
  +21.5 % precursors over the pretrained AlphaPeptDeep (DDA-trained) library and +10.0 % over DIA-NN's
  library-free library on LFQbench, so there DIA-NN's library beat pretrained AlphaPeptDeep by roughly 10 %. On
  four datasets Carafe was +5-38 % vs pretrained AlphaPeptDeep and +2.6-27 % vs DIA-NN. FDR control was similar
  for all (1.00-1.07 % FDP at 1 %). [PMC12592563](https://pmc.ncbi.nlm.nih.gov/articles/PMC12592563/)
- Carafe2 (bioRxiv 2026, timsTOF): pretrained AlphaPeptDeep and DIA-NN's library came out about level (8.8 % vs
  9.0 % below Carafe2) on a mixed-species set; on yeast DIA-NN was ahead (~69.6 k vs 65.1 k precursors).
  [biorxiv 2026.03.27.714846](https://www.biorxiv.org/content/10.64898/2026.03.27.714846v1.full)

Our result (DIA-NN +3 %) is consistent with these: pretrained AlphaPeptDeep is close to DIA-NN's predictor but not
better, and fine-tuning on DIA data is what makes a clear difference.

## Reproduce

```bash
# step 2 with each predictor on the same precursors (DIA-NN's own list, extracted from its library)
diann --fasta human.fasta --fasta-search --predictor --gen-spec-lib --out-lib diann.parquet --threads 4 \
    --cut 'K*,R*,!*P' --missed-cleavages 1 --min-pep-len 7 --max-pep-len 30 --min-pr-charge 2 --max-pr-charge 3 \
    --min-pr-mz 400 --max-pr-mz 1200 --fixed-mod UniMod:4,57.021464,C --var-mods 1 --var-mod UniMod:35,15.994915,M
conda run -n fastdia-apd python tools/alphapeptdeep_library.py --precursors diann_precursors.parquet \
    --out apd.tsv --instrument Exploris480 --nce 28 --threads 1 --processes 4
diann --lib diann.predicted.speclib --f HeLa_250pg_01.mzML --threads 4 --out out_diann/report.parquet --qvalue 0.01
diann --lib apd.tsv                 --f HeLa_250pg_01.mzML --threads 4 --out out_apd/report.parquet   --qvalue 0.01
# accuracy tables (RT and MS2 against the run)
conda run -n fastdia-apd python feasibility/score_predictors.py out_diann/report.parquet out_apd/report.parquet \
    diann.parquet apd.tsv HeLa_250pg_01.mzML score
```

## AlphaPeptDeep inside fastdia (2026-12-20)

`fastdia predict-lib` runs AlphaPeptDeep's released MS2 and RT models in C++ (`src/apd.cpp`), so the PyTorch
environment is no longer needed to make an AlphaPeptDeep library. Agreement with peptdeep 1.5.1
(`tools/apd_check.py`, random peptides with carbamidomethyl C and oxidised M, charges 1-4): RT within 1.1e-6,
b/y intensities within 2.3e-5 (scaled to the largest b/y ion), cosine 1.000000.

Speed on the same synthetic FASTA (2,000 proteins, 179,078 target precursors), cloud VM with 4 cores (AVX-512):

| | Targets | Notes |
|---|---|---|
| peptdeep, 4 worker processes (`tools/alphapeptdeep_library.py`) | 121 s (+ TSV import) | PyTorch CPU |
| fastdia predict-lib, 4 threads | 97 s, digest and RT included | one step to `.fdlib` |

About 1.3x faster than PyTorch and no table conversion; the decoys (shuffled FASTA) take as long again in both.
At this rate the 3.5 M-precursor human UniProtKB library would take ~30 min for targets on 4 cores, against
~18 min for DIA-NN's predictor; it scales with cores. ID counts with an AlphaPeptDeep library searched by fastdia
are not measured yet (the DIA-NN search above found 3.3 % fewer precursors with it).
