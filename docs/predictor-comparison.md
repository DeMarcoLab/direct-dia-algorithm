# Step 2 predictors: AlphaPeptDeep vs DIA-NN

Question (Alex, 2026-12-16): what is the quality and the speed of AlphaPeptDeep compared with DIA-NN's built-in
predictor, as the step 2 predictor for fastdia?

**Status: measurements running.** This page is filled in as they finish.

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

## Results

_Pending._
