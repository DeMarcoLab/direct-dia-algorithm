# DIA-NN-only scout search: first real results

`tools/diann_scout.py` run with a real DIA-NN on 2026-12-16 (see [usage.md](../usage.md) section 9). One run only, so
these numbers show the direction, not a benchmark.

## Setup

| | |
|---|---|
| DIA-NN | 2.7.0 Academia, Linux build, `--threads 4` (cloud VM, 4 cores, 15 GB RAM) |
| Run | HeLa 250 pg, Orbitrap Exploris 480, FAIMS CV -45, 25 min gradient, 8 DIA windows of 51 m/z (400-800), mzML from ThermoRawFileParser (not indexed: indexed automatically) |
| FASTA | UniProtKB human proteome UP000005640 (2026-12-15): 263,886 entries (20,414 Swiss-Prot), 21,548 genes. Also its Swiss-Prot part alone |
| Settings | tool defaults: trypsin `K*,R*,!*P`, 1 missed cleavage, length 7-30, charge 2-3, m/z 400-1200, CAM C, up to 1 Met-ox; `--fasta-filter` mode, so every stage includes DIA-NN's prediction time |
| Counting | precursors at q <= 1 % (`Scout.Q.Value` for the scout rows marked default; the first two scout rows predate it and use stage 2's `Q.Value`); genes = proteotypic, protein q <= 1 % |

## Speed and IDs

Full UniProtKB human FASTA (263,886 entries):

| Search | Wall time | Speed-up | Precursors | Genes |
|---|---|---|---|---|
| Full DIA-NN search (937 s predicting + 364 s searching) | 1,301 s | 1x | 20,194 | 3,855 |
| Scout top 3 **per FASTA entry** (fastdia's unit) | 1,176 s | 1.1x | 920 (5 %) | 118 (3 %) |
| Scout top 3 per gene | 303 s | 4.3x | 10,015 (50 %) | 1,506 (39 %) |
| Scout top 3 per gene, reviewed peptides first (**default**) | 452 s | **2.9x** | 15,566 (77 %) | 2,689 (70 %) |
| Scout top 5 per gene, reviewed peptides first | 588 s | **2.2x** | 18,256 (90 %) | 3,326 (86 %) |

Swiss-Prot only (20,414 entries): full search 909 s, 20,225 precursors and 3,973 genes; scout top 3 279 s (3.3x),
16,038 precursors (79 %) and 2,797 genes (70 %).

Most of the time saved is prediction: DIA-NN predicts only the scout and expand peptides. With a library that is
already predicted (`--via library`), the gain is only in searching: 364 s for the full search against 180 s (top 3) and
226 s (top 5) for the two scout searches, so about **1.6-2x** **[inferred from the stage times, not run]**.

## What the runs showed

1. **Per FASTA entry is the wrong unit for a FASTA with TrEMBL.** Three peptides for each of 128k entries put 17 % of
   all peptides into the scout, most from fragments and variants that are never seen. DIA-NN then optimised the
   mass accuracy to 1.8 ppm instead of 5 ppm and found 117 precursors. The tool now takes the top N **per gene**
   (DIA-NN also counts proteotypic peptides per gene) and ranks peptides found in the reviewed entry of a gene first.
   That took the scout to 3.6 % of peptides and the result from 50 % to 77 % of the full search's precursors.
2. **Losses come from the ranking, not from the scout search.** On Swiss-Prot, 1,256 of the 1,270 genes that the
   full search found and the scout missed had none of their top-3 peptides found by the full search either. On the same
   peptides, the scout search and the full search found almost the same precursors (3,626 and 3,588). A better
   ranking, such as a model trained on your own earlier full searches (`--scores`), is where the gains are.
3. **Stage 2 re-scores the scout peptides and promotes false scout hits.** In the entrapment test below, 35 of the
   39 entrapment precursors that stage 2 reported at 1 % were scout peptides, against 13 at 1 % in stage 1. The
   reason: stage 2 searches a library made mostly of proteins that are present, so a false hit that got its protein
   through the 5 % gate looks better there. **Fix:** the result has a `Scout.Q.Value` column, the larger of the
   stage-1 and stage-2 q-values for scout precursors (stage 2's for the others). Filter on it. This cut the entrapment
   scout hits from 35 to 6, at the cost of 4 % of the IDs.

## Entrapment (goals R12)

Swiss-Prot + a shuffled copy of every protein (`tools/entrapment.py make`, r = 1), same run and settings.
Combined estimator of Wen et al. 2025. Because the gate keeps only a few entrapment proteins, the newly searched
peptides in stage 2 are evaluated with the entrapment share of what stage 2 actually searched (r = 0.065-0.089). The
scout peptides are evaluated with the share in the scout (r = 1.02), where their selection happened.

| Search | Precursors at 1 % | Entrapment hits | Estimated false discovery proportion |
|---|---|---|---|
| Full DIA-NN search | 19,882 | 49 | 0.48 % |
| Scout top 3, `Scout.Q.Value` | 14,691 | 6 (scout peptides) + 4 (new) | 0.41 % |
| Scout top 5, `Scout.Q.Value` | 17,454 | 7 + 3 | 0.36 % |
| Scout top 3, plain stage-2 `Q.Value` | 15,247 | 35 + 4 | 0.78 % |

So at the precursor level the scout result, filtered on `Scout.Q.Value`, looks as well controlled as the full
search. The entrapment counts are small (3-7 hits), so the estimates are rough. **Not checked yet:** protein- and
gene-level FDR (risk 1 in the proposal), more runs (the union over runs, R11), and other samples. Low-input runs
like this one favour the scout, because few proteins are present.

## Reproduce

```bash
python3 tools/diann_scout.py --diann diann-2.7.0/diann-linux --fasta human.fasta \
    --run HeLa_250pg_01.mzML --scout-top 3 --threads 4 --out-dir scout3 --compare-full
python3 tools/entrapment.py make --fasta sp.fasta --out sp_entrap.fasta
python3 tools/diann_scout.py ... --fasta sp_entrap.fasta --out-dir ent3 --compare-full   # summary.md gives the r
```
