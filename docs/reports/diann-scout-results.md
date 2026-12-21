# fastdia two-step search with DIA-NN: results

The two-step (scout-then-expand) search is a fastdia feature: fastdia ranks the scout peptides, applies the
symmetric scout gate and the `Scout.Q.Value` rule, and lets either engine do the searching. Here the searching is
done by DIA-NN (`tools/diann_scout.py`, [usage.md](../usage.md) section 9), or by fastdia then DIA-NN (hybrid).
One run only, so these numbers show the direction, not a benchmark. The newest results come first.

## Ready library: two-step and hybrid (2026-12-21)

Search time only: the library was predicted once beforehand and every search below used it. Same run, same
library and same machine for every row.

### Setup

| | |
|---|---|
| Machine | cloud VM, 4 cores (`--threads 4` everywhere), 15 GB RAM, no GPU |
| DIA-NN | 2.7.0 Academia, Linux build |
| fastdia | `main` at 00aa45c plus this branch's `tools/diann_scout.py` (hybrid mode, streaming library filter); default search settings |
| Run | HeLa_250pg_01 (250 pg, Exploris 480, FAIMS CV -45, 25 min gradient, 8 windows x 51 m/z over 400-800), indexed mzML |
| FASTA | human Swiss-Prot (20,414 entries, from UP000005640 2026-12-15) + *Arabidopsis thaliana* reviewed (16,217, UP000006548 2026-12-18) as foreign entrapment: 36,631 entries, 35,351 genes |
| Library | predicted once by DIA-NN 2.7 (`tools/diann_library.py`): 4,122,603 precursors, 2,026,319 peptides, 49M fragment rows. Prediction took 1,410 s for the targets and 1,468 s for fastdia's shuffled decoys (not part of any time below). DIA-NN makes its own decoys at search time |
| Digest | trypsin `K*,R*,!*P`, 1 missed cleavage, length 7-30, charge 2-3, precursor m/z 400-1200, carbamidomethyl C fixed, up to 1 Met-ox, up to 12 fragments per precursor (DIA-NN predictor) |
| DIA-NN search | `--lib`, `--qvalue` 0.01 (0.05 for the entrapment pass), MS1+MS2 quantification and all other settings at DIA-NN defaults; mass accuracy and scan window optimised by DIA-NN (stage 2 of the DIA-NN two-step reuses stage 1's: MS2 6 ppm, MS1 2.8 ppm, window 5) |
| Two-step | `tools/diann_scout.py --via library`: top N peptides per gene (reviewed first), gate = precursor q <= 0.05 in the scout, target or decoy, then every peptide of the seen genes; final filter on `Scout.Q.Value` |
| Hybrid | the same, with `--scout-engine fastdia`: the same scout peptides are cut from fastdia's library (`fastdia subset-lib`, keeping their predicted decoys), searched by `fastdia search`, and gated the same way; DIA-NN then expands. DIA-NN optimises its own mass accuracy in stage 2 (fastdia's calibration is not passed on) |
| Counting | precursors at q <= 1 % (DIA-NN's `Q.Value`, `Scout.Q.Value` for two-step, fastdia's `qvalue`). Genes: DIA-NN proteotypic precursors with protein q <= 1 %; fastdia its gene q-value (`gg_qvalue`) <= 1 %. Real 1 %: the largest list whose entrapment estimate is <= 1 % |
| Entrapment | combined estimator of Wen et al. 2025, FDP = N_e (1 + 1/r) / N. Arabidopsis-only peptides not in the human digest are entrapment, r = 0.703 in the full library. For two-step results, scout peptides use r of the scout (0.787-0.791) and the newly searched peptides r of what stage 2 searched (0.106-0.146), as in the 2026-12-16 test below |

Each search was run twice (one pass reporting to q 1 %, one to q 5 % for the real-1 % cut, with the same
IDs at 1 %). Times are the mean of the two, with both values in brackets. Memory is the peak resident size of the
largest process.

### Speed and IDs

| Search | Search time | Speed-up | Peak memory | Precursors at 1 % | Peptides at 1 % | Genes at 1 % | Precursors at a real 1 % | Real FDR at 1 % (entrapment hits) |
|---|---|---|---|---|---|---|---|---|
| DIA-NN full search | 798 s (799, 797) | 1x | 6.5 GB | 19,842 | 19,414 | 3,708 | 22,295 | 0.44 % (36) |
| fastdia `search` (one run) | 305 s (260 s search + 45 s library load) | 2.6x | 8.9 GB | 16,906 (85 %) | 16,396 | 3,477 (94 %) | 18,693 (84 %) | 0.53 % (37) |
| Two-step DIA-NN, top 3 per gene | 357 s (322, 391) | 2.2x | below 6.5 GB (not separated from the full search)  | 14,510 (73 %) | 14,051 | 2,380 (64 %) | 15,390 (69 %) | 0.61 % (14) |
| Two-step DIA-NN, top 5 per gene | 392 s (391, 393) | 2.0x | 2.8 GB | 17,240 (87 %) | 16,815 | 2,981 (80 %) | 18,672 (84 %) | 0.54 % (17) |
| Hybrid, top 3 per gene | 243 s (241, 246) | 3.3x | 5.9 GB | 13,442 (68 %) | 12,956 | 2,102 (57 %) | 13,774 (62 %) | 0.73 % (18) |
| Hybrid, top 5 per gene | 280 s (286, 274) | 2.9x | 5.9 GB | 16,362 (82 %) | 15,984 | 2,709 (73 %) | 16,698 (75 %) | 0.83 % (23) |

Where the time goes (first pass):

| Search | Ranking (Python) | Stage 1 library | Stage 1 search | Stage 2 library | Stage 2 search | Scout peptides | Expand peptides | Genes seen (only by a decoy) |
|---|---|---|---|---|---|---|---|---|
| Two-step DIA-NN, top 3 | 29 s | 10 s | 151 s | 12 s | 121 s | 104,181 (5.1 %) | 168,437 (8.3 %) | 2,777 (111) |
| Two-step DIA-NN, top 5 | 27 s | 12 s | 175 s | 14 s | 163 s | 172,505 (8.5 %) | 229,240 (11.3 %) | 3,558 (165) |
| Hybrid, top 3 | 34 s | 20 s | 50 s | 12 s | 126 s | 104,181 | 151,173 (7.5 %) | 2,550 (134) |
| Hybrid, top 5 | 28 s | 20 s | 64 s | 14 s | 159 s | 172,505 | 209,531 (10.3 %) | 3,382 (200) |

### What the runs showed

1. **With a ready library the two-step search saves about half of DIA-NN's search time** (2.0-2.2x), less than
   the 2.2-2.9x of the whole-run test below, where most of the gain was predicting a smaller library. The earlier
   estimate of 1.6-2x from the stage times was about right.
2. **DIA-NN's scout search is the slow step.** It takes as long as the expand search although it searches fewer
   peptides, because DIA-NN calibrates and optimises its mass accuracy there. fastdia does the same scout in
   50-64 s, so the hybrid is the fastest mode (3.3x with top 3).
3. **The hybrid loses more than the DIA-NN two-step.** fastdia's scout passes fewer genes through the gate (2,550
   against 2,777 for top 3), so DIA-NN expands fewer proteins; its real FDR is also higher (0.7-0.8 % against
   0.5-0.6 %), though still below 1 %.
4. **fastdia alone is the better trade-off on this run.** It matches the DIA-NN two-step top 5 at a real 1 %
   (18,693 against 18,672 precursors) in 78 % of the time and keeps 94 % of DIA-NN's genes against 80 %. Every
   two-step mode loses genes, because a protein whose best three or five peptides are weak never enters the expand
   search.
5. **Fixed costs worth removing:** ranking the 2M peptides in Python takes 27-34 s per search, and the hybrid
   spends ~20 s cutting the scout out of the full fastdia library. Both depend only on the library and could be
   cached once per library.
6. This machine was slower than the one used for the 2026-12-20 timings (DIA-NN 798 s here against ~590 s then,
   fastdia 305 s against 183-202 s); the ratio between them (2.6x against ~3x) is what carries over.

Not run here: fastdia's own two-step search (`fastdia search --scout-top N`, both steps in fastdia), more runs,
and a bigger machine.

### Reproduce (ready library and hybrid, 2026-12-21)

```bash
cat human_sp.fasta arabidopsis_reviewed.fasta > sp_ath.fasta
python3 tools/diann_library.py --fasta sp_ath.fasta --diann diann-linux --fastdia build/fastdia --generate --yes
python3 tools/diann_scout.py --diann diann-linux --fasta sp_ath.fasta --run HeLa_250pg_01.mzML --threads 4 \
    --via library --scout-top 3 --out-dir dn3 --compare-full                     # two-step DIA-NN + full search
python3 tools/diann_scout.py ... --via library --scout-top 3 --out-dir hy3 \
    --scout-engine fastdia --fastdia build/fastdia                               # hybrid
build/fastdia search --lib <library folder>/sp_ath.<key>.pdecoy.fdlib --run HeLa_250pg_01.mzML --threads 4
```

## Whole run including prediction (2026-12-16)

`tools/diann_scout.py` run with a real DIA-NN, predicting each stage's library itself (`--via fasta-filter`).

### Setup

| | |
|---|---|
| DIA-NN | 2.7.0 Academia, Linux build, `--threads 4` (cloud VM, 4 cores, 15 GB RAM) |
| Run | HeLa 250 pg, Orbitrap Exploris 480, FAIMS CV -45, 25 min gradient, 8 DIA windows of 51 m/z (400-800), mzML from ThermoRawFileParser (not indexed: indexed automatically) |
| FASTA | UniProtKB human proteome UP000005640 (2026-12-15): 263,886 entries (20,414 Swiss-Prot), 21,548 genes. Also its Swiss-Prot part alone |
| Settings | tool defaults: trypsin `K*,R*,!*P`, 1 missed cleavage, length 7-30, charge 2-3, m/z 400-1200, CAM C, up to 1 Met-ox; `--fasta-filter` mode, so every stage includes DIA-NN's prediction time |
| Counting | precursors at q <= 1 % (`Scout.Q.Value` for the scout rows marked default; the first two scout rows predate it and use stage 2's `Q.Value`); genes = proteotypic, protein q <= 1 % |

### Speed and IDs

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

### What the runs showed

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

### Entrapment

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
gene-level FDR (risk 1 in the proposal), more runs (the union over runs), and other samples. Low-input runs
like this one favour the scout, because few proteins are present.

### Reproduce

```bash
python3 tools/diann_scout.py --diann diann-2.7.0/diann-linux --fasta human.fasta \
    --run HeLa_250pg_01.mzML --scout-top 3 --threads 4 --out-dir scout3 --compare-full
python3 tools/entrapment.py make --fasta sp.fasta --out sp_entrap.fasta
python3 tools/diann_scout.py ... --fasta sp_entrap.fasta --out-dir ent3 --compare-full   # summary.md gives the r
```
