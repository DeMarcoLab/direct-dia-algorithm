# Proposal: protein-guided two-stage search ("scout, then expand")

Idea from Alex (2026-12-14), written up and assessed against the pipeline in [pipeline.md](pipeline.md).
Status: **proposal, untested**. Tags as in the [README](../../README.md#how-to-read-the-claims).

## The idea

1. **Rank** every peptide of every protein by how likely it is to be seen: ionises well, fragments well, elutes in the
   middle of the gradient, and elutes in a quiet region (few other precursors in the same isolation window and RT).
2. **Scout search**: search only the top 2 to 3 peptides per protein. This library is a few percent of the full one,
   so it runs much faster.
3. **Expand search**: for every protein with at least one scout hit, search all its other peptides. Drop all peptides
   of proteins with no scout hit.

## Where it plugs into the pipeline

It changes stage A (what goes into the library) and adds one search before the main one. Steps 5 to 10 are unchanged.

```text
 full predicted library (steps 2-3)
   │
   ├─► rank peptides per protein ─► scout library (top-k per protein + paired decoys)
   │                                   │
   │                       steps 5-10 on scout library  ──► calibration + set of "seen" proteins
   │                                   │
   └─► expand library = all peptides of seen proteins (+ paired decoys)
                                       │
                       steps 7-10 on expand library, reusing the scout calibration
```


- **AlphaDIA** already has the parts: a multistep plan ([`search_plan.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/search_plan.py) runs
  `transfer` → `library` → `mbr`) and library subsetting (`RustSpectralLibrary.subset` in
  [`workflow/peptidecentric/rust/library.py`](https://github.com/MannLabs/alphadia/blob/032740a1e144172780603a2bfd9a443d8cb648c9/alphadia/workflow/peptidecentric/rust/library.py)). A `scout` step
  would sit before `library` and pass on its tolerances the way `_get_optimized_values_config` already does **[code]**.
- **DIA-NN** has no such mode, but it can be emulated from outside: predict the full library, filter it to the top-k
  peptides per protein, search, collect proteins, then search a library restricted to those proteins with tolerances
  fixed from the scout run **[inferred]**. Whether a filtered predicted library can be exported and re-imported without
  losing anything needs a check **[guess]**. Implemented as `tools/diann_scout.py` (2026-12-15), using DIA-NN's own `--fasta-filter`
  by default or a filtered `.parquet` library; see [usage.md](../usage.md) section 9.

## Step 1: scoring peptide "likelihood to be seen"

Everything below is computable from the predicted library before touching any raw file.

| Signal | How to get it | Note |
|---|---|---|
| Detectability ("flyability") | A detectability predictor, e.g. **Pfly** (Wilhelm lab, DLOmix; four classes from non-flyer to strong flyer) or DeepDetect | Pfly reports 94 % binary accuracy on synthetic peptides but only **0.78 and 0.68** (its reported metric) on real cell-line and tissue digests **[paper]**, so it misranks a real fraction of peptides |
| Charge-state probability | AlphaPeptDeep charge model (`predict_charge` in AlphaDIA config) **[code]** | Pick the dominant charge only in the scout |
| Fragment quality | Predicted MS2: number of fragments above, say, 10 % of the base peak, inside the fragment m/z range | Many strong fragments → better selection score |
| Mid-gradient elution | Predicted RT, prefer the middle ~70 % of the gradient | Ends of the gradient are noisier and RT prediction is worse there **[inferred]** |
| Isolation (low interference) | Count library precursors in the same DIA window within ± RT tolerance, weighted by predicted intensity | Needs the run's isolation scheme; cheap with sorting |
| Sequence rules | Fully cleaved, no Met, no N-terminal Gln, length 8–20, unique to the protein | Standard "proteotypic" heuristics **[inferred]** |

A simple start: a weighted sum of these, with weights fitted on past DIA-NN or AlphaDIA results (label = was this
precursor identified). Past results from Alex's own instrument would be the best training data **[guess]**.

## Expected speedup

Search time per run is roughly proportional to the number of library precursors `P` (DIA-NN README; and
`P × W` in AlphaDIA's selection step, see [hotspots.md](hotspots.md)) **[docs, inferred]**.

Rough numbers for a human library **[inferred estimate, to be measured]**:

- Scout library: 20k proteins × 3 peptides × ~1 charge ≈ 60k targets, **about 2–3 % of `P`**.
- Expand library: all peptides of seen proteins. Seen proteins are larger than average, so they hold a larger share of
  peptides than of proteins.

| Sample | Proteins seen | Share of `P` in expand | Total vs full search | Speedup |
|---|---|---|---|---|
| Deep cell-line run | ~8–10k of 20k | ~55–70 % | ~0.6–0.75 | **~1.3–1.7x** |
| Low input / single cell | ~2–4k | ~15–30 % | ~0.2–0.35 | **~3–5x** |
| Plasma | ~0.5–1k | ~5–10 % | ~0.1–0.15 | **~7–10x** |

Plus two effects that this table does not count:

- **Tighter RT window.** The scout gives a clean calibration from well-behaved peptides, so the expand search can use a
  narrower RT window `W`. That multiplies the gain **[inferred]**.
- **Fixed costs** (raw file loading, calibration) do not shrink, so the real speedup is lower than the table on short
  runs **[inferred]**.

So the idea helps most where few proteins are present, and gives a modest gain on deep proteomes. It should stack with
the other levers in [hotspots.md](hotspots.md), such as a two-stage cheap pre-score.

## Risks

### FDR control (the main risk)

1. **Protein-level FDR becomes biased.** Proteins enter the expand stage because they were seen. Target proteins pass
   often; decoy proteins rarely do. If the expand library only holds the decoys of selected *target* proteins, the
   decoy count no longer mirrors false targets at the protein level, and the estimated FDR comes out too low. This is
   the known two-pass search problem: Jeong, Kim & Bandeira (2012) found a nominal 1 % FDR matched an actual **~16–20 %**
   in such a setup, and proposed a balanced decoy database as the fix **[paper]**.
   **Fix:** treat decoy proteins exactly like targets. Build decoy proteins (all decoy peptides of a protein), run them
   through the same scout gate, and expand selected decoy proteins too. Or compute protein q-values from one combined,
   symmetric model.
2. **Precursor-level FDR is probably fine if every target keeps its paired decoy**, since each target-decoy pair still
   competes on equal terms **[inferred]**. But see the next point.
3. **Signal from peptides that were never searched.** In the expand stage, a co-eluting peptide from an excluded protein
   can be matched to a searched peptide with shared fragments. The true owner is absent, so fragment competition cannot
   take the signal back. Noble (2015, 2017) argues that searching a subset and then estimating FDR inflates errors for
   this reason, and recommends "search all peptides, assess only the ones you care about" **[paper]**. In DIA, with wide
   windows and many co-eluting precursors, this effect could be larger than in DDA **[guess]**.
4. **The data are used twice.** The same run picks the proteins and then scores them. Using a lenient scout threshold
   (for example 5–10 % precursor q-value, since the scout is only a gate) and computing final q-values only in the
   expand stage limits this. Even so, it must be checked **[inferred]**.

**Validation:** use an **entrapment** experiment: add a proteome that cannot be in the sample (for example a plant or
archaeal FASTA) and count how many entrapment hits pass at 1 %. Wen et al. (Nature Methods 2025) describe how to do this
correctly, and ProteoBench has a DIA entrapment module **[paper, docs]**. No version of this idea should be trusted
without it.

### Sensitivity

- **Proteins whose top-k guess is wrong are lost completely.** Detectability predictors score only about 0.7–0.8 on
  real digests (Pfly) **[paper]**. If all 3 chosen peptides miss while other peptides of the protein would have been found,
  the protein disappears. This hits low-abundance proteins hardest, which are often the interesting ones.
- **One-hit proteins, isoforms and shared peptides**: proteins detected only through a peptide that the ranking did not
  put in the top k.
- **PTM and variant searches**: a modified peptide is rarely the most detectable form, so the gate would remove most of
  them. The idea fits plain protein-level profiling best.
- **Mitigations**: adaptive k (more scout peptides for proteins with many candidate peptides), a lenient scout threshold,
  and protein-level evidence pooling (for example sum of scout scores) rather than requiring one confident peptide.

### Interaction with MBR and multi-run experiments

Protein sets differ between runs. Take the **union of seen proteins across runs** (or across a representative subset)
before the expand stage, which is how DIA-NN's MBR first pass and AlphaDIA's `mbr` step already build their pass-2
libraries **[docs, code]**. That also makes the expand library shared and cacheable.

## Related prior work

- **DIA-NN InfinDIA**: also a fast pre-search that builds a small empirical library and then runs a normal search
  (three searches in total: pre-search, then the two MBR passes) **[docs]**. InfinDIA gates on the *data* (scores every
  precursor very cheaply); this proposal gates on a *prior* (predicted detectability). The two can be combined.
- **DIA-NN 2.3+**: "an experimental module uses protein information when identifying precursors" (`--no-refine-q`
  disables it) **[docs]**. So DIA-NN already uses protein-level evidence in scoring. That is the scoring side of this
  idea, not the search-space side.
- **Two-step searches in metaproteomics and proteogenomics**: Jagtap et al. (2013) roughly doubled peptide IDs with a
  first search against a large database and a second against the proteins found **[paper]**. Jeong et al. (2012)
  showed the FDR pitfall and its fix **[paper]**.
- **Proteotypic peptide selection for targeted assays** (SRM/PRM) is the same ranking problem and has a long history
  of predictors; detectability predictors (Pfly, DeepDetect and others) come from that line **[paper]**.

## Cheapest way to test it first (no new code)

Before writing an engine, check the two numbers that decide whether this is worth it, using an existing full search
result (a DIA-NN `report.parquet` from Alex's instrument) **[inferred]**:

1. **Recall**: rank each protein's peptides with the scheme above, take the top 3, and check what fraction of the
   proteins identified in the full search have at least one top-3 peptide identified. If this is under ~90 %, the
   idea loses too much.
2. **Size**: count the precursors of all identified proteins. Divide by the full library size to get the expand fraction,
   and so the speedup.

This needs only the report, the FASTA and the predicted library, and runs in minutes.

## Sources

- Jeong K, Kim S, Bandeira N. *False discovery rates in spectral identification.* BMC Bioinformatics 13 (Suppl 16):S2 (2012). [PMC3489529](https://pmc.ncbi.nlm.nih.gov/articles/PMC3489529)
- Jagtap P et al. *A two-step database search method improves sensitivity in peptide sequence matches for metaproteomics and proteogenomics studies.* Proteomics 13(8):1352 (2013). [PMC3633484](https://pmc.ncbi.nlm.nih.gov/articles/PMC3633484)
- Noble WS. *Mass spectrometrists should search only for peptides they care about.* Nature Methods 12:605 (2015). [doi:10.1038/nmeth.3450](https://www.nature.com/articles/nmeth.3450); follow-up *Mass spectrometrists should search for all peptides, but assess only the ones they care about*, Nature Methods 14:643 (2017). [bioRxiv 094581](https://www.biorxiv.org/content/10.1101/094581v2)
- Abdul-Khalek N et al. *To fly, or not to fly, that is the question: a deep learning model for peptide detectability prediction in mass spectrometry* (Pfly). [bioRxiv 2024.10.28.620610](https://www.biorxiv.org/content/10.1101/2024.10.28.620610)
- DeepDetect: [bioRxiv 2022.08.16.504211](https://www.biorxiv.org/content/10.1101/2022.08.16.504211)
- Wen B et al. *Assessment of false discovery rate control in tandem mass spectrometry analysis using entrapment.* Nature Methods (2025). [PMC11185562](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11185562/)
- ProteoBench DIA entrapment module: <https://proteobench.readthedocs.io/en/latest/available-modules/active-modules/13-entrapment-ion-dia-astral/>
- DIA-NN README (InfinDIA section) and release notes, see [sources.md](sources.md).
