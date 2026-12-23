# The matching network: what it does and how

This page describes the code on `branch-optim` exactly. To run it, see [match-network.md](match-network.md).

Two networks share everything except the comparison step: the **set network** (section 4) and the **graph network**
(section 4b), which also knows how the fragments are related in the peptide. Both are trained on the same examples and
tested on the same runs, so that the graph has to earn its place. Either can also learn without labels first (section 5b).

**Status (23 December 2026):** the code has been run on simulated spectra only. There is no result on real runs yet,
so nothing here says how many peptides it will find.

## 1. The question it answers

> Here is one entry of a predicted library, and here is the raw signal of a run at the places where that entry says
> signal should be. Did this entry make this signal?

The answer is one number per candidate peak. A higher number means a better match. The network is not told which
peptide it is looking at, so it cannot answer "I have seen this peptide before". It has to compare the prediction with
the signal.

| It sees | It does not see |
|---|---|
| the raw trace of each predicted fragment around the peak | the sequence, the length or the modifications |
| the mass error of every point | any m/z value, of the precursor or the fragments |
| the predicted relative intensity, b or y, and charge of each fragment | the ion number (b3, y7): graph network only |
| the three MS1 isotope traces and their expected ratios | the protein, the species, the sample or the run |
| the distance from the predicted retention time | the retention time itself |
| the precursor charge | whether the entry is a target or a decoy |
| | any of fastdia's hand-made scores |

## 2. The whole path

```mermaid
flowchart TD
    L[Predicted library<br/>targets + decoys] --> C
    R[Run .mzML] --> C[1 Calibrate and find candidate peaks<br/>C++, as in fastdia search]
    C --> X[2 Cut out the raw signal of each peak<br/>15 traces x 21 cycles]
    X --> N[3 Network: one score per peak]
    N --> Q[4 Best peak per precursor, shared-signal<br/>competition, target-decoy q-values: C++]
    Q --> O[Normal fastdia report]
```

| Step | Code |
|---|---|
| 1, 2, 4 | `src/match_io.cpp`, program `fastdia-match` (`app/match_main.cpp`) |
| 3, the network and the changes made to its input | `tools/match/match_net.py` (PyTorch) |
| the hidden-channel prediction | `tools/match/match_denoise.py` |
| reading the files, choosing examples, splitting peptides | `tools/match/match_data.py` |
| training, testing, the rule check | `tools/match/match.py` |

## 3. Input: one candidate peak

**Finding candidates.** fastdia calibrates the run (retention time curve, mass offset, tolerances) and picks up to 3
candidate peaks per precursor with its normal first step. A candidate is kept when at least 3 of its predicted fragments
have signal within one cycle of the apex. Targets and decoys pass exactly the same steps.

**Cutting out the signal.** Around the apex, 10 cycles on each side are kept, 21 in all, for 15 channels:

- 12 channels: the library's fragments, strongest prediction first. Each value is the summed intensity within the
  run's calibrated mass tolerance.
- 3 channels: the precursor's isotopes M0, M1 and M2 in MS1.

Each channel also carries its **prediction**: for fragments the library's relative intensity (strongest = 1), for isotopes
the ratios expected for an average peptide of that mass (M1/M0 = 0.000555 x mass, M2/M0 = half of that squared). Every
point carries its mass error, after calibration, divided by the tolerance, so it lies between -1 and 1.

**What is computed from this inside the network.** For every channel, six values per cycle:

1. log2(1 + intensity) / 20
2. square root of the intensity relative to the strongest point of the peak (MS2 and MS1 scaled separately)
3. intensity relative to the channel's own maximum, which shows its elution shape
4. mass error
5. 1 where there is signal, 0 where there is none
6. square root of the summed trace of all **other** fragments, scaled to 1. This puts each fragment next to its
   companions, so co-elution can be read directly.

And nine values per channel: the square root and the log of the prediction; the **observed share** of the signal (apex ± 2
cycles) and the **predicted share**, both as square roots, and their difference x 4; whether it is a b ion, a y ion or an
isotope; and the fragment charge / 4.

And eight values for the peak as a whole: the retention time error divided by the run's own tolerance (signed and absolute,
cut at 3), the log intensity of the strongest MS2 and MS1 point, the share of the 12 fragment places that are filled, and
the precursor charge (up to 2, 3, 4 or more).

Dividing by the run's own tolerances is deliberate. "One tolerance away" means the same in a sharp run and in a
poor one.

## 4. The network

```mermaid
flowchart LR
    T[each channel:<br/>6 x 21 values] --> K[same small convolution<br/>for every channel]
    P[each channel:<br/>9 values] --> E[2 linear layers]
    K --> S((+))
    E --> S
    W[whole peak:<br/>8 values] --> V[2 linear layers]
    S --> A[Transformer, 3 layers:<br/>the 15 channels and the peak<br/>look at each other]
    V --> A
    A --> H[summary token] --> Y[score]
```

| Part | What it is | Parameters |
|---|---|---|
| Trace encoder | convolution over time, 6 → 48 channels, width 5; GELU; convolution 48 → 48, width 3; GELU; linear layer to 128 values | 137,600 |
| Channel description | linear 9 → 128, GELU, linear 128 → 128; added to the trace encoding | 17,792 |
| Peak description | linear 8 → 128, GELU, linear 128 → 128; becomes the summary token | 17,664 |
| Comparison | transformer encoder, 3 layers, 4 heads, width 128, feed-forward 256, dropout 0.1, normalisation first | 397,440 |
| Output | normalisation, linear 128 → 128, GELU, linear 128 → 1 | 16,897 |
| **Total** | per network; two networks are trained (section 6) | **587,393** |

**Why these parts.** The convolution sees one fragment at a time and describes its shape. Every channel uses the same
weights, so what is learned about one fragment holds for all. The transformer then compares the fragments with each
other: do they rise and fall together, are their proportions as predicted, does one stand out as interference? It gets no
position numbers, so the fragments are a set and only their predictions tell them apart. Missing channels are masked out,
so peptides with fewer than 12 fragments and runs without MS1 work without special treatment.

## 4b. The graph network

The set network cannot know that b4 and b5 are neighbours, or that b3 and y7 of a 10-residue peptide come from the same
break. In a real spectrum, such fragments support each other. The graph network is told.

```mermaid
flowchart LR
    B3((b3)) ---|neighbours| B4((b4))
    B4 ---|neighbours| B5((b5))
    B3 ---|same break| Y7((y7))
    B4 ---|same break| Y6((y6))
    Y6 ---|neighbours| Y7
    B5 -.-|rise and fall together| Y7
```

*A 10-residue peptide. Every pair of nodes has an edge; only some are drawn.*

**Nodes.** The same 15 channels and the peak node, encoded as in section 4. Each fragment also gets its place: after which
residue it breaks the peptide (as a share of the length), its ion number / 20 and the peptide length / 30. Which residues
are there stays hidden.

**Edges.** Every pair of nodes has 15 values:

- same ion with another charge; ion numbers 1 or 2 apart in the same series; b and y from the same break, or from breaks one apart
- closeness of the two breaks, exp(-distance / 3); same series; same charge
- which kinds of node they join: two fragments, a fragment and an isotope, two isotopes
- the correlation of the two traces, over all 21 cycles and over the 9 around the apex; the difference of their mass errors at the apex

Edges that touch a missing channel are empty, and the peak node's edges carry no values.

**Layers.** Two linear layers turn each edge into 32 values. In each of the 3 layers, every node gathers from all others, with 4
heads. How much it listens to a node depends on both nodes **and on the edge between them**, and it receives the edge's
values along with the node's. This is a graph transformer. The rest is as in the set network.

| Part | Parameters |
|---|---|
| Trace encoder, channel description, peak description, output: as in section 4 | 189,953 |
| Place of a fragment | 17,152 |
| Edge description | 1,568 |
| Three graph layers | 447,372 |
| **Total** | **656,045** |

**What it is not.** It does not link measured peaks by the mass of an amino acid, as de novo sequencing does. In these runs
one spectrum holds fragments of many peptides, so the graph is built for one library entry at a time.

**A risk to watch.** Knowing the ion numbers gives a network one more way to tell decoys from targets by the library alone,
without looking at the signal. That would make the q-values too good. The real error measured with Arabidopsis
(section 8) shows it if it happens.

## 4c. The output of both

The output is a logit. It becomes a probability only through the q-values of section 7, not by itself.

## 5. What it learns from

| Example | Taught as |
|---|---|
| the peak that DIA-NN and Spectronaut reported for a precursor (within 0.3 min; with both tools, both must agree) | match |
| another peak of the same precursor, more than 0.9 min away: right peptide, wrong place | no match |
| candidate peaks of decoys: 20,000 decoys drawn at random per run, and 20,000 from the 80,000 that look best to fastdia's first step | no match |
| the true peak with its **predicted intensities shuffled** among the fragments | must score lower than the same peak with the real prediction |
| a target that no tool reported | **not used**: it may well be there |
| entrapment (Arabidopsis) peptides | **not used**, so they stay an honest test |

The first three are trained with binary cross-entropy. The shuffled pairs add 0.2 x softplus(shuffled score - real score),
for a random half of the matches in each batch.

The shuffled pairs matter. Without them, a network can learn "strong co-eluting peaks are real" and ignore the library. In
the first simulated test it did just that: it preferred the real prediction over a shuffled one in only 63-65 % of the true
peaks, where 50 % is guessing. With the shuffled pairs and the observed and predicted shares side by side, it was 97 %. That
is as good as a plain spectral cosine on the same simulated data.

**Small random changes during training**, so that it cannot lean on the scale of one run or the exact fingerprint of one
peptide: all intensities x 0.5 to 2; predictions x a random factor (about ± 15 %); MS1 removed in 10 % of the peaks; in 30 % of
the peaks, each fragment dropped with a chance of 15 %.

**Settings.** AdamW, weight decay 0.01, peak learning rate 0.001 with a warm-up and a cosine decay, batches of 2,048, gradients
clipped at 1. It trains until it has seen 60 million examples or for 30 epochs, whichever is less. After each epoch it is
checked on 5 % of the peptides that were set aside, and the best epoch is kept.

## 5b. Learning without labels first (optional)

This follows Noise2Void (Krull et al., CVPR 2019): hide one part of the data and predict it from the rest. Noise cannot be
predicted, so what is learned is what the parts have in common. There the parts are pixels. Here they are the 15 channels of a
candidate peak. Not the points in time: a weak peak is only one or two cycles wide.

```mermaid
flowchart LR
    A[15 channels] --> H[hide one fragment,<br/>or MS1] --> N[same network<br/>as section 4 or 4b] --> P[predicted trace<br/>of the hidden channel]
    N -- its weights are the start --> M[normal training<br/>with labels, section 5]
    P -- optional: how wrong was it? --> M
```

**What is hidden.** In 40 % of the peaks that have MS1: one isotope, or all three together, half of the time each. In the others: one
fragment. The two groups count the same in the loss, or 12 fragments would drown out MS1.

**No leak.** The signal of the hidden channel is removed before anything is computed. The summed trace of the other fragments, the
observed shares, the strongest points and the correlations are made without it. A test changes the hidden values and checks that
the prediction stays exactly the same. One trace of it is left: fastdia chose the apex with all fragments, the hidden one included.

**What is predicted.** For each of the 21 cycles, whether there is signal (cross-entropy), and where there is, its log2 intensity
relative to the strongest visible fragment point, divided by 4 (smooth L1).

**Learned from.** All candidate peaks of the training runs, targets and decoys alike, without saying which is which. Besides the
examples of section 5, 40,000 targets per run that no tool reported are added, half at random and half from the 80,000 that look
best. They are never used with labels. Entrapment peptides are left out. The two halves of section 6 hold here too: each network
has its own pretraining, without the peptides it will score. 30 million peaks, or 30 epochs if that is less.

**`+pretrain`.** All weights except the score's own layers are taken over, and the training of section 5 follows unchanged.

**`+pretrain+errors`.** The pretrained network is also kept as it is. For every peak, each fragment is hidden in turn, then the three
isotopes together. Three values per channel go into the matching network: the loss of the signal / no signal guess, the
intensity error, and the signed intensity error at the apex. They always come from the pretrained network that never saw the
peptide. This takes up to 13 extra passes per peak, in training and in scoring.

**Risk.** Something that has learned what peaks look like can see them in noise. `pretrain_..._check.tsv` counts how often it expects
signal at empty points near the apex of wrong peaks, and the Arabidopsis error shows whether the final score suffers.

## 6. No peptide is judged by a network that has seen it

The same peptides occur in every HeLa run, and the same decoys in every search. A network trained on them could remember them,
and remembered decoys would make the q-values too good. Holding out runs does not prevent this. So the peptides themselves
are split:

1. Every peptide goes to half 0 or half 1, by a fixed hash of its last 7 residues (I = L). Peptides that end the same share
   their y ions, for example those that differ by a missed cleavage at the start, and stay in the same half.
2. Network 0 never trains on half 0, and network 1 never trains on half 1.
3. When a run is scored, each network scores only the half it never trained on.

So **every** peptide in a report, target or decoy, is new to the network that judged it. The two networks' scores are put
on one scale by their decoys: 0 is the median decoy precursor and 1 is the score that 0.5 % of the decoys beat.

One leak is left: peptides that share their beginning but not their end share b ions and can fall in different halves.

## 7. From scores to a report

`fastdia-match report` keeps the best peak of each precursor and computes q-values as decoys / targets above each score. Of
precursors that claim the same signal (same window, within 6 cycles, at least 3 shared fragments), only the best stays.
Then the q-values are computed again and the normal fastdia report is written, with fastdia's own protein-group q-values.
No classifier is trained on the run, and no evidence is passed from one peptide of a protein to another.

## 8. How we will know whether it learned the principle

`test_summary.tsv` has one line per test run, and one for fastdia on the same run and library if you ask for it:

- `real_error_percent`: the error measured with entrapment peptides, which cannot be in the sample. It must stay below 1.
- `labels_found_percent`: how many of the peptides the other tools reported are found at the same time.
- `found_percent_shared` against `found_percent_only_in_this_species`: peptides that also exist in the training species, and
  those that do not. **If the principle was learned, the two are about equal.**

`compare.tsv` puts each network next to the simpler one it is built on, for every test run and seed: precursors, real error,
share of the labels found, and share found of the weakest tenth of the labels (by the intensity in the DIA-NN report, or in
the other tool's if there is none).

`rules.tsv` changes one thing in the input of the trained network, for targets and decoys alike, and counts again:

| Change | Rule it tests |
|---|---|
| predicted intensities shuffled, or all equal | the proportions must be as predicted |
| each fragment's trace moved by 3-7 cycles | fragments of one peptide elute together |
| mass errors random within the tolerance | the masses must agree |
| predicted retention time shifted by one tolerance | the peak must be where it was predicted |
| MS1 removed | the precursor must be there too |
| ion numbers shuffled among the fragments (graph network only) | neighbours and pairs must support each other |

`true_match_preferred_percent` says how often a known true peak scores higher with its real input than with the changed
one: 50 % means the network does not care, 100 % means it always notices. `precursors` says what the rule is worth in
identifications. The two can differ: a rule can be noticed and still not be needed.

## 9. Limits

- **Labels.** It learns from what DIA-NN and Spectronaut found, so it can take over their blind spots. Adding synthetic
  peptides to real background, where the truth is known, is not built.
- **Candidates.** It only judges peaks that fastdia's first step proposes. A peptide whose peak is not among the best 3, or
  that shows fewer than 3 fragments, is lost before the network sees it.
- **One peak at a time.** It does not see which other library entries claim the same signal. The competition in section 7
  handles that, with a fixed rule.
- **Cycles, not seconds.** The time axis is counted in cycles. A method with a very different number of points per peak, such
  as on the Astral Zoom, needs its own test and probably its own training runs.
- **Speed.** It scores the whole library. The trained network also runs on a CPU, but slowly: about 2,800 peaks per second on the
  4 cores it was tried on, against millions of peaks per run. It has not been timed on a GPU.

An earlier attempt on this project fed raw traces, library intensities and fastdia's scores to a plain network, trained it on
two runs, and found 14.4k precursors where fastdia found 14.8k. What is different here: no hand-made scores, fragments treated as
a set, a loss that forces the prediction to be used, peptides split instead of runs, and many more runs to learn from.
