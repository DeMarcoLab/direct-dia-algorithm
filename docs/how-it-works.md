# How fastdia works

A plain-language tour. No programming needed to follow it.

## The idea in one paragraph

A mass spectrometer breaks peptides into fragments and records their masses over time. fastdia starts from a
list of proteins (FASTA), **predicts** what every possible peptide should look like in the instrument, then
**looks for** each prediction in the recorded data. Every match gets a score. Fake peptides ("decoys") are
searched the same way, so we can tell how many reported matches are likely wrong and keep that **below 1 %**.

```mermaid
flowchart TD
    F[Protein list - FASTA] --> D[1 - Cut proteins into peptides]
    D --> P[2 - Predict each peptide:<br/>fragments, retention time]
    P --> L[(Predicted library<br/>made once, reused)]
    M[Run file<br/>Thermo .raw or mzML] --> C
    L --> C[3 - Calibrate:<br/>line up masses and times<br/>with a few sure hits]
    C --> X[4 - Find peaks:<br/>where do the fragments<br/>rise and fall together?]
    X --> S[5 - Score each peak<br/>with a small neural network]
    S --> E[6 - Error control:<br/>compare with decoys,<br/>keep q-value below 1 %]
    E --> Q[7 - Group into proteins<br/>and measure amounts]
    Q --> R[Report]
```

## The steps

| Step | What happens | Why it matters |
|---|---|---|
| 1. Digest | Proteins are cut where trypsin cuts. | Gives the list of peptides that could be in the sample. |
| 2. Predict | A trained predictor (DIA-NN or AlphaPeptDeep) guesses each peptide's fragments and when it elutes. | Lets us search without having measured the peptides before. |
| 3. Calibrate | A quick first pass finds the clearest peptides and corrects mass and time offsets for this run. | Every instrument and column drifts a little. |
| 4. Find peaks | For each peptide, fastdia pulls out the fragment signals near the expected time and looks for a shared peak. | A real peptide shows all its fragments at once. |
| 5. Score | About 100 measurements per peak (shape, mass accuracy, intensity pattern...) go into a classifier trained on this run's own targets and decoys. | Separates real peaks from noise. |
| 6. Error control | Decoys (peptides that cannot exist) estimate how many hits are false. Only hits at q < 1 % are kept. | The 1 % limit is a hard project rule, checked with an extra plant proteome ("entrapment"). |
| 7. Proteins and amounts | Peptides are grouped into proteins (with their own 1 % limit) and quantified. | What most users want in the end. |

## QC mode is a short cut

For HeLa QC runs we already know which peptides show up. QC mode skips most of the work:

```mermaid
flowchart LR
    A[Small HeLa panel<br/>~20k known peptides] --> B[Calibrate]
    B --> C[Find peaks]
    C --> D[Score with a<br/>pretrained network<br/>no training per run]
    D --> E[Error control]
    E --> F[Report + QC verdict<br/>compared with past runs]
```

That is why it takes seconds instead of minutes. Details: [QC mode](qc-mode.md).

## Want more?

- Every command and option: [usage.md](usage.md)
- Code layout: [architecture.md](architecture.md)
- The full 13-step description with references: [reports/pipeline.md](reports/pipeline.md)
