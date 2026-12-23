<p align="center"><img src="docs/logo.png" alt="fastdia logo" width="360"></p>

# fastdia

fastdia identifies and quantifies peptides and proteins in **data-independent acquisition (DIA)** mass-spectrometry
runs, using only a protein FASTA. It is a library-free search engine: it predicts a spectral library from the FASTA
once, then searches every run against it.

- **Input:** Thermo `.raw` or centroided mzML, and a FASTA.
- **Output:** one table of precursors with q-values at precursor, protein-group and gene level, and quantities.
- **Interfaces:** a browser interface and a command line.
- **Platforms:** Windows, macOS and Linux; a container image for clusters. CPU only.
- **License:** MIT.

```mermaid
flowchart LR
    A[FASTA] --> B[Predicted library<br/>made once]
    R[Thermo .raw<br/>or mzML] --> S[fastdia search]
    B --> S
    S --> T[Report:<br/>precursors, proteins,<br/>quantities]
```

## Quick start

[Download the installer](docs/install.md), open **fastdia** and choose **Analyse runs**. Or on the command line:

```bash
# once per FASTA and instrument settings
fastdia predict-lib --fasta human.fasta --out-lib human.fdlib --instrument Exploris480 --nce 28
# every search
fastdia search --lib human.fdlib --run run1.raw --run run2.raw --out report.tsv
```

## Documentation

| | |
|---|---|
| [Install](docs/install.md) | Installers, container image, building from source |
| [Getting started](docs/getting-started.md) | From raw files to a results table |
| [Browser interface](docs/gui.md) | Forms, progress, plots |
| [Command reference](docs/usage.md) | Input, libraries, every option, report columns, helper scripts |
| [How it works](docs/how-it-works.md) | The algorithm, step by step, with references |
| [Performance](docs/performance.md) | Error rate, identifications and speed on HeLa runs |
| [HeLa QC mode](docs/qc-mode.md) | Instrument check in seconds; [training a QC model](docs/qc-training.md) |
| [Architecture](docs/architecture.md) | Code layout, tests, releases |

## Performance in brief

Three HeLa runs (250 pg, Orbitrap Exploris 480, 25 min), 4 CPU cores, same predicted library for both programs,
precursors counted at a real 1 % error rate measured with an entrapment proteome:

| | Precursors | Search time per run |
|---|---|---|
| DIA-NN 2.7 | 100 % | 590 s |
| fastdia | 88 % | 185-200 s |

Details and conditions: [Performance](docs/performance.md).

## License and credits

fastdia is free and open source under the [MIT license](LICENSE). It is provided "as is", without warranty of any
kind, and you use it at your own risk: the authors are not responsible for how it is used or for any damage or loss
that results from using it.

Methods taken from published work (DIA-NN, AlphaDIA, AlphaPeptDeep, CHIMERYS, Percolator and others) are
reimplemented and cited in [How it works](docs/how-it-works.md#references), [NOTICE](NOTICE) and the code. The
installers also contain Thermo Fisher Scientific's RawFileReader, which has [its own terms](packaging/THIRD-PARTY-TERMS.txt).
