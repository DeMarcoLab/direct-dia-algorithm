# Pipeline diagrams

Inputs are parallelograms, stored data are cylinders, processes are boxes. The same diagrams live as standalone
Mermaid files in [`diagrams/`](../../diagrams) for editing or rendering with `mmdc`.

## Generic direct-DIA search

Tool-independent view of the 13 steps in [pipeline.md](pipeline.md). Red = compute hotspots.

Source: [`diagrams/01-direct-dia-overview.mmd`](../../diagrams/01-direct-dia-overview.mmd)

```mermaid
%% Generic library-free (direct-DIA) search: inputs, processes, outputs
flowchart TD
    subgraph IN["Inputs"]
        FASTA[/"FASTA protein database"/]
        RAW[/"DIA raw files (one per run)"/]
        CFG[/"Settings: enzyme, mods, charges, m/z range, tolerances, FDR"/]
    end

    subgraph A["Stage A: build search space (once per experiment)"]
        S1["1. In-silico digest<br/>peptides x mods x charges"]
        S2["2. Predict RT, IM, fragment intensities<br/>(deep learning)"]
        S3["3. Generate decoys<br/>(one per target)"]
        S4["4. Flatten + index library<br/>top-k fragments"]
        LIB[("Predicted spectral library<br/>P precursors (targets + decoys)")]
    end

    subgraph B["Stage B: per-run search (repeated for every raw file)"]
        S5["5. Load + transpose raw data<br/>m/z-major XIC index"]
        S6["6. Calibration loop on a subset<br/>RT, m/z, IM fits + tolerances"]
        S7["7. Candidate selection<br/>XICs, smoothing, co-elution score<br/>P x F x W  (HOTSPOT 1)"]
        S8["8. Candidate scoring<br/>tens of features per candidate<br/>(HOTSPOT 2)"]
        S9["9. Target-decoy classifier<br/>q-values, interference/fragment competition"]
        S10["10. Quantify confident hits<br/>fragment + MS1 areas"]
        RUNOUT[("Per-run results<br/>PSMs, q-values, quantities")]
    end

    subgraph C["Stage C: cross-run"]
        S11["11. MBR: empirical library from pass 1,<br/>re-search all runs (steps 5-10)"]
        S12["12. Protein inference + protein FDR"]
        S13["13. Normalisation + LFQ"]
    end

    subgraph OUT["Outputs"]
        REP[/"Precursor report (IDs, q-values, RT, quantities)"/]
        PG[/"Protein group matrix"/]
        ELIB[/"Empirical spectral library"/]
    end

    FASTA --> S1 --> S2 --> S3 --> S4 --> LIB
    CFG --> S1
    RAW --> S5
    LIB --> S6
    S5 --> S6 --> S7 --> S8 --> S9 --> S10 --> RUNOUT
    LIB --> S7
    RUNOUT --> S11 --> S12 --> S13
    S11 --> ELIB
    S13 --> REP
    S13 --> PG

    classDef hot fill:#f8d7da,stroke:#c0392b,stroke-width:2px;
    class S7,S8 hot;
```

## DIA-NN library-free workflow

From public papers, README and release notes only; the engine is closed source. Dashed = method unpublished.

Source: [`diagrams/02-diann-library-free.mmd`](../../diagrams/02-diann-library-free.mmd)

```mermaid
%% DIA-NN library-free workflow as publicly documented (engine is closed source)
%% Sources: Demichev et al. 2020 Nat Methods; DIA-NN README (2.7/2.8); release notes
flowchart TD
    FASTA[/"FASTA"/] --> PRED["Predicted library generation<br/>digest + built-in DL predictors<br/>(optional --light-models, fine-tuning)"]
    PRED --> SPECLIB[(".predicted.speclib<br/>reusable across experiments")]

    RAW[/"Raw files (.raw / .d / .wiff / mzML / .dia)"/]
    REF[/"Optional calibration library (--ref)"/]

    subgraph PRE["Optional: InfinDIA pre-search (2.3+)"]
        INF["Score all precursors against all spectra<br/>novel spectral representation<br/>(method unpublished)"]
        INFLIB[("Small empirical library")]
        INF --> INFLIB
    end

    SPECLIB -.->|"huge search spaces"| INF
    RAW -.-> INF

    subgraph P1["MBR pass 1: every run, full predicted library"]
        CAL["Calibration<br/>mass accuracy from instrument metadata or 1st run;<br/>scan window from 1st run; RT alignment"]
        DEC["Decoys: terminal-residue mutation<br/>(Proteoforms mode: single-residue)"]
        SEL["Chromatogram extraction + peak detection near expected RT<br/>best (reference) fragment from top 6<br/>Speed: peak filtering, RT/IM filtering"]
        SC["~70 scores per peak<br/>(co-elution, MS1, isotopes, mass error, RT, shape, library)"]
        LIN["Linear classifier (LDA / custom), iterate best-peak choice"]
        NN["Ensemble of 12 small tanh MLPs<br/>(cross-validated by default)"]
        Q1["q-values (run-specific + global)<br/>interference: best precursor keeps the signal"]
        QF[(".quant files per run")]
        CAL --> SEL --> SC --> LIN --> NN --> Q1 --> QF
        DEC --> SEL
    end

    SPECLIB --> P1
    INFLIB -.-> P1
    REF -.-> CAL
    RAW --> P1

    QF --> EMP["Build empirical library<br/>global q-value filter, observed RT/IM/spectra"]
    EMP --> ELIB[("Empirical library (.parquet)")]

    subgraph P2["MBR pass 2: every run, empirical library"]
        P2S["Same per-run search, much smaller library"]
    end
    ELIB --> P2
    RAW --> P2

    P2 --> PI["Protein inference<br/>greedy maximum parsimony, proteotypic q-values"]
    PI --> QU["QuantUMS (default) or legacy quant<br/>RT-dependent normalisation, MaxLFQ"]
    QU --> REP[/"report.parquet"/]
    QU --> MAT[/"pg_matrix.tsv, unique_genes_matrix.tsv"/]

    classDef hot fill:#f8d7da,stroke:#c0392b,stroke-width:2px;
    classDef guess stroke-dasharray: 5 5;
    class SEL,SC hot;
    class INF guess;
```

## AlphaDIA search plan (experiment level)

From `alphadia@032740a` (`search_plan.py`, `search_step.py`).

Source: [`diagrams/03-alphadia-search-plan.mmd`](../../diagrams/03-alphadia-search-plan.mmd)

```mermaid
%% AlphaDIA search plan (alphadia@032740a, search_plan.py / search_step.py)
flowchart TD
    FASTA[/"FASTA files"/]
    RAW[/"Raw files"/]
    CFG[/"config.yaml (defaults: constants/default.yaml)"/]

    subgraph LOAD["SearchStep.load_library"]
        D["FastaDigest<br/>libtransform/fasta_digest.py"]
        P["PeptDeepPrediction (AlphaPeptDeep)<br/>libtransform/prediction.py"]
        H["Harmonize: PrecursorInitializer, AnnotateFasta,<br/>IsotopeGenerator(4), RTNormalization<br/>libtransform/harmonize.py"]
        DC["DecoyGenerator (diann-style)<br/>libtransform/decoy.py"]
        FL["FlattenLibrary (top 12 fragments)<br/>libtransform/flatten.py"]
        RL["RustSpectralLibrary.from_speclib<br/>workflow/peptidecentric/rust/library.py"]
        D --> P --> H --> DC --> FL --> RL
    end

    FASTA --> D
    CFG --> LOAD

    subgraph T["Optional step 'transfer'"]
        T1["Search all runs"] --> T2["Fine-tune PeptDeep on identifications<br/>transferlearning/train.py"]
        T2 --> TM[("Fine-tuned model")]
    end

    subgraph L["Step 'library' (main search)"]
        L1["For each raw file:<br/>_process_raw_file (see per-run diagram)"]
        L2[("quant/ folder per run")]
        L1 --> L2
    end

    subgraph M["Optional step 'mbr'"]
        M1["MbrLibraryBuilder: 1% FDR hits,<br/>observed RT -> new library<br/>libtransform/mbr.py"]
        M2["Re-search all runs with MBR library<br/>and pass-1 tolerances"]
        M1 --> M2
    end

    RL --> T1
    RAW --> T1
    TM -->|"new prediction"| P
    RL --> L1
    RAW --> L1
    L2 --> M1
    RAW --> M2

    subgraph O["SearchPlanOutput.build (outputtransform/)"]
        O1["Precursor table + stats"]
        O2["Protein grouping<br/>grouping.py (heuristic / parsimony)"]
        O3["Protein FDR<br/>protein_fdr.py (logistic regression)"]
        O4["LFQ: varmodel_directlfq / directlfq / QuantSelect<br/>+ intensity-drift correction"]
        O1 --> O2 --> O3 --> O4
    end

    L2 --> O1
    M2 --> O1
    O4 --> OUT1[/"precursors.parquet"/]
    O4 --> OUT2[/"protein / peptide / precursor matrices"/]
    M1 --> OUT3[/"speclib.mbr.hdf"/]
```

## AlphaDIA per-run workflow (Rust backend)

From `alphadia@032740a` and `alphadia-search-rs@51627d7`. Red = compute hotspots.

Source: [`diagrams/04-alphadia-per-run.mmd`](../../diagrams/04-alphadia-per-run.mmd)

```mermaid
%% AlphaDIA per-run workflow, Rust backend (default)
%% alphadia@032740a + alphadia-search-rs@51627d7
flowchart TD
    RAW[/"Raw file"/] --> LD["Read raw (AlphaRaw / AlphaTims)<br/>raw_data/"]
    LD --> TR["DIAData: transpose to m/z-major<br/>1 ppm grid, slice per (window, m/z bin)<br/>src/dia_data/"]
    LIB[("Flat library (all precursors)")] --> FR["for_run: keep precursors in isolation m/z range,<br/>scale library RT to run"]

    subgraph OPT["search_parameter_optimization (optimization_handler.py)"]
        direction TB
        O0["Wide initial tolerances<br/>30 ppm MS1/MS2, RT 0.5 of gradient"]
        O1["Optimization lock: batch of elution groups<br/>1000 x 2^step"]
        O2["Select (C=1) + score (Calibration features) + FDR"]
        O3["Fit LOESS: RT, m/z, IM<br/>calibration/estimator.py, src/calibration/"]
        O4["New tolerances from residual quantiles<br/>phase: expand / warm-up / converge"]
        O0 --> O1 --> O2 --> O3 --> O4
        O4 -->|"not converged"| O1
    end

    TR --> OPT
    FR --> OPT
    OPT --> TOL[("Tolerances + calibration + RT prior")]

    subgraph EXT["extraction (rust/workflow.py)"]
        E1["PeakGroupSelection, all precursors, C=3<br/>dense XIC (top 12 fragments) -> Gaussian conv<br/>-> sum w*ln(1+xic) + RT prior -> separated maxima<br/>src/peak_group_selection/"]
        E2["PeakGroupScoring, Full feature set<br/>Core, IonCoverage, LibraryAgreement, WindowShare,<br/>FragmentIsotope, MS1, Detection, ApexCoincidence, ScanContext<br/>src/peak_group_scoring/"]
        E3["perform_fdr: MLP 128-64-32 (Rust), best-candidate training,<br/>target-decoy competition, fragment competition, q-values<br/>fdr/fdr.py, src/fdr_classifier/, src/fragment_competition/"]
        E4["PeakGroupQuantification, 1% FDR hits only<br/>fragment areas +/-3 cycles incl. M+1<br/>src/peak_group_quantification/"]
        E1 --> E2 --> E3 --> E4
    end

    TOL --> E1
    TR --> E1
    E4 --> PSM[/"psm.parquet"/]
    E4 --> FRAG[/"frag.parquet"/]

    classDef hot fill:#f8d7da,stroke:#c0392b,stroke-width:2px;
    class E1,E2 hot;
```

## Proposed scout-then-expand search

See [proposal-protein-guided-search.md](proposal-protein-guided-search.md). Untested. Yellow = where FDR risk enters.

Source: [`diagrams/05-proposal-scout-expand.mmd`](../../diagrams/05-proposal-scout-expand.mmd)

```mermaid
%% Proposed protein-guided two-stage search (scout, then expand). Untested.
flowchart TD
    FASTA[/"FASTA"/] --> FULL[("Full predicted library<br/>P precursors")]
    RAW[/"Raw files"/]

    subgraph RANK["Rank peptides per protein (no raw data needed)"]
        R1["Detectability / flyability (e.g. Pfly)"]
        R2["Predicted fragment quality"]
        R3["Mid-gradient predicted RT"]
        R4["Low interference: few precursors in same window + RT"]
        R5["Sequence rules: fully cleaved, no Met, len 8-20, unique"]
        RS["Combined score (weights fitted on past results)"]
        R1 --> RS
        R2 --> RS
        R3 --> RS
        R4 --> RS
        R5 --> RS
    end

    FULL --> RANK
    RS --> SCOUT[("Scout library<br/>top-k peptides per TARGET and DECOY protein<br/>~2-3% of P")]

    subgraph S1["Stage 1: scout search (all runs)"]
        SA["Calibration + steps 7-10 on scout library"]
        SB["Lenient gate, e.g. 5-10% precursor q-value"]
        SA --> SB
    end

    SCOUT --> S1
    RAW --> S1
    S1 --> SEEN[("Seen proteins: union across runs<br/>targets AND decoy proteins")]
    S1 --> CALOUT[("Calibration + tight RT window")]

    SEEN --> EXP[("Expand library<br/>all peptides of seen proteins + paired decoys")]
    FULL --> EXP

    subgraph S2["Stage 2: expand search (all runs)"]
        SC["Steps 7-10 with scout calibration, narrower W"]
        SD["Final precursor q-values; symmetric protein FDR"]
        SC --> SD
    end

    EXP --> S2
    CALOUT --> S2
    RAW --> S2
    S2 --> REP[/"Report + protein matrix"/]

    ENT[/"Entrapment FASTA (validation only)"/] -.-> FULL
    REP -.-> VAL["Entrapment FDR check"]

    classDef risk fill:#fff3cd,stroke:#b8860b,stroke-width:2px;
    class SEEN,SB risk;
```
