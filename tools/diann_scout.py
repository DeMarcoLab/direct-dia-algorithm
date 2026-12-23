#!/usr/bin/env python3
"""Scout-then-expand search run entirely by DIA-NN (no fastdia engine).

The protein-guided two-stage search of docs/reports/proposal-protein-guided-search.md, done with
two ordinary DIA-NN runs:

  stage 1 (scout)   DIA-NN searches only the top N peptides of every gene (--scout-by gene,
                    default) or FASTA entry (--scout-by protein), ranked by the same
                    detectability heuristic as `fastdia --scout-top N`. A lenient gate
                    (precursor q <= --scout-q, default 0.05, proteotypic precursors) marks
                    genes/proteins as "seen". Decoy hits count exactly like target hits, and
                    seen proteins are the union over all runs.
  stage 2 (expand)  DIA-NN searches every peptide of the seen genes/proteins, with the final FDR
                    (--fdr, default 0.01) and, by default, the mass accuracies and scan window
                    that DIA-NN found in stage 1 (so it skips that optimisation).

Each stage is two DIA-NN calls, predict then search, as DIA-NN 2.x requires. Plain mzML runs get an
index first (DIA-NN skips mzML without one; see tools/mzml_index.py).

How DIA-NN is restricted to a peptide subset (--via):

  fasta-filter (default)  DIA-NN's own --fasta-filter option: the FULL FASTA is digested as
                          usual and only peptides whose stripped sequence is in a text file are
                          kept. Protein annotation, proteotypicity and decoys are made by DIA-NN
                          exactly as in a normal library-free search. DIA-NN predicts spectra
                          only for the kept peptides in each stage.
  library                 Filter the full predicted library (made once per FASTA + settings in
                          ~/.fastdia/libraries) to the subset, as .parquet with the original
                          column types and fragment order (DIA-NN README, "Spectral library
                          formats"), and give it to DIA-NN with --lib. No prediction per stage;
                          best when the same FASTA is searched again and again.

A "peptide FASTA" (one entry per peptide) is not used: it would change protein annotation and
proteotypicity, create junction peptides with missed cleavages, and break protein-level FDR.

Examples
  python3 tools/diann_scout.py --diann /path/to/diann --fasta human.fasta \
      --run a.raw --run b.raw --scout-top 3 --threads 16 --out-dir scout_out

  # same, plus a normal full DIA-NN search for timing and ID comparison
  python3 tools/diann_scout.py ... --compare-full

  # reuse the cached full predicted library instead of predicting in each stage
  python3 tools/diann_scout.py ... --via library [--generate]

  # hybrid: fastdia searches the scout (same peptides, its own predicted decoys), DIA-NN expands
  python3 tools/diann_scout.py ... --via library --scout-engine fastdia --fastdia build/fastdia

Outputs in --out-dir: stage1/ and stage2/ (peptide lists, DIA-NN reports and logs),
full/ (with --compare-full), summary.md and summary.tsv. The final result is
stage2/report.parquet. Its q-values are NOT trusted until checked by entrapment: see
docs/usage.md section 9.

Needs Python >= 3.8. Reading .parquet reports and --via library also need pandas + pyarrow
(environment.yml).
"""
import argparse
import csv
import math
import os
import re
import shlex
import subprocess
import sys
import time
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import diann_library as dl  # noqa: E402
import mzml_index  # noqa: E402
from _deps import require  # noqa: E402

# ------------------------------------------------------------------ masses, digest, ranking
# Same values and rules as src/library.cpp (residue_mass, digest) and src/scout.cpp
# (detectability, scout_rows), so the scout set matches `fastdia --scout-top N`.
PROTON = 1.007276466812
WATER = 18.0105646837
OX = 15.99491462
RES = {"G": 57.02146372, "A": 71.03711379, "S": 87.03202841, "P": 97.05276385, "V": 99.06841391,
       "T": 101.0476785, "C": 103.0091845 + 57.02146372, "L": 113.0840640, "I": 113.0840640,
       "N": 114.0429275, "D": 115.0269431, "Q": 128.0585775, "K": 128.0949630, "E": 129.0425931,
       "M": 131.0404846, "H": 137.0589119, "F": 147.0684139, "R": 156.1011110, "Y": 163.0633285,
       "W": 186.0793130}
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2,
      "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
      "Y": -1.3, "V": 4.2}


def precursor_mz(pep, z, n_ox=0):
    return (WATER + sum(RES[c] for c in pep) + n_ox * OX + z * PROTON) / z


def detectability(pep):
    """Port of fastdia::detectability (src/scout.cpp). Higher = more likely to be seen."""
    n = len(pep)
    mc = sum(1 for i in range(n - 1) if pep[i] in "KR" and pep[i + 1] != "P")
    kd = sum(KD.get(c, 0.0) for c in pep) / n if n else 0.0
    mz2 = precursor_mz(pep, 2)
    s = 0.0
    s -= 2.0 * mc
    s -= 1.5 * ("M" in pep)
    s -= 1.0 * (n > 0 and pep[0] == "Q")
    s -= 0.5 * (("DP" in pep) + ("NG" in pep))
    s -= 0.15 * abs(n - 13.0)
    s -= 1.0 * (mz2 < 400 or mz2 > 1000)
    s += 0.5 * min(max(kd, -2.0), 1.0)
    return round(s * 1e9) / 1e9  # as in C++: ties must not depend on floating-point rounding


def accession(header):
    """Protein ID as DIA-NN reports it: the UniProt accession (sp|P12345|NAME -> P12345), else the first word."""
    first = header.split()[0] if header.split() else header
    parts = first.split("|")
    return parts[1] if len(parts) >= 3 and parts[0] in ("sp", "tr") else first


def read_fasta(path):
    out, name, seq = [], None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(seq).upper()))
                name, seq = accession(line[1:]), []
            elif line:
                seq.append(line)
    if name is not None:
        out.append((name, "".join(seq).upper()))
    return out


def in_range(pep, s):
    """True if some precursor of pep (charges, up to var_mods Met-ox) falls in the m/z range, as in the C++ digest."""
    n_ox = min(pep.count("M"), s["var_mods"])
    return any(s["min_mz"] <= precursor_mz(pep, z, k) <= s["max_mz"]
               for z in range(s["min_charge"], s["max_charge"] + 1) for k in range(n_ox + 1))


def digest(proteins, s):
    """Trypsin (no cut before P), as tools/diann_library.diann_digest_flags tells DIA-NN.

    Returns (peptides in first-seen order, {peptide: [protein index, ...]})."""
    order, prots = [], {}
    for pi, (_, seq) in enumerate(proteins):
        sites = [0] + [i + 1 for i in range(len(seq) - 1) if seq[i] in "KR" and seq[i + 1] != "P"] + [len(seq)]
        for a in range(len(sites) - 1):
            for mc in range(s["missed_cleavages"] + 1):
                if a + 1 + mc >= len(sites):
                    break
                ln = sites[a + 1 + mc] - sites[a]
                if ln < s["min_length"]:
                    continue
                if ln > s["max_length"]:
                    break
                pep = seq[sites[a]:sites[a + 1 + mc]]
                if any(c not in RES for c in pep) or not in_range(pep, s):
                    continue
                v = prots.get(pep)
                if v is None:
                    order.append(pep)
                    prots[pep] = [pi]
                elif v[-1] != pi:
                    v.append(pi)
    return order, prots


# The self-test's golden lists were made with fastdia's digest before the Spectronaut defaults (length 7-30, at most
# one Met-ox); tests/test_scout.cpp uses the same settings.
SELF_TEST_SETTINGS = dict(dl.DEFAULTS, max_length=30, var_mods=1)


GN = re.compile(r"\bGN=(\S+)")


def read_reviewed(path):
    """True for every FASTA entry that is reviewed (UniProt '>sp|'), in file order."""
    with open(path) as f:
        return [line.startswith(">sp|") for line in f if line.startswith(">")]


def read_genes(path):
    """Gene of every FASTA entry (UniProt GN=), in file order; the accession when there is none."""
    out = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                m = GN.search(line)
                out.append(m.group(1) if m else accession(line[1:].strip()))
    return out


def group_peptides(proteins, prots, by, genes=None):
    """Map peptides to scout units: proteins (FASTA entries) or genes.

    Returns (unit names, {accession: unit}, {peptide: [unit, ...]}). By gene, isoforms and TrEMBL
    fragments of one gene form one unit, as in DIA-NN's default proteotypicity ("Genes")."""
    if by == "protein":
        names = [acc for acc, _ in proteins]
        of = list(range(len(proteins)))
    else:
        idx, names, of = {}, [], []
        for g in genes:
            if g not in idx:
                idx[g] = len(names)
                names.append(g)
            of.append(idx[g])
    acc_index = {}
    for i, (acc, _) in enumerate(proteins):
        acc_index.setdefault(acc, of[i])
    gp = {}
    for pep, v in prots.items():
        u = []
        for i in v:
            if of[i] not in u:
                u.append(of[i])
        gp[pep] = u
    return names, acc_index, gp


def read_scores(path):
    """Optional ranking from a file: peptide<TAB>score (higher = more likely seen), e.g. a learned model."""
    out = {}
    with open(path) as f:
        for row in csv.reader(f, delimiter="\t"):
            if len(row) >= 2:
                try:
                    out[row[0].strip().upper()] = float(row[1])
                except ValueError:
                    pass  # header
    return out


def scout_peptides(order, prots, n_proteins, top_n, scores=None, preferred=None):
    """Top N proteotypic peptides per protein (ties keep digest order, like std::stable_sort).

    `preferred` (a set): peptides ranked ahead of all others of their unit, e.g. those found in the
    reviewed (Swiss-Prot) entry of a gene, so TrEMBL-only fragments and variants fill the scout last."""
    score = lambda p: scores.get(p, -math.inf) if scores is not None else detectability(p)
    key = score if preferred is None else (lambda p: (p in preferred, score(p)))
    per = [[] for _ in range(n_proteins)]
    for pep in order:
        if len(prots[pep]) == 1:
            per[prots[pep][0]].append(pep)
    chosen = set()
    for v in per:
        v.sort(key=key, reverse=True)
        chosen.update(v[:top_n])
    return [p for p in order if p in chosen]


def expand_peptides(order, prots, seen_idx):
    """Every peptide (shared ones too) of a seen protein."""
    return [p for p in order if any(i in seen_idx for i in prots[p])]


# ------------------------------------------------------------------ reports
def read_report(path):
    """DIA-NN main report (.parquet, or .tsv from DIA-NN 1.x) -> list of dicts with the columns we need."""
    if path.endswith(".parquet"):
        pd = require("pandas", "reading a DIA-NN .parquet report")
        require("pyarrow", "reading a DIA-NN .parquet report")
        df = pd.read_parquet(path)
        return df.to_dict("records")
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def report_path(p):
    """DIA-NN 1.x writes .tsv where 2.x writes .parquet."""
    if not os.path.exists(p) and p.endswith(".parquet") and os.path.exists(p[:-8] + ".tsv"):
        return p[:-8] + ".tsv"
    return p


def is_decoy(r):
    return str(r.get("Decoy", "0")).strip() in ("1", "1.0", "True", "true")


def is_proteotypic(r):
    v = r.get("Proteotypic")
    if v is not None and str(v) not in ("", "nan", "None"):
        return str(v).strip() in ("1", "1.0", "True", "true")
    return ";" not in str(r.get("Protein.Ids", ""))


def gate(rows, scout_q, acc_index, pep_prots):
    """Proteins seen in the scout: proteotypic precursor at q <= scout_q, target OR decoy.

    Returns (seen protein indices, stats)."""
    by_t, by_d = set(), set()
    n_decoy_rows = n_decoy_unmapped = n_rows = 0
    for r in rows:
        try:
            q = float(r.get("Q.Value"))
        except (TypeError, ValueError):
            continue
        if not math.isfinite(q) or q > scout_q or not is_proteotypic(r):
            continue
        n_rows += 1
        dec = is_decoy(r)
        ids = [acc_index[x] for x in str(r.get("Protein.Ids", "")).split(";") if x in acc_index]
        if not ids and not dec:  # fall back on the peptide for targets
            ids = pep_prots.get(str(r.get("Stripped.Sequence", "")).upper(), [])
        if dec:
            n_decoy_rows += 1
            if not ids:
                n_decoy_unmapped += 1
        (by_d if dec else by_t).update(ids)
    return by_t | by_d, dict(gate_rows=n_rows, decoy_rows=n_decoy_rows, decoy_rows_unmapped=n_decoy_unmapped,
                             seen_by_target=len(by_t), seen_only_by_decoy=len(by_d - by_t))


# ------------------------------------------------------------------ DIA-NN log: calibration to reuse
AVG = re.compile(r"Averaged recommended settings.*?Mass accuracy\s*=\s*([\d.]+)\s*ppm.*?"
                 r"MS1 accuracy\s*=\s*([\d.]+)\s*ppm.*?Scan window\s*=\s*(\d+)", re.I | re.S)
ONE = [("mass_acc", re.compile(r"Optimised mass accuracy:\s*([\d.]+)\s*ppm", re.I)),
       ("mass_acc_ms1", re.compile(r"Recommended MS1 mass accuracy setting:\s*([\d.]+)\s*ppm", re.I)),
       ("window", re.compile(r"Optimised scan window:\s*(\d+)|Scan window radius set to\s*(\d+)", re.I))]


def calibration_from_log(path):
    """Mass accuracies and scan window DIA-NN settled on in stage 1, from its log (None if not found).

    Uses the 'Averaged recommended settings for this experiment' line when present, else the
    median of the per-run values. The log wording is DIA-NN's and may change between versions."""
    if not os.path.exists(path):
        return None
    with open(path, errors="replace") as f:
        text = f.read()
    m = AVG.findall(text)
    if m:
        ms2, ms1, win = m[-1]
        return dict(mass_acc=float(ms2), mass_acc_ms1=float(ms1), window=int(win))
    got = {}
    for k, rx in ONE:
        vals = [float(next(g for g in x if g)) if isinstance(x, tuple) else float(x) for x in rx.findall(text)]
        if vals:
            vals.sort()
            got[k] = vals[len(vals) // 2]
    if len(got) < 3:
        return None
    got["window"] = int(round(got["window"]))
    return got


def calibration_flags(c):
    return ["--mass-acc", f"{c['mass_acc']:g}", "--mass-acc-ms1", f"{c['mass_acc_ms1']:g}",
            "--window", str(c["window"])]


# ------------------------------------------------------------------ library mode
STRIPPED_COLS = ("Stripped.Sequence", "PeptideSequence", "StrippedPeptide")
MODIFIED_COLS = ("Modified.Sequence", "ModifiedPeptide", "FullUniModPeptideName", "ModifiedSequence")


def strip_mods(s):
    return re.sub(r"\(.*?\)|\[.*?\]|[^A-Z]", "", str(s))


def filter_library(src, dst, keep):
    """Write the rows of library `src` whose stripped sequence is in `keep` to `dst`.

    .parquet: pyarrow filter, which keeps the schema (FLOAT / INT64 types) and the row
    (= fragment) order, as DIA-NN's README requires for edited libraries."""
    if src.endswith(".parquet"):
        pa = require("pyarrow", "filtering a .parquet library")
        pc = require("pyarrow.compute", "filtering a .parquet library")
        pq = require("pyarrow.parquet", "filtering a .parquet library")
        keep_arr = pa.array(sorted(keep))
        # one row group at a time: a full human + entrapment library (49M fragment rows) does not fit
        # in 15 GB as one table
        f = pq.ParquetFile(src)
        names = f.schema_arrow.names
        col = next((c for c in STRIPPED_COLS if c in names), None)
        mcol = next((c for c in MODIFIED_COLS if c in names), None)
        if not col and not mcol:
            sys.exit(f"{src}: no peptide sequence column (looked for {STRIPPED_COLS + MODIFIED_COLS})")
        n = 0
        with pq.ParquetWriter(dst, f.schema_arrow) as w:
            for g in range(f.num_row_groups):
                t = f.read_row_group(g)
                seqs = t[col] if col else pa.array([strip_mods(x) for x in t[mcol].to_pylist()])
                out = t.filter(pc.is_in(seqs, value_set=keep_arr))
                w.write_table(out)
                n += out.num_rows
                del t, out
        return n
    # .tsv / .csv table library
    sep = "," if src.endswith(".csv") else "\t"
    n = 0
    with open(src, newline="") as f, open(dst, "w", newline="") as g:
        rd = csv.reader(f, delimiter=sep)
        wr = csv.writer(g, delimiter=sep)
        head = next(rd)
        wr.writerow(head)
        si = next((head.index(c) for c in STRIPPED_COLS if c in head), None)
        mi = next((head.index(c) for c in MODIFIED_COLS if c in head), None)
        if si is None and mi is None:
            sys.exit(f"{src}: no peptide sequence column")
        for row in rd:
            s = row[si] if si is not None else strip_mods(row[mi])
            if s in keep:
                wr.writerow(row)
                n += 1
    return n


def resolve_full_library(a, settings):
    """The full predicted library as a table DIA-NN reads with --lib (.parquet or .tsv), from the
    default library folder (generate with DIA-NN once, asking first unless --generate)."""
    if a.library:
        src = a.library
    else:
        d = dl.lib_dir(a)
        name = dl.library_key(a.fasta, settings)
        log = os.path.join(d, name + ".log")
        src = None
        for ext in (".parquet", ".tsv", ".predicted.speclib"):
            if os.path.exists(os.path.join(d, name + ext)):
                src = os.path.join(d, name + ext)
                break
        if src is None:
            print(f"No predicted library for {os.path.basename(a.fasta)} with these settings in {d}", file=sys.stderr)
            if not a.generate:
                if a.yes or not sys.stdin.isatty():
                    sys.exit("give --generate to predict it with DIA-NN once, or --library FILE")
                if dl.ask("generate it now with DIA-NN? [y/n] ", {"y", "n"}) != "y":
                    sys.exit(1)
            src = dl.generate_with_diann(a.diann, a.fasta, settings, d, name, a.threads, log)
        if src.endswith(".speclib"):
            src = dl.speclib_to_parquet(a.diann, src, d, name, a.threads, log)
    if src.endswith(".speclib"):
        sys.exit("--library must be a table (.parquet/.tsv); convert a .speclib with tools/diann_library.py first")
    return src


# ------------------------------------------------------------------ running DIA-NN
def diann_prefix(a):
    return getattr(a, "diann_cmd", None) or [a.diann or "diann"]


def predict_cmd(a, settings, out_dir, peptides_file=None):
    """DIA-NN predicts a library from the full FASTA, kept to the listed peptides by --fasta-filter.

    DIA-NN 2.x wants prediction and search as separate steps ("the in silico-predicted library must
    be generated in a separate pipeline step"), so each stage is predict, then search."""
    cmd = diann_prefix(a) + ["--fasta", a.fasta, "--fasta-search", "--predictor", "--gen-spec-lib",
                             "--out-lib", os.path.join(out_dir, "lib.parquet"), "--temp", out_dir,
                             "--verbose", str(a.verbose)] + dl.diann_digest_flags(settings)
    if peptides_file:
        cmd += ["--fasta-filter", peptides_file]
    if a.threads:
        cmd += ["--threads", str(a.threads)]
    return cmd


def find_speclib(out_dir, since):
    p = os.path.join(out_dir, "lib.predicted.speclib")
    if os.path.exists(p):
        return p
    c = [os.path.join(out_dir, f) for f in os.listdir(out_dir)
         if f.endswith(".speclib") and os.path.getmtime(os.path.join(out_dir, f)) >= since - 1]
    if not c:
        sys.exit(f"DIA-NN did not write a .predicted.speclib in {out_dir}; see predict.log there")
    return max(c, key=os.path.getmtime)


def stage_library(a, settings, out_dir, peptides, full_lib, name):
    """The library one stage searches, and the seconds it took to make: a filtered copy of the full
    library (--via library), or a DIA-NN prediction kept to `peptides` (None = everything)."""
    t0 = time.perf_counter()
    f = None
    if peptides is not None:
        f = os.path.join(out_dir, name + "_peptides.txt")
        write_list(f, peptides)
    if full_lib:
        if peptides is None:
            return full_lib, 0.0
        lib = os.path.join(out_dir, name + (".parquet" if full_lib.endswith(".parquet") else ".tsv"))
        n = filter_library(full_lib, lib, set(peptides))
        print(f"{name}: {n} library rows -> {lib}", file=sys.stderr)
        return lib, time.perf_counter() - t0
    since = time.time()
    run_timed(predict_cmd(a, settings, out_dir, f), os.path.join(out_dir, "predict.log"), a.dry_run)
    if a.dry_run:
        return os.path.join(out_dir, "lib.predicted.speclib"), 0.0
    return find_speclib(out_dir, since), time.perf_counter() - t0


def stage_cmd(a, out_dir, qvalue, lib, calib=None, decoys=False, extra=""):
    report = os.path.join(out_dir, "report.parquet")
    # protein annotation comes from the library, which DIA-NN made from the full FASTA
    cmd = diann_prefix(a) + ["--lib", lib, "--fasta", a.fasta]
    for r in a.run:
        cmd += ["--f", r]
    cmd += ["--out", report, "--qvalue", f"{qvalue:g}", "--temp", out_dir, "--verbose", str(a.verbose)]
    if decoys:
        cmd += ["--report-decoys"]
    if a.threads:
        cmd += ["--threads", str(a.threads)]
    if calib:
        cmd += calibration_flags(calib)
    cmd += shlex.split(a.diann_extra) + shlex.split(extra)
    return cmd, report


def run_timed(cmd, log_path, dry):
    print("$ " + " ".join(shlex.quote(c) for c in cmd), file=sys.stderr)
    if dry:
        return 0.0
    t0 = time.perf_counter()
    with open(log_path, "w") as log:
        p = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    dt = time.perf_counter() - t0
    if p.returncode != 0:
        sys.exit(f"DIA-NN failed ({p.returncode}), see {log_path}")
    with open(log_path, errors="replace") as f:
        bad = [ln.strip() for ln in f if "failed to load" in ln or "Failure reading input file" in ln]
    if bad:  # DIA-NN skips unreadable runs and still exits 0
        sys.exit(f"DIA-NN could not read a run ({bad[0]}); see {log_path}")
    return dt


def write_list(path, peps):
    with open(path, "w") as f:
        f.write("\n".join(peps) + ("\n" if peps else ""))


SCOUT_Q = "Scout.Q.Value"


def add_scout_q(rows1, rows2, scout):
    """Scout.Q.Value: for a precursor of a scout peptide, the larger of its stage-1 and stage-2 q-values.

    Stage 2 searches the scout peptides again, in a library made mostly of proteins that are present,
    and in an entrapment test it promoted false scout hits (13 entrapment hits at 1 % in stage 1, 35 in
    stage 2). A scout precursor must pass in stage 1 too, where its q-value was estimated in an
    unselected search space. Other precursors keep their stage-2 Q.Value."""
    q1 = {}
    for r in rows1:
        if is_decoy(r):
            continue
        try:
            q = float(r.get("Q.Value"))
        except (TypeError, ValueError):
            continue
        k = (os.path.basename(str(r.get("Run", ""))), str(r.get("Precursor.Id", "")))
        q1[k] = min(q, q1.get(k, 1.0))
    for r in rows2:
        q = float(r.get("Q.Value", 1.0))
        if str(r.get("Stripped.Sequence", "")).upper() in scout:
            q = max(q, q1.get((os.path.basename(str(r.get("Run", ""))), str(r.get("Precursor.Id", ""))), 1.0))
        r[SCOUT_Q] = q
    return rows2


def write_final_report(rows, src, out_dir):
    """The stage-2 report with the Scout.Q.Value column, next to summary.md."""
    if src.endswith(".parquet"):
        pd = require("pandas", "writing the final report")
        dst = os.path.join(out_dir, "report.parquet")
        pd.DataFrame(rows).to_parquet(dst, index=False)
    else:
        dst = os.path.join(out_dir, "report.tsv")
        with open(dst, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else [SCOUT_Q], delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    return dst


def count_ids(rows, q=0.01):
    """Target precursors and proteotypic genes (proteins if no Genes column) at q, over all runs.

    Uses Scout.Q.Value when the rows have it (stage 2 of the scout), else Q.Value."""
    prec, prot = set(), set()
    for r in rows:
        if is_decoy(r):
            continue
        try:
            if float(r.get(SCOUT_Q, r.get("Q.Value"))) > q:
                continue
        except (TypeError, ValueError):
            continue
        prec.add((os.path.basename(str(r.get("Run", ""))), str(r.get("Precursor.Id", ""))))
        pq_ = r.get("Protein.Q.Value")
        if is_proteotypic(r) and (pq_ is None or str(pq_) in ("", "nan") or float(pq_) <= q):
            g = str(r.get("Genes", "") or "")
            prot.add(g if g and g != "nan" else str(r.get("Protein.Ids", "")))  # genes, as DIA-NN counts them
    return len(prec), len(prot)


# ------------------------------------------------------------------ main workflow
def indexed_runs(a):
    """DIA-NN skips mzML files without an index; give it indexed copies (same file names)."""
    out = []
    for r in a.run:
        if r.lower().endswith(".mzml") and os.path.isfile(r) and not mzml_index.is_indexed(r):
            d = os.path.join(a.out_dir, "mzml_indexed")
            os.makedirs(d, exist_ok=True)
            dst = os.path.join(d, os.path.basename(r))
            if not (os.path.exists(dst) and os.path.getmtime(dst) >= os.path.getmtime(r)):
                n, _ = mzml_index.index_mzml(r, dst)
                print(f"{r} has no mzML index, which DIA-NN needs: indexed copy {dst} ({n} spectra)", file=sys.stderr)
            r = dst
        out.append(r)
    return out


# ------------------------------------------------------------------ hybrid: fastdia scouts, DIA-NN expands
def precursor_ids(full_lib, peptides):
    """Precursor.Id of every library precursor of the listed peptides (targets; fastdia adds their decoys)."""
    pd = require("pandas", "reading the full predicted library")
    require("pyarrow", "reading the full predicted library")
    cols = ["Precursor.Id", "Stripped.Sequence"]
    df = pd.read_parquet(full_lib, columns=cols) if full_lib.endswith(".parquet") else \
        pd.read_csv(full_lib, sep="\t", usecols=cols)
    df = df.drop_duplicates("Precursor.Id")
    return df.loc[df["Stripped.Sequence"].isin(set(peptides)), "Precursor.Id"].tolist()


def resolve_fdlib(a, settings):
    """The fastdia library (.fdlib, with its predicted decoys) of the same FASTA and settings."""
    if a.fdlib:
        return a.fdlib
    d = dl.lib_dir(a)
    fd = os.path.join(d, dl.fdlib_name(dl.library_key(a.fasta, settings), a) + ".fdlib")
    if not os.path.exists(fd):
        sys.exit(f"--scout-engine fastdia needs the fastdia library {fd}: make it once with "
                 f"tools/diann_library.py --fasta {a.fasta} --fastdia FASTDIA, or give --fdlib")
    return fd


def fastdia_scout(a, settings, out_dir, scout, full_lib):
    """Stage 1 by fastdia: the scout peptides (same ranking as the DIA-NN scout) cut from the fastdia
    library with `fastdia subset-lib`, searched with `fastdia search` (targets and their predicted decoys),
    reported down to q = --scout-q. Returns (rows in DIA-NN's column names, library s, search s)."""
    t0 = time.perf_counter()
    write_list(os.path.join(out_dir, "scout_peptides.txt"), scout)
    keep = os.path.join(out_dir, "scout_precursors.tsv")
    ids = precursor_ids(full_lib, scout)
    with open(keep, "w") as f:
        f.write("Precursor.Id\n" + "".join(x + "\n" for x in ids))
    lib = os.path.join(out_dir, "scout.fdlib")
    run_timed([a.fastdia, "subset-lib", "--lib", resolve_fdlib(a, settings), "--keep", keep, "--out-lib", lib],
              os.path.join(out_dir, "subset.log"), a.dry_run)
    t_lib = time.perf_counter() - t0
    rep = os.path.join(out_dir, "report.tsv")
    cmd = [a.fastdia, "search", "--lib", lib, "--out", rep, "--fdr", f"{a.scout_q:g}"]
    for r in a.run:
        cmd += ["--run", r]
    if a.threads:
        cmd += ["--threads", str(a.threads)]
    cmd += shlex.split(a.fastdia_extra)
    t = run_timed(cmd, os.path.join(out_dir, "fastdia.log"), a.dry_run)
    if a.dry_run:
        return [], t_lib, t
    rows = []
    with open(rep, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            prots = r["proteins"]
            rows.append({"Run": r["run"], "Precursor.Id": r["precursor_id"], "Stripped.Sequence": r["stripped_sequence"],
                         "Protein.Ids": prots, "Proteotypic": int(";" not in prots), "Q.Value": float(r["qvalue"]),
                         "Decoy": int(r["decoy"])})
    return rows, t_lib, t


def run(a):
    settings = dl.settings_of(a)
    os.makedirs(a.out_dir, exist_ok=True)
    a.run = indexed_runs(a)
    s1, s2 = os.path.join(a.out_dir, "stage1"), os.path.join(a.out_dir, "stage2")
    os.makedirs(s1, exist_ok=True)
    os.makedirs(s2, exist_ok=True)

    t0 = time.perf_counter()
    proteins = read_fasta(a.fasta)
    order, raw_prots = digest(proteins, settings)
    units, acc_index, prots = group_peptides(proteins, raw_prots, a.scout_by,
                                             read_genes(a.fasta) if a.scout_by == "gene" else None)
    scores = read_scores(a.scores) if a.scores else None
    preferred = None
    if a.prefer_reviewed:
        rev = read_reviewed(a.fasta)
        rev_peps = {p for p, v in raw_prots.items() if any(rev[i] for i in v)}
        if 0 < len(rev_peps) < len(order):  # only matters when reviewed and unreviewed entries are mixed
            preferred = rev_peps
    scout = scout_peptides(order, prots, len(units), a.scout_top, scores, preferred)
    t_prep = time.perf_counter() - t0
    print(f"digest: {len(proteins)} proteins ({len(units)} {a.scout_by}s), {len(order)} peptides; scout (top "
          f"{a.scout_top}/{a.scout_by}): {len(scout)} peptides ({100 * len(scout) / max(1, len(order)):.1f} %)",
          file=sys.stderr)

    full_lib = resolve_full_library(a, settings) if a.via == "library" else None

    # ---- stage 1: scout (DIA-NN, or fastdia with --scout-engine fastdia)
    log1 = os.path.join(s1, "diann.log")
    if a.scout_engine == "fastdia":
        rows1, tl1, t1 = fastdia_scout(a, settings, s1, scout, full_lib)
        rep1 = os.path.join(s1, "report.tsv")
    else:
        lib1, tl1 = stage_library(a, settings, s1, scout, full_lib, "scout")
        cmd1, rep1 = stage_cmd(a, s1, a.scout_q, lib1, decoys=True)
        t1 = run_timed(cmd1, log1, a.dry_run)
    if a.dry_run:
        print("dry run: stage 2 depends on stage 1's report; stopping here", file=sys.stderr)
        return 0
    if a.scout_engine != "fastdia":
        rep1 = report_path(rep1)
        rows1 = read_report(rep1)
    if not any("Decoy" in r for r in rows1[:1]) and rows1:
        sys.exit(f"{rep1} has no 'Decoy' column: this DIA-NN did not report decoys (--report-decoys), so the "
                 "scout gate cannot treat decoys like targets. Use DIA-NN 1.9 or later.")
    seen, st = gate(rows1, a.scout_q, acc_index, prots)
    if st["decoy_rows"] == 0:
        print("warning: no decoy passed the scout gate; with a lenient gate some normally do. Check the stage-1 "
              "report has decoys (DIA-NN --report-decoys).", file=sys.stderr)
    if st["decoy_rows_unmapped"]:
        frac = st["decoy_rows_unmapped"] / st["decoy_rows"]
        msg = (f"{st['decoy_rows_unmapped']} of {st['decoy_rows']} decoy rows at the gate have no protein ID that "
               "matches the FASTA, so their proteins cannot be expanded.")
        if frac > 0.05:
            sys.exit("error: " + msg + " Check how Protein.Ids is written in stage1/report and the FASTA headers.")
        print("warning: " + msg, file=sys.stderr)

    # ---- stage 2: expand
    expand = expand_peptides(order, prots, seen)
    calib = None
    if a.reuse_calibration and a.scout_engine == "fastdia":
        print("stage 1 was fastdia: DIA-NN optimises mass accuracies and scan window in stage 2", file=sys.stderr)
    elif a.reuse_calibration:
        calib = calibration_from_log(log1)
        if calib:
            print(f"stage 2 uses stage-1 calibration: MS2 {calib['mass_acc']:g} ppm, MS1 {calib['mass_acc_ms1']:g} ppm, "
                  f"window {calib['window']}", file=sys.stderr)
        else:
            print("stage-1 log has no recommended mass accuracies; stage 2 optimises its own", file=sys.stderr)
    lib2, tl2 = stage_library(a, settings, s2, expand, full_lib, "expand")
    cmd2, rep2 = stage_cmd(a, s2, a.fdr, lib2, calib=calib, extra=a.expand_extra)
    t2 = run_timed(cmd2, os.path.join(s2, "diann.log"), False)
    rep2 = report_path(rep2)
    rows2 = add_scout_q(rows1, read_report(rep2), set(scout))
    final = write_final_report(rows2, rep2, a.out_dir)
    print(f"final report: {final} (filter precursors on {SCOUT_Q})", file=sys.stderr)

    # ---- optional full search for comparison
    t_full = rows_full = None
    tlf = 0.0
    if a.compare_full:
        sf = os.path.join(a.out_dir, "full")
        os.makedirs(sf, exist_ok=True)
        libf, tlf = stage_library(a, settings, sf, None, full_lib, "full")
        cmdf, repf = stage_cmd(a, sf, a.fdr, libf, extra=a.expand_extra)
        t_full = run_timed(cmdf, os.path.join(sf, "diann.log"), False) + tlf
        rows_full = read_report(report_path(repf))

    # entrapment FASTA (tools/entrapment.py): the share of entrapment in what stage 2 searched is the
    # r to evaluate stage 2 with, since the gate removes most entrapment proteins from the search
    is_ent = [acc.startswith("ENTRAP_") for acc, _ in proteins]
    r_eff = None
    if any(is_ent):
        n_e = sum(1 for p in expand if all(is_ent[i] for i in raw_prots[p]))
        r_eff = n_e / max(1, len(expand) - n_e)
    write_summary(a, dict(r_eff=r_eff, 
        proteins=len(proteins), units=len(units), peptides=len(order), scout_peptides=len(scout), seen_proteins=len(seen),
        expand_peptides=len(expand), prep_s=t_prep, lib1_s=tl1, stage1_s=t1, lib2_s=tl2, stage2_s=t2,
        full_s=t_full, full_lib_s=tlf,
        calibration=calib, **st), rows2, rows_full)
    return 0


def write_summary(a, s, rows2, rows_full):
    n_prec, n_prot = count_ids(rows2, a.fdr)
    lib_how = "filtered" if a.via == "library" else "predicted"
    pct = lambda x: f"{100 * x / max(1, s['peptides']):.1f} %"
    total = s["prep_s"] + s["lib1_s"] + s["stage1_s"] + s["lib2_s"] + s["stage2_s"]
    lines = ["# DIA-NN scout-then-expand", "",
             f"Scout engine: {a.scout_engine}" + (" (hybrid: fastdia scouts, DIA-NN expands)" if a.scout_engine == "fastdia" else "")
             + ".", "",
             f"Scout: top {a.scout_top} peptides per {a.scout_by}, gate precursor q <= {a.scout_q:g} (targets and decoys), "
             f"restricted with `--via {a.via}`.", "",
             "| | peptides | share of full digest |", "|---|---|---|",
             f"| full digest | {s['peptides']} | 100 % |",
             f"| stage 1 (scout) | {s['scout_peptides']} | {pct(s['scout_peptides'])} |",
             f"| stage 2 (expand) | {s['expand_peptides']} | {pct(s['expand_peptides'])} |", "",
             f"FASTA: {s['proteins']} entries, {s['units']} {a.scout_by}s; {a.scout_by}s seen in scout: "
             f"{s['seen_proteins']} "
             f"({s['seen_by_target']} by a target, {s['seen_only_by_decoy']} only by a decoy).", "",
             "| step | wall time (s) |", "|---|---|",
             f"| digest + ranking | {s['prep_s']:.1f} |",
             f"| stage 1 library ({lib_how}) | {s['lib1_s']:.1f} |", f"| stage 1 search | {s['stage1_s']:.1f} |",
             f"| stage 2 library | {s['lib2_s']:.1f} |", f"| stage 2 search | {s['stage2_s']:.1f} |",
             f"| **total** | {total:.1f} |"]
    if s["full_s"] is not None:
        lines += [f"| full DIA-NN: library + search | {s['full_lib_s']:.1f} + {s['full_s'] - s['full_lib_s']:.1f} "
                  f"= {s['full_s']:.1f} |", "",
                  f"Speed-up vs full search: **{s['full_s'] / total:.2f}x**" if total > 0 else ""]
    lines += ["", f"Result: `{os.path.join(a.out_dir, 'report.parquet')}` (`.tsv` with DIA-NN 1.x; DIA-NN's stage-2 report plus `{SCOUT_Q}`: "
                  "scout precursors must also pass in stage 1; filter precursors on it).",
              "", f"Stage 2 at {SCOUT_Q} <= {a.fdr:g}: {n_prec} precursors (summed over runs), {n_prot} proteotypic proteins."]
    row = dict(scout_engine=a.scout_engine, scout_top=a.scout_top, scout_by=a.scout_by, via=a.via, peptides=s["peptides"], scout_peptides=s["scout_peptides"],
               expand_peptides=s["expand_peptides"], seen_proteins=s["seen_proteins"],
               seen_only_by_decoy=s["seen_only_by_decoy"], time_total_s=round(total, 1),
               precursors=n_prec, proteins=n_prot)
    if rows_full is not None:
        f_prec, f_prot = count_ids(rows_full, a.fdr)
        lines += [f"Full search at q <= {a.fdr:g}: {f_prec} precursors, {f_prot} proteotypic genes "
                  f"(scout keeps {100 * n_prec / max(1, f_prec):.1f} % / {100 * n_prot / max(1, f_prot):.1f} %)."]
        row.update(time_full_s=round(s["full_s"], 1), precursors_full=f_prec, proteins_full=f_prot)
    if s["calibration"]:
        c = s["calibration"]
        lines += ["", f"Stage 2 reused stage-1 calibration: --mass-acc {c['mass_acc']:g} --mass-acc-ms1 "
                      f"{c['mass_acc_ms1']:g} --window {c['window']}."]
    if s.get("r_eff") is not None:
        lines += ["", f"Entrapment FASTA: entrapment-only peptides are {s['r_eff']:.4f} x the others in the stage-2 "
                      f"search, so evaluate stage 2 with `tools/entrapment.py evaluate --report "
                      f"{os.path.join(a.out_dir, 'stage2', 'report.parquet')} --ratio {s['r_eff']:.4f}`."]
        row.update(entrapment_ratio_stage2=round(s["r_eff"], 5))
    lines += ["", "Not yet validated: stage-2 q-values come from a search of a selected subset (proposal, FDR risks "
                  "1-4). Check with an entrapment FASTA before trusting them (docs/usage.md section 9).", ""]
    with open(os.path.join(a.out_dir, "summary.md"), "w") as f:
        f.write("\n".join(lines))
    with open(os.path.join(a.out_dir, "summary.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(row), delimiter="\t")
        w.writeheader()
        w.writerow(row)
    print("\n".join(lines))


# ------------------------------------------------------------------ self-test with a fake DIA-NN
FAKE_LOG = ("[0:01] Optimised mass accuracy: 11.5 ppm\n[0:02] Recommended MS1 mass accuracy setting: 6 ppm\n"
            "Averaged recommended settings for this experiment: Mass accuracy = 11ppm, MS1 accuracy = 6ppm, "
            "Scan window = 7\n")


def fake_diann(argv):
    """Stands in for DIA-NN: reads the peptide subset and writes a .tsv report (DIA-NN 1.x style).

    Every searched peptide of protein A* is 'found'; of protein B* nothing is found; a decoy of
    a peptide of protein D* passes the lenient gate, so D must be expanded too."""
    args, i = {}, 0
    multi = defaultdict(list)
    while i < len(argv):
        if i + 1 < len(argv) and not argv[i + 1].startswith("--"):
            args[argv[i]] = argv[i + 1]
            multi[argv[i]].append(argv[i + 1])
            i += 2
        else:
            args[argv[i]] = ""
            i += 1
    fasta = read_fasta(args["--fasta"])
    with open(os.path.join(args["--temp"], "fake.log"), "a") as f:
        f.write(" ".join(argv) + "\n")
    if "--fasta-search" in args:  # predict: a 'speclib' (here a table) of the kept peptides
        assert "--gen-spec-lib" in args and "--f" not in args, "predict and search must be separate steps"
        peps = digest(fasta, SELF_TEST_SETTINGS)[0]
        if "--fasta-filter" in args:
            with open(args["--fasta-filter"]) as f:
                keep = {x.strip() for x in f if x.strip()}
            peps = [p for p in peps if p in keep]
        with open(args["--out-lib"][: -len(".parquet")] + ".predicted.speclib", "w") as f:
            f.write("Stripped.Sequence\n" + "".join(p + "\n" for p in peps))
        return 0
    assert "--lib" in args, "a search needs a library"
    with open(args["--lib"]) as f:
        peps = sorted({r["Stripped.Sequence"] for r in csv.DictReader(f, delimiter="\t")})
    owner = {}
    for acc, seq in fasta:
        for p in peps:
            if p in seq:
                owner.setdefault(p, []).append(acc)
    out = args["--out"][:-8] + ".tsv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Run", "Precursor.Id", "Stripped.Sequence", "Protein.Ids", "Proteotypic", "Q.Value",
                    "Protein.Q.Value", "RT", "Precursor.Quantity", "Decoy"])
        for run in multi["--f"]:
            for p in peps:
                accs = owner.get(p, [])
                if accs and all(x.startswith("A") for x in accs):
                    w.writerow([run, p + "2", p, ";".join(accs), int(len(accs) == 1), 0.001, 0.001, 10, 100, 0])
                if accs == ["D1"] and "--report-decoys" in args:
                    w.writerow([run, p[::-1] + "2", p[::-1], "D1", 1, 0.03, 0.03, 10, 100, 1])
    print(FAKE_LOG)
    return 0


def self_test():
    import tempfile
    d = tempfile.mkdtemp()
    fasta = os.path.join(d, "t.fasta")
    seqs = {"sp|A1|A1_HUMAN": "MAGLLEDSTVKVLPEAGSFAEKAQETLNVRSAGDLFTIHERWQLPLDGSSNIAPSK",
            "sp|A2|A2_HUMAN": "TTAVLGNEDKLAPYTESGLVNASRFIVGDHQPSAEKLLSGWTIDNPAAAPEFLK",
            "sp|B1|B1_HUMAN": "QWERTYIPASDFGHKLCVNSTEAPLLDGRVVESIGDPTAAWNNLLYKMMPQSTR",
            "sp|D1|D1_HUMAN": "GGYTPLSDAVIEKNNPLQDTWSAEFRYLLGHVESPTAMDKSPLVTAGHEDILR"}
    with open(fasta, "w") as f:
        for k, v in seqs.items():
            f.write(f">{k} test\n{v}\n")
    s = dict(SELF_TEST_SETTINGS)
    proteins = read_fasta(fasta)
    assert [p[0] for p in proteins] == ["A1", "A2", "B1", "D1"], proteins
    order, prots = digest(proteins, s)
    assert order and all(7 <= len(p) <= 30 for p in order)
    assert abs(precursor_mz("PEPTIDEK", 2) - 464.7350) < 1e-3, precursor_mz("PEPTIDEK", 2)
    sc = scout_peptides(order, prots, len(proteins), 2)
    per = defaultdict(int)
    for p in sc:
        per[prots[p][0]] += 1
    assert all(v <= 2 for v in per.values()) and len(per) == 4, per
    # same list as tests/test_scout.cpp (scout_rows_golden_list_shared_with_python)
    assert sorted(sc) == ["FIVGDHQPSAEK", "GGYTPLSDAVIEK", "LAPYTESGLVNASR", "LCVNSTEAPLLDGR", "SAGDLFTIHER",
                          "SPLVTAGHEDILR", "TYIPASDFGHK", "VLPEAGSFAEK"], sorted(sc)
    # by gene: isoforms of one gene are one unit; a peptide shared only between them is proteotypic
    gfa = os.path.join(d, "g.fasta")
    with open(gfa, "w") as f:
        f.write(">sp|P1|X OS=Homo sapiens GN=G1\nAAAAAAAAAAKCCCCCCCKDDDDDDDK\n>sp|P1-2|X GN=G1\nAAAAAAAAAAKCCCCCCCKEEEEEEEK\n"
                ">tr|Q9|Y\nAAAAAAAAAAKFFFFFFFK\n")
    gp_ = read_fasta(gfa)
    assert read_genes(gfa) == ["G1", "G1", "Q9"]
    go, gpr = digest(gp_, s)
    names, ai, gg = group_peptides(gp_, gpr, "gene", read_genes(gfa))
    assert names == ["G1", "Q9"] and ai == {"P1": 0, "P1-2": 0, "Q9": 1}
    assert gg["CCCCCCCK"] == [0] and gg["AAAAAAAAAAK"] == [0, 1]
    assert "CCCCCCCK" in scout_peptides(go, gg, 2, 5) and "AAAAAAAAAAK" not in scout_peptides(go, gg, 2, 5)
    assert scout_peptides(go, gg, 2, 1, preferred={"EEEEEEEK"})[0] == "EEEEEEEK"  # reviewed peptides first
    # missed cleavage is penalised, as in src/scout.cpp
    assert detectability("LAPYTESGLVNASR") > detectability("LAPYTESGLVNASRFIVGDHQPSAEK")
    # calibration parsing
    log = os.path.join(d, "x.log")
    with open(log, "w") as f:
        f.write(FAKE_LOG)
    assert calibration_from_log(log) == dict(mass_acc=11.0, mass_acc_ms1=6.0, window=7)
    with open(log, "w") as f:
        f.write(FAKE_LOG.split("Averaged")[0] + "[0:03] Optimised scan window: 8\n")
    assert calibration_from_log(log) == dict(mass_acc=11.5, mass_acc_ms1=6.0, window=8)

    # end to end, both ways of restricting DIA-NN
    me = [sys.executable, os.path.abspath(__file__), "--fake-diann"]
    for via in ("fasta-filter", "library"):
        if via == "library":
            lib = os.path.join(d, "full_lib.tsv")
            with open(lib, "w") as f:
                f.write("Precursor.Id\tModified.Sequence\tStripped.Sequence\tPrecursor.Charge\tProduct.Mz\tProtein.Ids\n")
                for p in order:
                    for k in range(3):  # three fragment rows per precursor, order must be kept
                        f.write(f"{p}2\t{p}\t{p}\t2\t{100 + k}\t{';'.join(proteins[i][0] for i in prots[p])}\n")
        out = os.path.join(d, "out_" + via)
        argv = ["--diann", "unused", "--fasta", fasta, "--run", "r1.mzML", "--run", "r2.mzML", "--scout-top", "2",
                "--out-dir", out, "--via", via, "--compare-full", "--yes"]
        if via == "library":
            argv += ["--library", lib]
        a = parse(argv)
        a.diann_cmd = me
        assert run(a) == 0
        exp = open(os.path.join(out, "stage2", "expand_peptides.txt")).read().split()
        exp_prots = {proteins[i][0] for p in exp for i in prots[p]}
        assert exp_prots == {"A1", "A2", "D1"}, exp_prots  # B never seen; D seen only through a decoy
        assert set(exp) == {p for p in order if any(proteins[i][0] in exp_prots for i in prots[p])}
        cmd2 = open(os.path.join(out, "stage2", "fake.log")).read()
        assert "--mass-acc 11 --mass-acc-ms1 6 --window 7" in cmd2, cmd2
        assert "--report-decoys" in open(os.path.join(out, "stage1", "fake.log")).read()
        assert "--fasta-search" not in cmd2.splitlines()[-1]  # the search step only searches
        if via == "library":
            assert "--fasta-filter" not in cmd2
            rows = list(csv.DictReader(open(os.path.join(out, "stage2", "expand.tsv")), delimiter="\t"))
            assert len(rows) == 3 * len(exp) and [r["Product.Mz"] for r in rows[:3]] == ["100", "101", "102"]
        else:
            assert "--fasta-filter" in cmd2
        fin = list(csv.DictReader(open(os.path.join(out, "report.tsv")), delimiter="\t"))
        assert fin and all("Scout.Q.Value" in r for r in fin)
        summ = open(os.path.join(out, "summary.md")).read()
        assert "1 only by a decoy" in summ and "Speed-up" in summ, summ
    # parquet library filtering keeps the schema (only when pyarrow is installed)
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError:
        print("pyarrow not installed: .parquet library filtering not tested")
    else:
        t = pa.table({"Stripped.Sequence": pa.array(["AAK", "AAK", "CCK", "DDK"]),
                      "Product.Mz": pa.array([1.0, 2.0, 3.0, 4.0], pa.float32()),
                      "Precursor.Charge": pa.array([2, 2, 2, 3], pa.int64())})
        src, dst = os.path.join(d, "l.parquet"), os.path.join(d, "f.parquet")
        pq.write_table(t, src)
        assert filter_library(src, dst, {"AAK", "DDK"}) == 3
        u = pq.read_table(dst)
        assert u.schema == t.schema and u["Product.Mz"].to_pylist() == [1.0, 2.0, 4.0]
    print("self-test passed")
    return 0


# ------------------------------------------------------------------ command line
def parse(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--run", action="append", default=[], help="raw file for DIA-NN (.raw, .d, .mzML, .dia; repeat)")
    ap.add_argument("--out-dir", default="diann_scout")
    ap.add_argument("--scout-top", type=int, default=3, help="peptides per protein in the scout (default 3)")
    ap.add_argument("--scout-by", choices=["gene", "protein"], default="gene",
                    help="unit the top N is taken per, and that is expanded: gene (default; isoforms and fragments "
                         "of a gene together, as DIA-NN's proteotypicity) or protein (each FASTA entry, as fastdia)")
    ap.add_argument("--no-prefer-reviewed", dest="prefer_reviewed", action="store_false",
                    help="do not rank peptides of reviewed (Swiss-Prot) entries first when the FASTA mixes "
                         "reviewed and unreviewed (TrEMBL) entries")
    ap.add_argument("--scout-q", type=float, default=0.05, help="scout gate: precursor q-value (default 0.05)")
    ap.add_argument("--fdr", type=float, default=0.01, help="final precursor q-value for stage 2 (default 0.01)")
    ap.add_argument("--via", choices=["fasta-filter", "library"], default="fasta-filter",
                    help="how DIA-NN is restricted to the peptide subset (see above)")
    ap.add_argument("--scores", help="peptide<TAB>score file to rank peptides instead of the built-in heuristic")
    ap.add_argument("--no-reuse-calibration", dest="reuse_calibration", action="store_false",
                    help="let stage 2 optimise mass accuracies and scan window again")
    ap.add_argument("--compare-full", action="store_true", help="also run a normal full DIA-NN search and compare")
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--verbose", type=int, default=1, help="DIA-NN --verbose level (default 1)")
    ap.add_argument("--diann-extra", default="", help="extra DIA-NN options for every search, quoted")
    ap.add_argument("--expand-extra", default="", help="extra DIA-NN options for stage 2 and the full search only, "
                                                       "e.g. '--reanalyse' for MBR")
    ap.add_argument("--dry-run", action="store_true", help="print the stage-1 command and peptide list, run nothing")
    ap.add_argument("--scout-engine", choices=["diann", "fastdia"], default="diann",
                    help="who searches stage 1: diann (default) or fastdia (hybrid: fastdia scouts the same peptides "
                         "in its own library with its predicted decoys, DIA-NN expands; needs --via library)")
    ap.add_argument("--fastdia", default=os.environ.get("FASTDIA", "fastdia"),
                    help="fastdia executable for --scout-engine fastdia (default $FASTDIA or fastdia on PATH)")
    ap.add_argument("--fdlib", help="fastdia library for --scout-engine fastdia (default: the .fdlib of this FASTA and "
                                    "settings in the library folder, made by tools/diann_library.py)")
    ap.add_argument("--fastdia-extra", default="", help="extra fastdia search options for the hybrid scout, quoted")
    dl.add_library_args(ap)
    dl.add_settings_args(ap)
    a = ap.parse_args(argv)
    if not a.run:
        ap.error("give at least one --run")
    if a.scout_top < 1:
        ap.error("--scout-top must be >= 1")
    if a.scout_engine == "fastdia" and a.via != "library":
        ap.error("--scout-engine fastdia needs --via library (both programs search the same predicted library)")
    if not a.diann and not a.dry_run:
        ap.error("--diann (path to the DIA-NN executable) is needed")
    return a


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--fake-diann":
        return fake_diann(sys.argv[2:])
    if len(sys.argv) > 1 and sys.argv[1] == "--self-test":
        return self_test()
    return run(parse())


if __name__ == "__main__":
    sys.exit(main())
