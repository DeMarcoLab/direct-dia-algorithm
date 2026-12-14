#!/usr/bin/env python3
"""Run fastdia and DIA-NN on the same FASTA + runs and compare their outputs.

Examples
  # run both tools, then compare
  python3 tools/compare_with_diann.py --fasta human.fasta --run a.mzML --run b.mzML \
      --diann /path/to/diann --fastdia build/fastdia --out-dir cmp --threads 16

  # compare reports you already have (no tool is run)
  python3 tools/compare_with_diann.py --fastdia-report cmp/fastdia/report.tsv \
      --diann-report cmp/diann/report.parquet --out-dir cmp

Outputs in --out-dir:
  summary.md      human-readable comparison
  summary.tsv     one row per run
  precursors.tsv  every precursor found by either tool, with q-value, RT and quantity from both

Needs Python >= 3.8 only. Reading a DIA-NN 2.x .parquet report also needs pandas + pyarrow
(pip install pandas pyarrow); a .tsv report needs nothing extra.
"""
import argparse
import csv
import math
import os
import shlex
import subprocess
import sys
import time
from collections import defaultdict

Q = 0.01  # precursor q-value cut-off used for every comparison


# ------------------------------------------------------------------ running the tools
def same_settings_args(a):
    """Search settings shared by both tools (keep these in sync with fastdia's defaults)."""
    return dict(missed_cleavages=a.missed_cleavages, min_length=a.min_length, max_length=a.max_length,
                min_charge=a.min_charge, max_charge=a.max_charge, min_mz=a.min_mz, max_mz=a.max_mz,
                var_mods=a.var_mods)


def fastdia_cmd(a, out_report):
    s = same_settings_args(a)
    cmd = [a.fastdia, "search", "--fasta", a.fasta, "--out", out_report, "--fdr", str(Q),
           "--missed-cleavages", str(s["missed_cleavages"]), "--min-length", str(s["min_length"]),
           "--max-length", str(s["max_length"]), "--min-charge", str(s["min_charge"]),
           "--max-charge", str(s["max_charge"]), "--min-mz", str(s["min_mz"]), "--max-mz", str(s["max_mz"]),
           "--var-mods", str(s["var_mods"])]
    for r in a.run:
        cmd += ["--run", r]
    if a.threads:
        cmd += ["--threads", str(a.threads)]
    if a.scout_top:
        cmd += ["--scout-top", str(a.scout_top)]
    return cmd


def diann_cmd(a, out_report, out_dir):
    """DIA-NN library-free search with settings matched to fastdia.

    fastdia: trypsin without cleavage before P, fixed carbamidomethyl C, variable Met oxidation,
    no N-terminal Met excision, no MBR. DIA-NN's own decoys and FDR are used as they are.
    """
    s = same_settings_args(a)
    cmd = [a.diann, "--fasta", a.fasta, "--fasta-search", "--predictor", "--gen-spec-lib",
           "--out", out_report, "--out-lib", os.path.join(out_dir, "predicted_lib.parquet"),
           "--qvalue", str(Q), "--cut", "K*,R*,!*P",
           "--missed-cleavages", str(s["missed_cleavages"]),
           "--min-pep-len", str(s["min_length"]), "--max-pep-len", str(s["max_length"]),
           "--min-pr-charge", str(s["min_charge"]), "--max-pr-charge", str(s["max_charge"]),
           "--min-pr-mz", str(s["min_mz"]), "--max-pr-mz", str(s["max_mz"]),
           "--fixed-mod", "UniMod:4,57.021464,C",
           "--var-mods", str(s["var_mods"]), "--verbose", "1", "--temp", out_dir]
    if s["var_mods"] > 0:
        cmd += ["--var-mod", "UniMod:35,15.994915,M"]
    runs = a.diann_run or a.run  # e.g. give DIA-NN the original .raw files
    for r in runs:
        cmd += ["--f", r]
    if a.threads:
        cmd += ["--threads", str(a.threads)]
    if a.diann_extra:
        cmd += shlex.split(a.diann_extra)
    return cmd


def run_timed(cmd, log_path):
    print("$ " + " ".join(shlex.quote(c) for c in cmd), file=sys.stderr)
    t0 = time.perf_counter()
    with open(log_path, "w") as log:
        p = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    dt = time.perf_counter() - t0
    if p.returncode != 0:
        sys.exit(f"command failed ({p.returncode}), see {log_path}")
    return dt


# ------------------------------------------------------------------ reading reports
def norm_run(name):
    base = os.path.basename(str(name).replace("\\", "/"))
    for ext in (".mzML", ".mzml", ".raw", ".RAW", ".dia", ".d", ".wiff"):
        if base.endswith(ext):
            base = base[: -len(ext)]
    return base


def to_float(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def read_fastdia(path):
    """-> {run: {precursor_id: dict(q, rt, quantity, stripped, proteins)}} (targets only)."""
    out = defaultdict(dict)
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("decoy", "0") == "1":
                continue
            q = to_float(r["qvalue"])
            if q is None or q > Q:
                continue
            out[norm_run(r["run"])][r["precursor_id"]] = dict(
                q=q, rt=to_float(r["rt_obs"]), quantity=to_float(r["quantity"]),
                stripped=r["stripped_sequence"], proteins=r["proteins"])
    return out


def read_diann(path):
    cols = ["Run", "Precursor.Id", "Stripped.Sequence", "Protein.Ids", "Q.Value", "RT", "Precursor.Quantity"]
    if path.endswith(".parquet"):
        try:
            import pandas as pd
        except ImportError:
            sys.exit("reading a .parquet report needs pandas and pyarrow: pip install pandas pyarrow")
        df = pd.read_parquet(path)
        if "Decoy" in df.columns:
            df = df[df["Decoy"] == 0]
        rows = df[cols].to_dict("records")
    else:
        with open(path, newline="") as f:
            rows = [r for r in csv.DictReader(f, delimiter="\t") if str(r.get("Decoy", "0")) in ("0", "0.0", "")]
    out = defaultdict(dict)
    for r in rows:
        q = to_float(r["Q.Value"])
        if q is None or q > Q:
            continue
        out[norm_run(r["Run"])][str(r["Precursor.Id"])] = dict(
            q=q, rt=to_float(r["RT"]), quantity=to_float(r["Precursor.Quantity"]),
            stripped=str(r["Stripped.Sequence"]), proteins=str(r["Protein.Ids"]))
    return out


# ------------------------------------------------------------------ statistics
def pearson(x, y):
    n = len(x)
    if n < 3:
        return None
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else None


def ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2.0
        i = j + 1
    return r


def spearman(x, y):
    return pearson(ranks(x), ranks(y)) if len(x) >= 3 else None


def median(v):
    v = sorted(v)
    n = len(v)
    return None if n == 0 else (v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2]))


def proteotypic_proteins(d):
    return {p["proteins"] for p in d.values() if p["proteins"] and ";" not in p["proteins"]}


def compare_run(fd, dn):
    a, b = set(fd), set(dn)
    both = a & b
    pa, pb = {fd[k]["stripped"] for k in a}, {dn[k]["stripped"] for k in b}
    ga, gb = proteotypic_proteins(fd), proteotypic_proteins(dn)
    rt_pairs = [(fd[k]["rt"], dn[k]["rt"]) for k in both if fd[k]["rt"] is not None and dn[k]["rt"] is not None]
    q_pairs = [(math.log2(fd[k]["quantity"]), math.log2(dn[k]["quantity"])) for k in both
               if (fd[k]["quantity"] or 0) > 0 and (dn[k]["quantity"] or 0) > 0]
    fmt = lambda v: None if v is None else round(v, 4)
    return dict(
        precursors_fastdia=len(a), precursors_diann=len(b), precursors_both=len(both),
        precursors_only_fastdia=len(a - b), precursors_only_diann=len(b - a),
        jaccard=fmt(len(both) / len(a | b)) if a | b else None,
        diann_recovered_by_fastdia=fmt(len(both) / len(b)) if b else None,
        peptides_fastdia=len(pa), peptides_diann=len(pb), peptides_both=len(pa & pb),
        proteins_fastdia=len(ga), proteins_diann=len(gb), proteins_both=len(ga & gb),
        rt_median_abs_diff_min=fmt(median([abs(x - y) for x, y in rt_pairs])),
        rt_pearson=fmt(pearson([x for x, _ in rt_pairs], [y for _, y in rt_pairs])),
        quant_spearman=fmt(spearman([x for x, _ in q_pairs], [y for _, y in q_pairs])),
    )


# ------------------------------------------------------------------ output
def write_outputs(out_dir, fd, dn, times, settings):
    os.makedirs(out_dir, exist_ok=True)
    runs = sorted(set(fd) | set(dn))
    rows = []
    for run in runs:
        row = dict(run=run, **compare_run(fd.get(run, {}), dn.get(run, {})))
        rows.append(row)
    with open(os.path.join(out_dir, "summary.tsv"), "w", newline="") as f:
        if rows:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    with open(os.path.join(out_dir, "precursors.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["run", "precursor_id", "found_by", "q_fastdia", "q_diann", "rt_fastdia", "rt_diann",
                    "quantity_fastdia", "quantity_diann"])
        for run in runs:
            a, b = fd.get(run, {}), dn.get(run, {})
            for k in sorted(set(a) | set(b)):
                x, y = a.get(k, {}), b.get(k, {})
                found = "both" if x and y else ("fastdia" if x else "diann")
                w.writerow([run, k, found, x.get("q", ""), y.get("q", ""), x.get("rt", ""), y.get("rt", ""),
                            x.get("quantity", ""), y.get("quantity", "")])
    lines = ["# fastdia vs DIA-NN", "", f"Precursor q-value <= {Q} in both tools (each tool's own FDR estimate).", ""]
    if settings:
        lines += ["Settings: " + ", ".join(f"{k}={v}" for k, v in settings.items()), ""]
    if times:
        lines += ["| tool | wall time (s) |", "|---|---|"]
        lines += [f"| {k} | {v:.1f} |" for k, v in times.items()]
        if "fastdia" in times and "DIA-NN" in times and times["fastdia"] > 0:
            lines += ["", f"DIA-NN / fastdia time ratio: {times['DIA-NN'] / times['fastdia']:.2f}"]
        lines += [""]
    if rows:
        keys = [k for k in rows[0] if k != "run"]
        lines += ["| metric | " + " | ".join(r["run"] for r in rows) + " |",
                  "|---|" + "---|" * len(rows)]
        lines += [f"| {k} | " + " | ".join("" if r[k] is None else str(r[k]) for r in rows) + " |" for k in keys]
    lines += ["", "Notes:",
              "- Precursors are matched on DIA-NN's Precursor.Id convention (modified sequence + charge).",
              "- Proteins = proteotypic protein IDs only (no protein inference in fastdia yet).",
              "- Each tool estimates its own FDR; the overlap is the best available check without ground truth.",
              ""]
    with open(os.path.join(out_dir, "summary.md"), "w") as f:
        f.write("\n".join(lines))
    print("\n".join(lines))


# ------------------------------------------------------------------ self-test
def self_test():
    import tempfile
    d = tempfile.mkdtemp()
    fdp, dnp = os.path.join(d, "fd.tsv"), os.path.join(d, "dn.tsv")
    with open(fdp, "w") as f:
        f.write("run\tmodified_sequence\tstripped_sequence\tcharge\tprecursor_id\tmz\tdecoy\tproteins\trt_pred_norm\t"
                "rt_obs\tscore\tqvalue\tquantity\n")
        f.write("r1\tAAAK\tAAAK\t2\tAAAK2\t1\t0\tP1\t0.1\t10.0\t5\t0.001\t100\n")
        f.write("r1\tC(UniMod:4)CK\tCCK\t2\tC(UniMod:4)CK2\t1\t0\tP2\t0.1\t11.0\t5\t0.002\t200\n")
        f.write("r1\tDDDK\tDDDK\t2\tDDDK2\t1\t1\tP3\t0.1\t12.0\t5\t0.002\t300\n")  # decoy, ignored
    with open(dnp, "w") as f:
        f.write("Run\tPrecursor.Id\tStripped.Sequence\tProtein.Ids\tQ.Value\tRT\tPrecursor.Quantity\n")
        f.write("/x/r1.mzML\tAAAK2\tAAAK\tP1\t0.001\t10.1\t150\n")
        f.write("/x/r1.mzML\tEEEK2\tEEEK\tP4\t0.005\t13.0\t50\n")
        f.write("/x/r1.mzML\tFFFK2\tFFFK\tP5\t0.2\t14.0\t50\n")  # above q cut-off
    fd, dn = read_fastdia(fdp), read_diann(dnp)
    c = compare_run(fd["r1"], dn["r1"])
    assert c["precursors_fastdia"] == 2 and c["precursors_diann"] == 2 and c["precursors_both"] == 1, c
    assert abs(c["rt_median_abs_diff_min"] - 0.1) < 1e-9, c
    write_outputs(os.path.join(d, "out"), fd, dn, {"fastdia": 1.0, "DIA-NN": 2.0}, {})
    assert os.path.exists(os.path.join(d, "out", "summary.md"))
    print("self-test passed")


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta")
    ap.add_argument("--run", action="append", default=[], help="mzML run (repeat for several)")
    ap.add_argument("--diann-run", action="append", default=[],
                    help="give DIA-NN these files instead of --run (e.g. the original .raw files)")
    ap.add_argument("--fastdia", default="build/fastdia", help="fastdia executable")
    ap.add_argument("--diann", help="DIA-NN executable (diann, diann-linux or DiaNN.exe)")
    ap.add_argument("--fastdia-report", help="use this fastdia report instead of running fastdia")
    ap.add_argument("--diann-report", help="use this DIA-NN report (.parquet or .tsv) instead of running DIA-NN")
    ap.add_argument("--out-dir", default="comparison")
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--scout-top", type=int, default=0, help="run fastdia in scout-then-expand mode")
    ap.add_argument("--diann-extra", default="", help="extra DIA-NN options, quoted")
    ap.add_argument("--missed-cleavages", type=int, default=1)
    ap.add_argument("--min-length", type=int, default=7)
    ap.add_argument("--max-length", type=int, default=30)
    ap.add_argument("--min-charge", type=int, default=2)
    ap.add_argument("--max-charge", type=int, default=3)
    ap.add_argument("--min-mz", type=float, default=400)
    ap.add_argument("--max-mz", type=float, default=1200)
    ap.add_argument("--var-mods", type=int, default=1)
    ap.add_argument("--self-test", action="store_true", help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.self_test:
        return self_test()

    os.makedirs(a.out_dir, exist_ok=True)
    times = {}
    fd_report, dn_report = a.fastdia_report, a.diann_report
    if not fd_report or not dn_report:
        if not a.fasta or not a.run:
            ap.error("--fasta and --run are needed unless both reports are given")
    if not fd_report:
        d = os.path.join(a.out_dir, "fastdia")
        os.makedirs(d, exist_ok=True)
        fd_report = os.path.join(d, "report.tsv")
        times["fastdia"] = run_timed(fastdia_cmd(a, fd_report), os.path.join(d, "fastdia.log"))
    if not dn_report:
        if not a.diann:
            ap.error("--diann (path to the DIA-NN executable) is needed unless --diann-report is given")
        d = os.path.join(a.out_dir, "diann")
        os.makedirs(d, exist_ok=True)
        dn_report = os.path.join(d, "report.parquet")
        times["DIA-NN"] = run_timed(diann_cmd(a, dn_report, d), os.path.join(d, "diann.log"))
        if not os.path.exists(dn_report) and os.path.exists(dn_report[:-8] + ".tsv"):
            dn_report = dn_report[:-8] + ".tsv"  # DIA-NN 1.x
    write_outputs(a.out_dir, read_fastdia(fd_report), read_diann(dn_report), times,
                  same_settings_args(a) if a.fasta else {})


if __name__ == "__main__":
    main()
