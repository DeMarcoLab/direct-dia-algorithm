"""Plot data for the browser interface (tools/gui.py): reads fastdia reports, DIA-NN comparisons and QC reports and
returns small JSON summaries that the page draws. Python standard library only (docs/goals.md R3).

Every plot is a dict: {"id", "title", "note", "kind": bars|lines|scatter|stacked|zbars, "x", "y", ...data}.
"""
import csv
import glob
import json
import math
import os
import random
import re
import statistics

csv.field_size_limit(1 << 30)
MAX_POINTS = 2500  # per scatter, sampled
ENTRAP_PREFIX = "ENTRAP_"


def _f(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def _q(r):
    v = _f(r.get("qvalue"))
    return 1.0 if v is None else v


def _hist(values, lo=None, hi=None, bins=40):
    values = [v for v in values if v is not None]
    if not values:
        return []
    lo = min(values) if lo is None else lo
    hi = max(values) if hi is None else hi
    if hi <= lo:
        hi = lo + 1
    w = (hi - lo) / bins
    counts = [0] * bins
    for v in values:
        if lo <= v <= hi:
            counts[min(bins - 1, int((v - lo) / w))] += 1
    return [[round(lo + (i + 0.5) * w, 6), c] for i, c in enumerate(counts)]


def _sample(points, n=MAX_POINTS, seed=1):
    if len(points) <= n:
        return points
    return random.Random(seed).sample(points, n)


def _pearson(xs, ys):
    if len(xs) < 3:
        return None
    try:
        return statistics.correlation(xs, ys)
    except (statistics.StatisticsError, ValueError):
        return None


def missed_cleavages(seq):
    return sum(1 for i, c in enumerate(seq[:-1]) if c in "KR" and seq[i + 1] != "P")


def series_by_run(per_run, max_series=8):
    """One series per run; past max_series, the runs are pooled into one, so colours stay distinguishable."""
    if len(per_run) <= max_series:
        return per_run
    pooled = []
    for v in per_run.values():
        pooled += v
    return {f"all {len(per_run)} runs": pooled}


def run_table(path, rows, runs, fdr):
    """Statistics for each run, one row per run (plus QC metrics when <run>.qc.json sits next to the report)."""
    cols = ["run", "precursors", "peptides", "protein groups", "genes", "median log10 quantity", "RT range (min)",
            "charge 2 / 3 (%)", "mean length", "missed cleavage (%)", "median score"]
    qc_cols = [("ms2_ppm_median", "MS2 ppm"), ("ms1_ppm_median", "MS1 ppm"), ("fwhm_median_s", "peak width (s)"),
               ("cycle_time_s", "cycle time (s)"), ("ms2_tic_log10", "MS2 signal (log10)")]
    folder = os.path.dirname(os.path.abspath(path))
    qcs = {}
    for run in runs:
        p = os.path.join(folder, run + ".qc.json")
        if os.path.isfile(p):
            try:
                with open(p, encoding="utf-8") as f:
                    qcs[run] = json.load(f).get("metrics", {})
            except (OSError, ValueError):
                pass
    if qcs:
        cols += [c for _, c in qc_cols]
    out = []
    by = {run: [] for run in runs}
    for r in rows:
        if r.get("decoy", "0") != "1" and _q(r) <= fdr:
            by[r["run"]].append(r)
    for run in runs:
        x = by[run]
        n = len(x) or 1
        lq = [math.log10(q) for r in x for q in [_f(r["quantity"])] if q and q > 0]
        rt = [v for r in x for v in [_f(r.get("rt_obs"))] if v is not None]
        sc = [v for r in x for v in [_f(r.get("score"))] if v is not None]
        row = [run, len({r["precursor_id"] for r in x}), len({r["stripped_sequence"] for r in x}),
               len({r["protein_group"] for r in x if (_f(r.get("pg_qvalue")) or 0) <= 0.01}) if "protein_group" in rows[0] else None,
               len({r["genes"] for r in x if r.get("genes") and (_f(r.get("gg_qvalue")) or 0) <= 0.01}) if "genes" in rows[0] else None,
               round(statistics.median(lq), 2) if lq else None,
               f"{min(rt):.1f} - {max(rt):.1f}" if rt else None,
               f"{100 * sum(r['charge'] == '2' for r in x) / n:.0f} / {100 * sum(r['charge'] == '3' for r in x) / n:.0f}",
               round(sum(len(r["stripped_sequence"]) for r in x) / n, 1),
               round(100 * sum(missed_cleavages(r["stripped_sequence"]) > 0 for r in x) / n, 1),
               round(statistics.median(sc), 2) if sc else None]
        if qcs:
            m = qcs.get(run, {})
            row += [round(m[k], 3) if isinstance(m.get(k), (int, float)) else None for k, _ in qc_cols]
        out.append(row)
    return {"columns": cols, "rows": out}


def report_plots(path, fdr=0.01, entrap_ratio=1.0, only_run=None):
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows:
        return [], {"rows": 0}
    all_runs = list(dict.fromkeys(r["run"] for r in rows))
    table = run_table(path, rows, all_runs, fdr)
    if only_run:
        rows = [r for r in rows if r["run"] == only_run]
        if not rows:
            raise ValueError(f"run {only_run} is not in this report")
    runs = list(dict.fromkeys(r["run"] for r in rows))
    tgt = [r for r in rows if r.get("decoy", "0") != "1"]
    dec = [r for r in rows if r.get("decoy", "0") == "1"]
    ok = [r for r in tgt if _q(r) <= fdr]
    plots = []

    def count(key, cond=lambda r: True):
        return [[run, len({r[key] for r in ok if r["run"] == run and cond(r)})] for run in runs]
    for key, title, cond in (
            ("precursor_id", "Precursors", lambda r: True),
            ("stripped_sequence", "Peptides", lambda r: True),
            ("protein_group", "Protein groups", lambda r: (_f(r.get("pg_qvalue")) or 0) <= 0.01),
            ("genes", "Genes", lambda r: (_f(r.get("gg_qvalue")) or 0) <= 0.01 and r.get("genes"))):
        if key in rows[0]:
            plots.append({"id": "n_" + key, "title": f"{title} per run", "kind": "bars", "x": "run", "y": title.lower(),
                          "data": count(key, cond), "group": "Identifications",
                          "note": f"at {100 * fdr:g} % FDR" + ("; protein-level q 1 %" if key in ("protein_group", "genes")
                                                                else "")})
    # IDs as the q-value cut-off grows
    qmax = max((_f(r["qvalue"]) or 0) for r in tgt) if tgt else fdr
    grid = [qmax * i / 40 for i in range(1, 41)]
    qs = series_by_run({run: sorted(_f(r["qvalue"]) or 0 for r in tgt if r["run"] == run) for run in runs})
    import bisect
    plots.append({"id": "ids_vs_q", "title": "Precursors vs q-value cut-off", "kind": "lines", "x": "q-value cut-off",
                  "y": "precursors", "group": "Identifications",
                  "series": [{"name": k, "points": [[round(g, 6), bisect.bisect_right(v, g)] for g in grid]}
                             for k, v in qs.items()],
                  "note": "how many precursors the report keeps at each cut-off (the report itself stops at its --fdr)"})
    # entrapment curve
    if any(ENTRAP_PREFIX in r.get("proteins", "") for r in tgt):
        def is_e(p):
            accs = [a for a in p.replace(",", ";").split(";") if a]
            return bool(accs) and all(a.startswith(ENTRAP_PREFIX) or a.split("|")[-1].startswith(ENTRAP_PREFIX)
                                      for a in accs)
        pts = sorted(((_f(r["qvalue"]) or 0), is_e(r["proteins"])) for r in tgt)
        line, n_t, n_e, j = [], 0, 0, 0
        for g in grid:
            while j < len(pts) and pts[j][0] <= g:
                n_e += pts[j][1]
                n_t += not pts[j][1]
                j += 1
            if n_t + n_e:
                line.append([round(g, 6), round(n_e * (1 + 1 / entrap_ratio) / (n_t + n_e), 6)])
        plots.append({"id": "entrapment", "title": "Real error rate (entrapment) vs reported q-value",
                      "kind": "lines", "x": "reported q-value", "y": "estimated real FDR", "group": "Error rate",
                      "series": [{"name": "estimated real FDR", "points": line}], "diagonal": True,
                      "note": f"combined method, r = {entrap_ratio:g}; below the dashed line = the reported FDR holds"})
    # scores
    if dec:
        plots.append({"id": "scores", "title": "Score: targets and decoys", "kind": "lines", "x": "score",
                      "y": "precursors", "group": "Error rate",
                      "series": [{"name": "targets", "points": _hist([_f(r["score"]) for r in tgt])},
                                 {"name": "decoys", "points": _hist([_f(r["score"]) for r in dec])}],
                      "note": "decoys should sit on the left, well apart from most targets"})
    # retention time
    if "rt_pred_norm" in rows[0]:
        sc = []
        for run in runs[:3]:
            pts = [[_f(r["rt_pred_norm"]), _f(r["rt_obs"])] for r in ok if r["run"] == run]
            sc.append({"name": run, "points": _sample([p for p in pts if None not in p])})
        plots.append({"id": "rt", "title": "Retention time: library vs observed", "kind": "scatter",
                      "x": "library RT (normalised)", "y": "observed RT (min)", "series": sc, "group": "Chromatography",
                      "note": "should form one smooth curve" + (f"; first 3 of {len(runs)} runs" if len(runs) > 3 else "")})
        rt_obs = series_by_run({run: [_f(r["rt_obs"]) for r in ok if r["run"] == run] for run in runs})
        plots.append({"id": "rt_hist", "title": "When peptides elute", "kind": "lines", "x": "observed RT (min)",
                      "y": "precursors", "group": "Chromatography",
                      "series": [{"name": k, "points": _hist(v)} for k, v in rt_obs.items()]})
    # quantities
    lq = {run: [math.log10(q) for r in ok if r["run"] == run for q in [_f(r["quantity"])] if q and q > 0]
          for run in runs}
    allq = [v for x in lq.values() for v in x]
    if allq:
        lo, hi = min(allq), max(allq)
        plots.append({"id": "quant", "title": "Precursor quantities", "kind": "lines", "x": "log10 quantity",
                      "y": "precursors", "group": "Quantities",
                      "series": [{"name": k, "points": _hist(v, lo, hi)} for k, v in series_by_run(lq).items()]})
        plots.append({"id": "quant_median", "title": "Median quantity per run", "kind": "bars", "x": "run",
                      "y": "median log10 quantity", "group": "Quantities",
                      "data": [[run, round(statistics.median(v), 3) if v else 0] for run, v in lq.items()],
                      "note": "runs far from the others may need normalising or checking"})
    # precursor properties
    def cat_counts(fn):
        c = {}
        for r in ok:
            k = fn(r)
            c[k] = c.get(k, 0) + 1
        return [[k, c[k]] for k in sorted(c)]
    plots.append({"id": "charge", "title": "Charge states", "kind": "bars", "x": "charge", "y": "precursors",
                  "data": cat_counts(lambda r: int(r["charge"])), "group": "Peptides"})
    plots.append({"id": "length", "title": "Peptide length", "kind": "bars", "x": "amino acids", "y": "precursors",
                  "data": cat_counts(lambda r: len(r["stripped_sequence"])), "group": "Peptides"})
    plots.append({"id": "mc", "title": "Missed cleavages", "kind": "bars", "x": "missed cleavages", "y": "precursors",
                  "data": cat_counts(lambda r: missed_cleavages(r["stripped_sequence"])), "group": "Peptides"})
    plots.append({"id": "mz", "title": "Precursor m/z", "kind": "lines", "x": "m/z", "y": "precursors",
                  "series": [{"name": "all runs", "points": _hist([_f(r["mz"]) for r in ok])}], "group": "Peptides"})
    if "protein_group" in rows[0]:
        per = {}
        for r in ok:
            if (_f(r.get("pg_qvalue")) or 0) <= 0.01:
                per.setdefault((r["run"], r["protein_group"]), set()).add(r["stripped_sequence"])
        c = {}
        for v in per.values():
            k = min(len(v), 10)
            c[k] = c.get(k, 0) + 1
        plots.append({"id": "pep_per_prot", "title": "Peptides per protein group", "kind": "bars",
                      "x": "peptides (10 = 10 or more)", "y": "protein groups", "group": "Peptides",
                      "data": [[k, c[k]] for k in sorted(c)]})
    # across runs
    if len(runs) > 1:
        q = {}
        for r in ok:
            v = _f(r["quantity"])
            if v and v > 0:
                q.setdefault(r["precursor_id"], {})[r["run"]] = v
        comp = {}
        for v in q.values():
            comp[len(v)] = comp.get(len(v), 0) + 1
        plots.append({"id": "completeness", "title": "In how many runs each precursor is found", "kind": "bars",
                      "x": "runs", "y": "precursors", "group": "Across runs",
                      "data": [[k, comp.get(k, 0)] for k in range(1, len(runs) + 1)]})
        cvs = [100 * statistics.stdev(v.values()) / statistics.mean(v.values()) for v in q.values() if len(v) >= 2]
        if cvs:
            plots.append({"id": "cv", "title": "Quantity variation between runs (CV)", "kind": "lines", "x": "CV (%)",
                          "y": "precursors", "group": "Across runs",
                          "series": [{"name": "precursors in 2+ runs", "points": _hist(cvs, 0, 100, 50)}],
                          "note": f"median CV {statistics.median(cvs):.1f} %"})
        a, b = runs[0], runs[1]
        pts = [[math.log10(v[a]), math.log10(v[b])] for v in q.values() if a in v and b in v]
        r = _pearson([p[0] for p in pts], [p[1] for p in pts])
        plots.append({"id": "run_vs_run", "title": f"Quantity: {a} vs {b}", "kind": "scatter",
                      "x": f"log10 quantity, {a}", "y": f"log10 quantity, {b}", "diagonal": True, "group": "Across runs",
                      "series": [{"name": "shared precursors", "points": _sample(pts)}],
                      "note": (f"Pearson r = {r:.3f}, " if r is not None else "") + f"{len(pts)} shared precursors"})
        if len(runs) <= 30:
            m = []
            for x in runs:
                row = []
                for y in runs:
                    p = [(math.log10(v[x]), math.log10(v[y])) for v in q.values() if x in v and y in v]
                    c = _pearson([u for u, _ in p], [w for _, w in p]) if x != y else 1.0
                    row.append(round(c, 3) if c is not None else None)
                m.append(row)
            plots.append({"id": "corr", "title": "Quantity correlation between runs", "kind": "heatmap",
                          "labels": runs, "matrix": m, "group": "Across runs", "x": "run", "y": "run",
                          "note": "Pearson r of log10 quantities on shared precursors"})
    if only_run:  # one run: its QC report next to the report, when there is one
        p = os.path.join(os.path.dirname(os.path.abspath(path)), only_run + ".qc.json")
        if os.path.isfile(p):
            try:
                with open(p, encoding="utf-8") as f:
                    plots = qc_json_plots(json.load(f)) + plots
            except (OSError, ValueError):
                pass
    info = {"rows": len(rows), "runs": all_runs, "run": only_run, "precursors": len(ok), "fdr": fdr, "table": table}
    return plots, info


def compare_plots(path):
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    runs = list(dict.fromkeys(r["run"] for r in rows))
    cats = ["fastdia", "both", "diann"]
    data = [[run] + [sum(1 for r in rows if r["run"] == run and r["found_by"] == c) for c in cats] for run in runs]
    plots = [{"id": "overlap", "title": "Precursors found by each tool", "kind": "stacked", "x": "run",
              "y": "precursors", "categories": ["fastdia only", "both", "DIA-NN only"], "data": data,
              "group": "fastdia vs DIA-NN"}]
    both = [r for r in rows if r["found_by"] == "both"]
    pts = [[_f(r["rt_diann"]), _f(r["rt_fastdia"])] for r in both]
    plots.append({"id": "cmp_rt", "title": "Retention time: DIA-NN vs fastdia", "kind": "scatter", "diagonal": True,
                  "x": "DIA-NN RT (min)", "y": "fastdia RT (min)", "group": "fastdia vs DIA-NN",
                  "series": [{"name": "shared", "points": _sample([p for p in pts if None not in p])}]})
    pts = [[math.log10(a), math.log10(b)] for r in both for a, b in [(_f(r["quantity_diann"]),
                                                                     _f(r["quantity_fastdia"]))] if a and b and a > 0
           and b > 0]
    r = _pearson([p[0] for p in pts], [p[1] for p in pts])
    plots.append({"id": "cmp_q", "title": "Quantity: DIA-NN vs fastdia", "kind": "scatter",
                  "x": "log10 quantity, DIA-NN", "y": "log10 quantity, fastdia", "group": "fastdia vs DIA-NN",
                  "series": [{"name": "shared", "points": _sample(pts)}],
                  "note": f"Pearson r = {r:.3f}" if r is not None else ""})
    return plots, {"rows": len(rows), "runs": len(runs)}


KEY_METRICS = [("precursors", "Precursors"), ("protein_groups", "Protein groups"),
               ("ms2_ppm_median", "MS2 mass error (ppm)"), ("ms1_ppm_median", "MS1 mass error (ppm)"),
               ("fwhm_median_s", "Peak width (s)"), ("rt_abs_err_median_min", "RT error (min)"),
               ("rt_at_lib_50_min", "RT of mid-gradient peptides (min)"), ("ms2_tic_log10", "MS2 signal (log10)"),
               ("quantity_log10_median", "Median quantity (log10)"), ("cycle_time_s", "Cycle time (s)")]


def qc_json_plots(qc):
    """One QC report: how far each metric is from the training runs (z-score)."""
    ref = qc.get("reference") or {}
    data = [[k, round(v["z"], 2)] for k, v in ref.items() if v.get("z") is not None]
    if not data:
        return []
    return [{"id": "qc_z_" + qc.get("run", ""), "title": f"{qc.get('run', '')}: distance from the usual values",
             "kind": "zbars", "x": "metric", "y": "z-score", "data": data, "limit": 3, "group": "QC",
             "note": "0 = the median of the training runs; beyond ±3 is flagged"}]


def qc_history_plots(folder):
    files = glob.glob(os.path.join(folder, "**", "*.qc.json"), recursive=True)[:2000]
    items = []
    for p in files:
        try:
            with open(p, encoding="utf-8") as f:
                q = json.load(f)
            items.append((os.path.getmtime(p), q))
        except (OSError, ValueError):
            pass
    items.sort(key=lambda t: t[0])
    plots = []
    if not items:
        return plots, {"files": 0}
    names = [q.get("run", str(i)) for i, (_, q) in enumerate(items)]
    for key, title in KEY_METRICS:
        pts = [[i, q["metrics"].get(key)] for i, (_, q) in enumerate(items) if q.get("metrics", {}).get(key) is not None]
        if not pts:
            continue
        band = None
        ref = (items[-1][1].get("reference") or {}).get(key)
        if ref and ref.get("mad") is not None:
            s = 3 * 1.4826 * ref["mad"]
            band = [ref["median"] - s, ref["median"], ref["median"] + s]
        plots.append({"id": "hist_" + key, "title": title, "kind": "trend", "x": "QC run (oldest to newest)",
                      "y": title, "labels": names, "series": [{"name": title, "points": pts}], "band": band,
                      "group": "QC history",
                      "note": "shaded = usual range of the training runs (median ± 3 MAD)" if band else ""})
    status = {}
    for _, q in items:
        s = q.get("status", "?")
        status[s] = status.get(s, 0) + 1
    return plots, {"files": len(items), "status": status}


def plots_for(path, fdr=0.01, entrap_ratio=1.0, run=None):
    """Choose the plots for a file or folder: fastdia report, DIA-NN comparison folder/file, QC JSON or QC folder."""
    path = os.path.abspath(path)
    if os.path.isdir(path):
        cmp = os.path.join(path, "precursors.tsv")
        if os.path.isfile(cmp):
            return plots_for(cmp)
        plots, info = qc_history_plots(path)
        return {"kind": "qc history", "path": path, "plots": plots, "info": info}
    if path.lower().endswith(".json"):
        with open(path, encoding="utf-8") as f:
            q = json.load(f)
        hist, info = qc_history_plots(os.path.dirname(path))
        return {"kind": "qc", "path": path, "plots": qc_json_plots(q) + hist, "info": info}
    with open(path, newline="", encoding="utf-8") as f:
        header = f.readline().rstrip("\r\n").split("\t")
    if "found_by" in header:
        plots, info = compare_plots(path)
        return {"kind": "comparison", "path": path, "plots": plots, "info": info}
    if "precursor_id" in header and "qvalue" in header:
        plots, info = report_plots(path, fdr, entrap_ratio, run)
        return {"kind": "report", "path": path, "plots": plots, "info": info}
    raise ValueError("not a file the page can plot: give a fastdia report (.tsv), a DIA-NN comparison folder, "
                     "a QC report (.qc.json) or a folder of QC reports")


OUTPUT_RES = [re.compile(r"^report: (.+?) \("), re.compile(r"flags -> (.+?\.json) \("),
              re.compile(r"^report: (\S+)$")]


def outputs_in_log(lines, workdir):
    """Files a job wrote, as the log names them: fastdia reports and QC JSONs."""
    found = []
    for line in lines:
        for rx in OUTPUT_RES:
            m = rx.search(line.strip())
            if m:
                p = m.group(1)
                p = p if os.path.isabs(p) else os.path.join(workdir, p)
                if os.path.exists(p) and p not in found:
                    found.append(p)
    return found
