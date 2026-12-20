#!/usr/bin/env python3
"""Add the training runs' QC metrics to a QC model, so fastdia qc reports z-scores and flags.

    python tools/qc/add_reference.py --model hela_qc.fdqc --qc-json good_runs/*.qc.json \
        [--metrics precursors protein_groups ...] [--set entrapment="real FDR 0.6% at 1%, Arabidopsis, 3 runs"]

For each metric: median and MAD over the given runs (pick runs you consider good), with a floor on the MAD
(FLOOR below) so near-identical reference runs do not flag tiny differences. fastdia qc then reports
z = (value - median) / (1.4826 MAD) and flags |z| > 3. --set adds or replaces an info line, e.g. the
entrapment result that docs/goals.md R7a requires before the model's q-values are trusted.
"""
import argparse
import glob
import json
import statistics
import sys

# Smallest spread used for a metric, so a z-score does not explode when the reference runs happen to agree
# almost exactly (e.g. the same mass offset in every run): absolute floors where a unit is natural, else 5%
# of the median.
FLOOR = {"ms2_ppm_median": 0.5, "ms2_ppm_mad": 0.2, "ms1_ppm_median": 0.5, "rt_abs_err_median_min": 0.02,
         "rt_at_lib_50_min": 0.2, "fwhm_median_s": 0.3, "quantity_log10_median": 0.05, "ms1_tic_log10": 0.05,
         "ms2_tic_log10": 0.05}

DEFAULT = ["precursors", "peptides", "protein_groups", "genes", "panel_fraction", "ms2_ppm_median", "ms2_ppm_mad",
           "ms1_ppm_median", "rt_abs_err_median_min", "rt_at_lib_50_min", "fwhm_median_s", "quantity_log10_median",
           "ms1_tic_log10", "ms2_tic_log10"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", required=True)
    ap.add_argument("--qc-json", nargs="*", default=[], help="QC reports of reference runs (globs ok)")
    ap.add_argument("--metrics", nargs="+", default=DEFAULT)
    ap.add_argument("--set", nargs="*", default=[], help="key=value info lines to add or replace")
    ap.add_argument("--out", default=None, help="output model (default: overwrite --model)")
    a = ap.parse_args()
    lines = open(a.model).read().splitlines()
    if not lines or not lines[0].startswith("fastdia-qc-model"):
        sys.exit(f"error: {a.model} is not a fastdia QC model")
    # drop an old reference block and the final 'end'
    if "end" in lines:
        lines = lines[:lines.index("end")]
    old_ref = []
    if any(ln.startswith("reference ") for ln in lines):
        cut = next(i for i, ln in enumerate(lines) if ln.startswith("reference "))
        lines, old_ref = lines[:cut], lines[cut:]
    for kv in a.set:
        key = kv.split("=", 1)[0]
        lines = [ln for ln in lines if not ln.startswith(f"info {key}=")]
        lines.insert(1, f"info {kv}")
    paths = sorted({p for pat in a.qc_json for p in (glob.glob(pat) or [pat])})
    ref = []
    if paths:
        reports = [json.load(open(p))["metrics"] for p in paths]
        for m in a.metrics:
            vals = [r[m] for r in reports if r.get(m) is not None]
            if len(vals) < 3:
                print(f"  {m}: fewer than 3 runs with a value, skipped")
                continue
            med = statistics.median(vals)
            mad = statistics.median(abs(v - med) for v in vals)
            mad = max(mad, FLOOR.get(m, 0.05 * abs(med)) / 1.4826)
            ref.append(f"{m} {med:.9g} {mad:.9g}")
        lines.append(f"reference {len(ref)}")
        lines += ref
    else:
        lines += old_ref  # no new runs: keep the reference the model had
    lines.append("end")
    out = a.out or a.model
    with open(out, "w") as o:
        o.write("\n".join(lines) + "\n")
    print(f"{len(ref)} reference metrics from {len(paths)} runs, {len(a.set)} info lines set -> {out}")


if __name__ == "__main__":
    main()
