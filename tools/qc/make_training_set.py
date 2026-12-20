#!/usr/bin/env python3
"""Label fastdia's candidates of one QC run with the IDs of other tools, as training data for the QC model.

    fastdia qc --lib hela_panel.fdlib --run RUN.mzML --dump-features RUN.features.tsv     # no --model
    python tools/qc/make_training_set.py --features RUN.features.tsv \
        --labels diann/report.parquet spectronaut/report.tsv [--mode consensus] --out RUN.npz

Labels, per candidate peak group (docs/reports/proposal-pretrained-hela-model.md section 4):
  positive  a target precursor reported at q <= --q by the label reports (all of them with --mode consensus,
            at least one with --mode any), at the candidate closest to the reported RT, within --rt-tol min
  negative  every decoy candidate, and candidates of positive precursors more than 3 x --rt-tol away from the
            reported RT (wrong peaks)
  left out  all other target candidates (unknown: may be real but missed by the tools), entrapment precursors
Run matching: the report rows whose Run is --run-name (default: the features file name up to the first dot).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qc_common import DUMP_META, EXCLUDED_FEATURES, read_report, require, run_name  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features", required=True, help="fastdia qc --dump-features output for one run")
    ap.add_argument("--labels", nargs="+", required=True, help="DIA-NN / Spectronaut / fastdia reports")
    ap.add_argument("--mode", choices=["consensus", "any"], default="consensus")
    ap.add_argument("--q", type=float, default=0.01)
    ap.add_argument("--rt-tol", type=float, default=0.3, help="minutes between candidate apex and reported RT (0.3)")
    ap.add_argument("--run-name", default=None)
    ap.add_argument("--exclude", default=None, help="file with Precursor.Ids to leave out (e.g. entrapment peptides)")
    ap.add_argument("--out", required=True, help=".npz with X, y, feature names, precursor, run")
    a = ap.parse_args()
    np = require("numpy", "make_training_set.py")
    pd = require("pandas", "make_training_set.py")

    run = a.run_name or run_name(a.features).removesuffix("-features")
    d = pd.read_csv(a.features, sep="\t", low_memory=False)
    missing = [c for c in DUMP_META if c not in d.columns]
    if missing:
        sys.exit(f"error: {a.features} is not a fastdia feature dump (missing {missing})")
    allowed_path = a.features + ".qcfeatures.txt"  # written by fastdia qc next to the dump
    if os.path.exists(allowed_path):
        allowed = {ln.strip() for ln in open(allowed_path) if ln.strip()}
        feats = [c for c in d.columns if c in allowed]
    else:
        print(f"  warning: {allowed_path} not found (dump not made by fastdia qc?); using every feature but the excluded ones")
        feats = [c for c in d.columns if c not in DUMP_META and c not in EXCLUDED_FEATURES]

    rts = []
    for path in a.labels:
        r = read_report(path, a.q)
        if r["run"].nunique() > 1 or r["run"].iloc[0] != run:
            r = r[r["run"] == run]
        if r.empty:
            sys.exit(f"error: no rows for run '{run}' in {path} (use --run-name)")
        rts.append(r.set_index("precursor_id")["rt"].rename(os.path.basename(path)))
    lab = pd.concat(rts, axis=1, join="inner" if a.mode == "consensus" else "outer")
    label_rt = lab.median(axis=1, skipna=True)

    d = d[d["entrap"] == 0].copy()
    if a.exclude:
        drop = {ln.strip() for ln in open(a.exclude) if ln.strip()}
        d = d[~d["prec"].isin(drop) | (d["decoy"] == 1)].copy()  # decoys stay: they are the negatives
    d["label_rt"] = d["prec"].map(label_rt)
    d["dist"] = (d["apex_rt"] - d["label_rt"]).abs()
    y = np.full(len(d), -1, dtype=np.int8)
    y[d["decoy"].values == 1] = 0
    pos_prec = d["label_rt"].notna().values & (d["decoy"].values == 0)
    closest = d.loc[pos_prec].groupby("prec")["dist"].transform("min")
    is_pos = np.zeros(len(d), dtype=bool)
    is_pos[np.where(pos_prec)[0]] = (d.loc[pos_prec, "dist"].values == closest.values) & \
                                    (d.loc[pos_prec, "dist"].values <= a.rt_tol)
    y[is_pos] = 1
    y[pos_prec & (d["dist"].values > 3 * a.rt_tol)] = 0
    keep = y >= 0
    X = d.loc[keep, feats].to_numpy(dtype=np.float32)
    np.savez_compressed(a.out, X=X, y=y[keep], features=np.array(feats), prec=d.loc[keep, "prec"].to_numpy(dtype=str),
                        decoy=d.loc[keep, "decoy"].to_numpy(dtype=np.int8), run=np.array(run))
    n_lab = int(d.loc[pos_prec, "prec"].nunique())  # labelled precursors that are in the panel library
    n_found = int(is_pos.sum())
    print(f"{run}: {n_lab} labelled precursors ({a.mode} of {len(a.labels)} reports), {n_found} matched to a candidate "
          f"within {a.rt_tol} min; {int((y[keep] == 0).sum())} negatives; {len(feats)} features -> {a.out}")
    if n_found < 0.7 * n_lab:
        print("  warning: under 70% of the labelled precursors matched a candidate: check the panel library, "
              "--rt-tol and that the reports are for this run")


if __name__ == "__main__":
    main()
