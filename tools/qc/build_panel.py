#!/usr/bin/env python3
"""Build the HeLa QC panel: the precursors seen in most earlier QC runs, with their median empirical RT.

    python tools/qc/build_panel.py --reports diann/*.parquet [--min-frac 0.5] [--q 0.01] --out panel.tsv

Reports can be DIA-NN, Spectronaut or fastdia (one file with many runs, or one file per run). A precursor
enters the panel when it is reported at q <= --q in at least --min-frac of the runs. Its RT is the median of
the observed RT scaled to each run's range of reported RTs (so runs of different gradient lengths can be
pooled). DIA-NN's iRT column is not used by default: DIA-NN 2.x reports the library iRT there. Then:

    fastdia subset-lib --lib HUMAN.fdlib --keep panel.tsv --out-lib hela_panel.fdlib --label HeLa-QC
"""
import argparse
import glob
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qc_common import read_ids, read_report, require  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reports", nargs="+", required=True, help="report files or glob patterns")
    ap.add_argument("--q", type=float, default=0.01, help="precursor q-value cut-off (default 0.01)")
    ap.add_argument("--min-frac", type=float, default=0.5, help="share of runs a precursor must be seen in (default 0.5)")
    ap.add_argument("--rt", choices=["observed", "irt"], default="observed",
                    help="observed (default): each run's RT scaled to its range of reported RTs; irt: the report's iRT "
                         "column (DIA-NN 2.x writes the library iRT there, the same in every run, so it is not empirical)")
    ap.add_argument("--runs", nargs="*", default=None, help="only these runs (names without extension), e.g. the training runs")
    ap.add_argument("--entrap-ids", default=None,
                    help="entrapment precursors (tools/qc/entrapment_ids.py): a random sample is added to the panel, "
                         "with predicted RT, so test runs can be checked for their real FDR (docs/goals.md R12)")
    ap.add_argument("--entrap-ratio", type=float, default=1.0, help="entrapment precursors per panel precursor (1)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True, help="panel TSV (Precursor.Id, iRT, n_runs, frac)")
    a = ap.parse_args()
    pd = require("pandas", "build_panel.py")
    paths = sorted({p for pat in a.reports for p in (glob.glob(pat) or [pat])})
    df = pd.concat([read_report(p, a.q) for p in paths], ignore_index=True)
    if df.empty:
        sys.exit("error: no precursors at this q-value in the reports")
    if a.runs:
        df = df[df["run"].isin(set(a.runs))]
    df = df.drop_duplicates(["run", "precursor_id"])
    n_runs = df["run"].nunique()
    if a.rt == "irt":
        if df["irt"].notna().mean() < 0.9:
            sys.exit("error: --rt irt, but the reports have no iRT column")
        df["t"] = df["irt"]
        scale = "median iRT column"
    else:
        lo = df.groupby("run")["rt"].transform("min")
        hi = df.groupby("run")["rt"].transform("max")
        df["t"] = (df["rt"] - lo) / (hi - lo).where(hi > lo)
        scale = "median RT scaled to each run's range"
    g = df.groupby("precursor_id").agg(iRT=("t", "median"), n_runs=("run", "nunique"))
    g["frac"] = g["n_runs"] / n_runs
    panel = g[g["frac"] >= a.min_frac].reset_index().rename(columns={"precursor_id": "Precursor.Id"})
    panel = panel.sort_values("iRT")
    n_panel = len(panel)
    n_ent = 0
    if a.entrap_ids:
        ids = sorted(read_ids(a.entrap_ids) - set(panel["Precursor.Id"]))
        random.seed(a.seed)
        pick = random.sample(ids, min(len(ids), int(round(a.entrap_ratio * len(panel)))))
        n_ent = len(pick)
        panel = pd.concat([panel, pd.DataFrame({"Precursor.Id": pick})], ignore_index=True)
    panel.to_csv(a.out, sep="\t", index=False)
    print(f"{n_runs} runs, {g.shape[0]} precursors seen at q <= {a.q}; {n_panel} in >= {a.min_frac:.0%} of runs "
          f"-> {a.out} (RT: {scale})" + (f"; + {n_ent} entrapment precursors (predicted RT)" if n_ent else ""))


if __name__ == "__main__":
    main()
