#!/usr/bin/env python3
"""The normal fastdia workflow in one command.

  1. find the predicted library for this FASTA + settings in the default folder
     (~/.fastdia/libraries or $FASTDIA_LIB_DIR); if it is not there, ask whether to
     generate it with DIA-NN (once) or to import an existing library file;
  2. search the runs with fastdia, optionally in scout-then-expand mode.

Example
  python3 tools/fastdia_run.py --fasta human.fasta --run a.mzML --run b.mzML \
      --diann /path/to/diann --scout-top 3 --threads 16 --out report.tsv
"""
import argparse
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import diann_library as dl  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--run", action="append", default=[], required=True, help="mzML run (repeat for several)")
    ap.add_argument("--fastdia", default="build/fastdia")
    ap.add_argument("--out", default="report.tsv")
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--scout-top", type=int, default=0, help="top N peptides per protein for the scout (0 = off)")
    ap.add_argument("--fdr", type=float, default=0.01)
    dl.add_library_args(ap)
    dl.add_settings_args(ap)
    a = ap.parse_args()
    lib = dl.resolve_library(a, a.fastdia)
    cmd = [a.fastdia, "search", "--lib", lib, "--out", a.out, "--fdr", str(a.fdr)] + dl.settings_flags(dl.settings_of(a))
    for r in a.run:
        cmd += ["--run", r]
    if a.threads:
        cmd += ["--threads", str(a.threads)]
    if a.scout_top:
        cmd += ["--scout-top", str(a.scout_top)]
    print("$ " + " ".join(cmd), file=sys.stderr)
    sys.exit(subprocess.call(cmd))


if __name__ == "__main__":
    main()
