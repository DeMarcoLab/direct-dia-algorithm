#!/usr/bin/env python3
"""The normal fastdia workflow in one command.

  1. find the predicted library for this FASTA + settings in the default folder
     (~/.fastdia/libraries or $FASTDIA_LIB_DIR); if it is not there, ask whether to
     generate it with DIA-NN (once) or to import an existing library file;
  2. search the runs with fastdia, optionally in scout-then-expand mode.

A library that is ready (.fdlib, steps 1-4 done) can be selected directly, by file or by the
label given when it was made, e.g. a HeLa library reused for every HeLa run on any gradient:
  python3 tools/fastdia_run.py --fasta hela.fasta --label HeLa --run a.mzML ...   (first time)
  python3 tools/fastdia_run.py --library HeLa --run b.mzML                        (later)
  python3 tools/fastdia_run.py --list

Example
  python3 tools/fastdia_run.py --fasta human.fasta --run a.mzML --run b.mzML \
      --diann /path/to/diann --scout-top 3 --threads 16 --out report.tsv
"""
import argparse
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import diann_library as dl  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", help="protein FASTA file, or a UniProt proteome ID or name (UP000005640, human, mouse, yeast, ...), downloaded once (not needed with --library pointing to a ready .fdlib or its label)")
    ap.add_argument("--run", action="append", default=[], help="a run, .mzML or Thermo .raw (repeat for several)")
    ap.add_argument("--list", action="store_true", help="list the saved libraries and exit")
    ap.add_argument("--fastdia", default="build/fastdia")
    ap.add_argument("--out", default="report.tsv")
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--scout-top", type=int, default=0, help="top N peptides per protein for the scout (0 = off)")
    ap.add_argument("--fdr", type=float, default=0.01)
    dl.add_library_args(ap)
    dl.add_settings_args(ap)
    a = ap.parse_args()
    os.environ.setdefault("FASTDIA_CLOCK_START", f"{time.time():.0f}")  # one clock for library and search
    if a.fasta:
        a.fasta = dl.uniprot_fasta(a.fasta)
    if a.list:
        dl.print_libraries(dl.lib_dir(a))
        return
    if not a.run:
        ap.error("give at least one --run")
    lib = dl.resolve_library(a, a.fastdia)
    # The .fdlib already holds its digest settings. Pass only settings changed from the defaults,
    # so fastdia can warn if they differ from the ones the library was built with.
    s = dl.settings_of(a)
    changed = {k: v for k, v in s.items() if v != dl.settings_of_defaults()[k]}
    keep = dl.settings_flags(s, changed)
    cmd = [a.fastdia, "search", "--lib", lib, "--out", a.out, "--fdr", str(a.fdr)] + keep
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
