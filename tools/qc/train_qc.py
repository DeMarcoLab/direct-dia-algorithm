#!/usr/bin/env python3
"""Train the HeLa QC model from a FASTA in one command (docs/qc-training.md): FASTA -> library -> fastdia qc-train.

    python tools/qc/train_qc.py --proteome human --entrapment arabidopsis --diann "C:/DIA-NN/diann.exe" \\
        --runs D:/qc/runs --labels D:/qc/spectronaut/Report.tsv --workdir D:/qc/model --until fasta
    (search the runs in Spectronaut/DIA-NN with the FASTA it prints, then run the same command with --until train)

Steps, each skipped when its result is already there (run the same command again to resume):
  fasta    the proteome and the entrapment proteome, each a FASTA file or a UniProt proteome ID or name
           (downloaded once, tools/fetch_fasta.py), joined into <workdir>/fasta/<proteome>+<entrapment>.fasta.
           Search the label runs with THIS FASTA, so labels, library and entrapment agree.
  library  the predicted library with predicted decoys (tools/diann_library.py, same settings as below)
  train    fastdia qc-train: panel, training, test on held-out runs, normal range -> <workdir>/model.fdqc and
           <workdir>/panel.fdlib
"""
import argparse
import glob
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.dirname(HERE)
sys.path.insert(0, TOOLS)
import diann_library as dl  # noqa: E402
import fetch_fasta  # noqa: E402
from _deps import require  # noqa: E402

STEPS = ["fasta", "library", "train"]


def log(msg):
    print(msg, flush=True)


def run(cmd):
    log("$ " + " ".join(f'"{c}"' if " " in c else c for c in cmd))
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    last = ""
    for line in p.stdout:
        print(line, end="", flush=True)
        if line.strip():
            last = line.strip()
    if p.wait() != 0:
        sys.exit(f"error: {os.path.basename(cmd[2] if cmd[0] == sys.executable else cmd[0])} failed (exit {p.returncode})")
    return last


def short_name(spec, path):
    upid, _ = fetch_fasta.proteome_id(spec)
    if upid:
        return next((k for k, v in fetch_fasta.NAMES.items() if v == upid), upid)
    return os.path.splitext(os.path.basename(path))[0]


def expand(items):
    """Wildcards -> files; fastdia takes files and folders."""
    return [y for x in items for y in (sorted(glob.glob(x)) if any(c in x for c in "*?[") else [x])]


def as_tsv(report, k, folder):
    """fastdia reads text reports: the needed columns of a DIA-NN .parquet report (the k-th report), as .tsv."""
    if not report.lower().endswith(".parquet"):
        return report
    pq = require("pyarrow.parquet", "reading .parquet reports")
    csv = require("pyarrow.csv", "reading .parquet reports")
    os.makedirs(folder, exist_ok=True)
    out = os.path.join(folder, f"{k}_" + os.path.basename(report)[:-len(".parquet")] + ".tsv")
    have = pq.read_schema(report).names
    columns = [c for c in ("Run", "Precursor.Id", "Q.Value", "RT", "Decoy") if c in have]
    csv.write_csv(pq.read_table(report, columns=columns), out, csv.WriteOptions(delimiter="\t", quoting_style="none"))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--proteome", default="human",
                    help="the sample's proteome: a FASTA file, or a UniProt proteome ID (UP000005640) or name "
                         "(human, mouse, yeast, ...), downloaded once")
    ap.add_argument("--entrapment", default="arabidopsis",
                    help="proteome that cannot be in the sample, for the real-FDR check: FASTA file, UniProt ID or "
                         "name (default arabidopsis = UP000006548); 'none' trains without the check")
    ap.add_argument("--all-entries", action="store_true",
                    help="downloads: reviewed and unreviewed UniProt entries (default: reviewed, Swiss-Prot)")
    ap.add_argument("--runs", action="append", default=[],
                    help="QC runs (.mzML or Thermo .raw): files, folders or wildcards; repeat for more")
    ap.add_argument("--labels", action="append", default=[],
                    help="search results of the same runs: Spectronaut report (.tsv) and/or DIA-NN report "
                         "(.parquet/.tsv); repeat for more")
    ap.add_argument("--label-mode", choices=["consensus", "any"], default="consensus",
                    help="with two label tools: consensus = both must report a precursor (default), any = either")
    ap.add_argument("--workdir", default="qc_model", help="folder for everything this makes (default qc_model)")
    ap.add_argument("--description", default="", help="what the model is for, stored in it, e.g. "
                    "'HeLa QC Exploris 480 FAIMS 25 min 250-500 pg'")
    ap.add_argument("--test-runs", action="append", default=[],
                    help="run names (wildcards allowed, e.g. *_5ng_*) kept out of training and used only to test; "
                         "default: a random 10%%")
    ap.add_argument("--reference-runs", action="append", default=[],
                    help="run names (wildcards allowed, e.g. *250pg*) that define the normal range for QC flags; "
                         "default: all training runs")
    ap.add_argument("--until", choices=STEPS, default="train",
                    help="stop after this step (fasta: get the FASTA for the label searches first)")
    ap.add_argument("--fastdia", default=None, help="fastdia program (default: found in build/ or on PATH)")
    ap.add_argument("--threads", type=int, default=0, help="threads (default all)")
    dl.add_library_args(ap)
    dl.add_settings_args(ap)
    a = ap.parse_args()

    os.makedirs(a.workdir, exist_ok=True)
    wd = os.path.abspath(a.workdir)
    fastdia = a.fastdia or _find_fastdia()
    stop = STEPS.index(a.until)

    # 1. FASTA
    reviewed = not a.all_entries
    prot = fetch_fasta.resolve(a.proteome, reviewed, log=log)
    entr = None if a.entrapment.lower() == "none" else fetch_fasta.resolve(a.entrapment, reviewed, log=log)
    names = short_name(a.proteome, prot) + (("+" + short_name(a.entrapment, entr)) if entr else "")
    os.makedirs(os.path.join(wd, "fasta"), exist_ok=True)
    combined = os.path.join(wd, "fasta", names + ".fasta")
    if not os.path.isfile(combined):
        with open(combined, "wb") as out:
            for f in [prot] + ([entr] if entr else []):
                with open(f, "rb") as src:
                    data = src.read()
                out.write(data if data.endswith(b"\n") else data + b"\n")
    log(f"FASTA for the label searches and the library: {combined}")
    if stop == 0:
        log("next: search the runs with this FASTA (Spectronaut and/or DIA-NN), then run this command again "
            "with --until train")
        return

    # 2. library
    lib_args = ["--fasta", combined, "--fastdia", fastdia, "--generate", "--yes", "--decoys", a.decoys,
                "--label", a.label or names, "--predictor", a.predictor, "--threads", str(a.threads)]
    for k in ("diann", "lib_dir", "apd_python", "apd_model"):
        if getattr(a, k):
            lib_args += ["--" + k.replace("_", "-"), getattr(a, k)]
    for k in ("apd_instrument", "apd_nce", "apd_device", "apd_backend"):
        lib_args += ["--" + k.replace("_", "-"), str(getattr(a, k))]
    lib_args += dl.settings_flags(dl.settings_of(a))
    library = run([sys.executable, "-u", os.path.join(TOOLS, "diann_library.py")] + lib_args)
    if not library.endswith(".fdlib") or not os.path.isfile(library):
        sys.exit(f"error: no library made (last line: {library})")
    log(f"library: {library}")
    if stop == 1:
        return

    # 3. train
    runs = expand(a.runs)
    if not runs or not a.labels:
        sys.exit("error: give --runs and --labels for the training")
    labels = [as_tsv(x, k, os.path.join(wd, "labels")) for k, x in enumerate(expand(a.labels))]
    cmd = [fastdia, "qc-train", "--lib", library, "--out-dir", wd, "--label", a.description or "HeLa QC"]
    for key, values in (("run", runs), ("labels", labels), ("test-runs", a.test_runs),
                        ("reference-runs", a.reference_runs)):
        for v in values:
            cmd += ["--" + key, v]
    if entr:
        cmd += ["--entrapment", entr]
    if a.label_mode == "any":
        cmd += ["--any-label"]
    if a.threads:
        cmd += ["--threads", str(a.threads)]
    run(cmd)
    log(f"check {os.path.join(wd, 'test.tsv')}: the real error rate (entrapment_fdp) must be below 1% on every test run")


def _find_fastdia():
    import shutil
    root = os.path.dirname(TOOLS)
    exe = ".exe" if os.name == "nt" else ""
    for c in ("build/fastdia", "build/Release/fastdia", "bin/fastdia", "../../bin/fastdia"):
        p = os.path.normpath(os.path.join(root, c + exe))
        if os.path.isfile(p):
            return p
    return shutil.which("fastdia") or "fastdia"


if __name__ == "__main__":
    main()
