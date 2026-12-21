#!/usr/bin/env python3
"""Train the HeLa QC model from scratch in one command: FASTA -> library -> config -> model (docs/qc-training.md).

    python tools/qc/train_qc.py --proteome human --entrapment arabidopsis --diann "C:/DIA-NN/diann.exe" \\
        --runs D:/qc/mzml --labels D:/qc/spectronaut/Report.tsv --workdir D:/qc/model --until fasta
    (search the runs in Spectronaut/DIA-NN with the FASTA it prints, then run the same command with --until train)

Steps, each skipped when its result is already there (run the same command again to resume):
  fasta    the proteome and the entrapment proteome, each a FASTA file or a UniProt proteome ID or name
           (downloaded once, tools/fetch_fasta.py), joined into <workdir>/fasta/<proteome>+<entrapment>.fasta.
           Search the label runs with THIS FASTA, so labels, library and entrapment agree.
  library  the predicted library with predicted decoys (tools/diann_library.py, same settings as below), and the
           list of entrapment precursors (tools/qc/entrapment_ids.py)
  config   <workdir>/qc_train.json for tools/qc/train_pipeline.py (edit it and run again to change anything else)
  train    tools/qc/train_pipeline.py all: panel, per-run training data, training, test, reference
"""
import argparse
import fnmatch
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.dirname(HERE)
sys.path.insert(0, TOOLS)
sys.path.insert(0, HERE)
import diann_library as dl  # noqa: E402
import fetch_fasta  # noqa: E402
from train_pipeline import EXAMPLE  # noqa: E402

STEPS = ["fasta", "library", "config", "train"]
RUN_EXT = (".mzml",)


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
        sys.exit(f"error: {os.path.basename(cmd[2] if len(cmd) > 2 else cmd[0])} failed (exit {p.returncode})")
    return last


def short_name(spec, path):
    upid, _ = fetch_fasta.proteome_id(spec)
    if upid:
        return next((k for k, v in fetch_fasta.NAMES.items() if v == upid), upid)
    return os.path.splitext(os.path.basename(path))[0]


def run_patterns(items):
    """Folders become <folder>/*.mzML (train_pipeline expands wildcards itself)."""
    out = []
    for x in items:
        if os.path.isdir(x):
            out.append(os.path.join(os.path.abspath(x), "*.mzML"))
        else:
            out.append(os.path.abspath(x) if not any(c in x for c in "*?[") else x)
    return out


def run_names(patterns):
    import glob
    names = []
    for pat in patterns:
        for p in sorted(glob.glob(pat)) or [pat]:
            if p.lower().endswith(RUN_EXT):
                names.append(os.path.basename(p).split(".")[0])
    return names


def pick(names, patterns):
    """Run-name wildcards ('*250pg*') -> run names."""
    return sorted({n for pat in patterns for n in names if fnmatch.fnmatch(n, pat)})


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
                    help="QC runs (mzML): files, folders or wildcards; repeat for more")
    ap.add_argument("--labels", action="append", default=[],
                    help="search results of the same runs: Spectronaut report (.tsv) and/or DIA-NN report "
                         "(.parquet/.tsv); repeat for more")
    ap.add_argument("--label-mode", choices=["consensus", "any"], default="consensus",
                    help="with two label tools: consensus = both must report a precursor (default), any = either")
    ap.add_argument("--workdir", default="qc_model", help="folder for everything this makes (default qc_model)")
    ap.add_argument("--model-name", default="hela_qc", help="name of the model file (default hela_qc)")
    ap.add_argument("--description", default="", help="what the model is for, stored in it, e.g. "
                    "'HeLa QC Exploris 480 FAIMS 25 min 250-500 pg'")
    ap.add_argument("--test-runs", action="append", default=[],
                    help="run names (wildcards allowed, e.g. *_5ng_*) kept out of training and used only to test; "
                         "default: a random 10%%")
    ap.add_argument("--reference-runs", action="append", default=[],
                    help="run names (wildcards allowed, e.g. *250pg*) that define the normal range for QC flags; "
                         "default: all training runs")
    ap.add_argument("--jobs", type=int, default=4, help="runs processed at once (default 4)")
    ap.add_argument("--run-threads", type=int, default=8, help="threads per run (default 8; jobs x threads <= cores)")
    ap.add_argument("--until", choices=STEPS, default="train",
                    help="stop after this step (fasta: get the FASTA for the label searches first)")
    ap.add_argument("--fastdia", default=None, help="fastdia program (default: found in build/ or on PATH)")
    ap.add_argument("--threads", type=int, default=0, help="threads for the library prediction (default all)")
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

    # 2. library + entrapment precursors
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
    entrap_ids = ""
    if entr:
        entrap_ids = os.path.join(wd, "entrapment_ids.txt")
        if not os.path.isfile(entrap_ids):
            table = _library_table(library)
            run([sys.executable, "-u", os.path.join(HERE, "entrapment_ids.py"), "--library", table,
                 "--entrap-fasta", entr, "--out", entrap_ids])
    log(f"library: {library}")
    if stop == 1:
        return

    # 3. config
    if not a.runs or not a.labels:
        sys.exit("error: give --runs and --labels for the config")
    cfg_path = os.path.join(wd, "qc_train.json")
    cfg = dict(EXAMPLE)
    if os.path.isfile(cfg_path):
        with open(cfg_path, encoding="utf-8") as f:
            cfg.update({k: v for k, v in json.load(f).items() if k in ("train", "slurm", "panel_min_frac",
                                                                        "test_frac", "label_q", "keep_dumps")})
    runs = run_patterns(a.runs)
    names_all = run_names(runs)
    if not names_all:
        sys.exit("error: no .mzML runs found in --runs (convert .raw first; the interface does it by itself)")
    cfg.update({
        "fastdia": fastdia, "library": library, "runs": runs, "labels": [os.path.abspath(x) for x in a.labels],
        "label_mode": a.label_mode, "entrapment_ids": entrap_ids, "workdir": wd, "threads": a.run_threads,
        "jobs": a.jobs, "model_name": a.model_name, "label": a.description or a.model_name,
        "test_runs": pick(names_all, a.test_runs), "reference_runs": pick(names_all, a.reference_runs),
        "note": f"FASTA {os.path.basename(combined)}; labels: " + ", ".join(os.path.basename(x) for x in a.labels),
    })
    with open(cfg_path, "w", encoding="utf-8") as f:
        json.dump(cfg, f, indent=2)
    log(f"config: {cfg_path} ({len(names_all)} runs, {len(cfg['test_runs']) or 'random 10%'} test, "
        f"{len(cfg['reference_runs']) or 'all training'} reference)")
    if stop == 2:
        return

    # 4. train
    run([sys.executable, "-u", os.path.join(HERE, "train_pipeline.py"), "--config", cfg_path, "all"])
    log(f"model: {os.path.join(wd, 'model', a.model_name + '.fdqc')}; panel library: {os.path.join(wd, 'panel.fdlib')}")
    log(f"check {os.path.join(wd, 'test_summary.tsv')}: entrapment_fdp_percent must be below 1 on every test run")


def _find_fastdia():
    import shutil
    root = os.path.dirname(TOOLS)
    exe = ".exe" if os.name == "nt" else ""
    for c in ("build/fastdia", "build/Release/fastdia", "bin/fastdia", "../../bin/fastdia"):
        p = os.path.normpath(os.path.join(root, c + exe))
        if os.path.isfile(p):
            return p
    return shutil.which("fastdia") or "fastdia"


def _library_table(fdlib):
    """The DIA-NN target table next to an .fdlib (<name>.parquet), for the entrapment precursor list."""
    base = fdlib[:-len(".fdlib")]
    if base.endswith(".pdecoy"):
        base = base[:-len(".pdecoy")]
    if os.path.isfile(base + ".parquet"):
        return base + ".parquet"
    sys.exit(f"error: the entrapment check needs the DIA-NN library table {os.path.basename(base)}.parquet next to "
             f"{fdlib}; use --predictor diann, or --entrapment none")


if __name__ == "__main__":
    main()
