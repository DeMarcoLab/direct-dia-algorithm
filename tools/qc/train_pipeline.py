#!/usr/bin/env python3
"""Train a HeLa QC model on many runs, end to end, from one config file (docs/qc-training.md).

    python tools/qc/train_pipeline.py --config qc_train.json all          # every step on this machine
    python tools/qc/train_pipeline.py --config qc_train.json slurm        # write Slurm scripts instead

Steps (each resumable: finished outputs are kept and skipped when the step runs again):
  init      write an example config (qc_train.json) to edit
  panel     split the label reports per run, choose test runs, build the panel from the training runs
            (+ entrapment precursors), and the panel library (fastdia subset-lib)
  dump      per run: fastdia qc without a model (--dump-features), then labels -> <workdir>/train/<run>.npz.
            Runs in parallel ("jobs"); --index K does only the K-th run (one Slurm array task)
  train     train the network on the training runs -> <workdir>/model/<name>.fdqc
  test      fastdia qc --model on the test runs: IDs vs the label tools, entrapment FDP, timing
            -> <workdir>/test_summary.tsv
  reference fastdia qc --model on the reference runs (default: training runs), add their QC metrics and the test
            results (entrapment) to the model
  all       panel, dump, train, test, reference

Labels are DIA-NN and/or Spectronaut reports (many runs per file is fine); run names are matched on the mzML
file name without extension. Nothing here trains on the test runs or builds the panel from them.
"""
import argparse
import concurrent.futures
import glob
import json
import os
import random
import shutil
import statistics
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from qc_common import entrapment_fdp, read_ids, read_report, require, run_name  # noqa: E402

EXAMPLE = {
    "fastdia": "build/fastdia",
    "library": "libraries/human_ath.pdecoy.fdlib",
    "runs": ["data/hela/*.mzML"],
    "labels": ["diann/report.parquet", "spectronaut/*_Report.tsv"],
    "label_mode": "consensus",
    "label_q": 0.01,
    "entrapment_ids": "libraries/human_ath.entrap_ids.txt",
    "entrapment_ratio": 1.0,
    "test_runs": [],
    "test_frac": 0.1,
    "reference_runs": [],
    "panel_min_frac": 0.5,
    "workdir": "qc_work",
    "threads": 8,
    "jobs": 4,
    "keep_dumps": False,
    "model_name": "hela_qc",
    "label": "HeLa-QC Exploris 480 250pg",
    "note": "instrument, load, gradient, window scheme, labels",
    "train": {"hidden": "64,32", "epochs": 20, "lr": 0.001, "batch": 4096, "neg_ratio": 5, "seed": 1},
    "slurm": {"partition": "", "time_dump": "01:00:00", "time_train": "08:00:00", "mem_dump": "16G",
              "mem_train": "64G", "cpus": 8, "python": "python", "extra": []},
}


# ---------------------------------------------------------------- helpers

def log(msg):
    print(time.strftime("%H:%M:%S ") + msg, flush=True)


def run(cmd, logfile=None):
    """Run a command; its stderr/stdout go to logfile (if given). Exit with the log tail on failure."""
    if logfile:
        with open(logfile, "w") as f:
            r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    else:
        r = subprocess.run(cmd)
    if r.returncode != 0:
        tail = open(logfile).read()[-3000:] if logfile else ""
        raise RuntimeError(f"failed ({r.returncode}): {' '.join(map(str, cmd))}\n{tail}")


def load_config(path):
    with open(path) as f:
        cfg = json.load(f)
    merged = json.loads(json.dumps(EXAMPLE))
    for k, v in cfg.items():
        if isinstance(v, dict) and isinstance(merged.get(k), dict):
            merged[k].update(v)
        else:
            merged[k] = v
    base = os.path.dirname(os.path.abspath(path))
    for k in ("fastdia", "library", "entrapment_ids", "workdir"):  # relative to the config file
        if merged.get(k) and not os.path.isabs(merged[k]):
            merged[k] = os.path.join(base, merged[k])
    merged["runs"] = [p if os.path.isabs(p) else os.path.join(base, p) for p in merged["runs"]]
    merged["labels"] = [p if os.path.isabs(p) else os.path.join(base, p) for p in merged["labels"]]
    if os.name == "nt" and not merged["fastdia"].lower().endswith(".exe") and os.path.exists(merged["fastdia"] + ".exe"):
        merged["fastdia"] += ".exe"
    return merged


def expand(patterns):
    return sorted({p for pat in patterns for p in (glob.glob(pat) or ([pat] if os.path.exists(pat) else []))})


def paths(cfg):
    w = cfg["workdir"]
    return {k: os.path.join(w, k) for k in ("labels", "dump", "train", "model", "test", "reference", "logs")}


def run_list(cfg):
    runs = expand(cfg["runs"])
    if not runs:
        sys.exit(f"error: no runs match {cfg['runs']}")
    names = [run_name(r) for r in runs]
    dup = {n for n in names if names.count(n) > 1}
    if dup:
        sys.exit(f"error: run names must be unique (file name without extension): {sorted(dup)[:5]}")
    return dict(zip(names, runs))


def split_file(cfg):
    return os.path.join(cfg["workdir"], "split.json")


def model_path(cfg):
    return os.path.join(paths(cfg)["model"], cfg["model_name"] + ".fdqc")


def panel_lib(cfg):
    return os.path.join(cfg["workdir"], "panel.fdlib")


# ---------------------------------------------------------------- steps

def step_panel(cfg):
    pd = require("pandas", "train_pipeline.py")
    P = paths(cfg)
    for d in P.values():
        os.makedirs(d, exist_ok=True)
    runs = run_list(cfg)
    log(f"{len(runs)} runs")

    # labels: read each report once, keep one table per label source and run
    label_files = expand(cfg["labels"])
    if not label_files:
        sys.exit(f"error: no label reports match {cfg['labels']}")
    n_sources = 0
    for k, lf in enumerate(label_files):
        done = os.path.join(P["labels"], f".source{k}.done")
        if os.path.exists(done):
            n_sources += 1
            continue
        log(f"labels: reading {lf}")
        t = read_report(lf, cfg["label_q"])
        t = t[t["run"].isin(runs)]
        for r, g in t.groupby("run"):
            g.to_csv(os.path.join(P["labels"], f"{r}.src{k}.tsv"), sep="\t", index=False)
        open(done, "w").write(lf + "\n")
        n_sources += 1
        log(f"  {len(t)} rows for {t['run'].nunique()} of the runs")
    # sources are grouped by tool: files that cover different runs of one tool count as one source
    have = {r: sorted(glob.glob(os.path.join(P["labels"], f"{r}.src*.tsv"))) for r in runs}
    missing = [r for r, f in have.items() if not f]
    if missing:
        log(f"warning: {len(missing)} runs have no labels and are skipped: {missing[:5]}")

    # test / training split (fixed once, kept in split.json)
    sf = split_file(cfg)
    if os.path.exists(sf):
        split = json.load(open(sf))
    else:
        usable = sorted(r for r in runs if have[r])
        if cfg["test_runs"]:
            test = sorted(set(cfg["test_runs"]) & set(usable))
        else:
            rnd = random.Random(cfg["train"].get("seed", 1))
            test = sorted(rnd.sample(usable, max(1, int(round(cfg["test_frac"] * len(usable))))) if len(usable) > 1 else [])
        split = {"train": [r for r in usable if r not in test], "test": test}
        json.dump(split, open(sf, "w"), indent=1)
    log(f"split: {len(split['train'])} training runs, {len(split['test'])} test runs ({sf})")

    # panel from the training runs only
    panel = os.path.join(cfg["workdir"], "panel.tsv")
    if not os.path.exists(panel):
        frames = [pd.read_csv(f, sep="\t") for r in split["train"] for f in have[r]]
        allrows = os.path.join(cfg["workdir"], "train_labels.tsv")
        pd.concat(frames, ignore_index=True).to_csv(allrows, sep="\t", index=False)
        cmd = [sys.executable, os.path.join(HERE, "build_panel.py"), "--reports", allrows, "--q", str(cfg["label_q"]),
               "--min-frac", str(cfg["panel_min_frac"]), "--out", panel]
        if cfg.get("entrapment_ids"):
            cmd += ["--entrap-ids", cfg["entrapment_ids"], "--entrap-ratio", str(cfg["entrapment_ratio"])]
        run(cmd, os.path.join(P["logs"], "panel.log"))
        log(open(os.path.join(P["logs"], "panel.log")).read().strip())
    if not os.path.exists(panel_lib(cfg)):
        run([cfg["fastdia"], "subset-lib", "--lib", cfg["library"], "--keep", panel, "--out-lib", panel_lib(cfg),
             "--label", cfg["label"] + " panel"], os.path.join(P["logs"], "subset_lib.log"))
        log(open(os.path.join(P["logs"], "subset_lib.log")).read().strip().splitlines()[-2])


def dump_one(cfg, name, mzml):
    """fastdia qc without a model on one run, then its training data. Returns a status line."""
    P = paths(cfg)
    npz = os.path.join(P["train"], name + ".npz")
    if os.path.exists(npz):
        return f"{name}: done before"
    labels = sorted(glob.glob(os.path.join(P["labels"], f"{name}.src*.tsv")))
    if not labels:
        return f"{name}: no labels, skipped"
    feats = os.path.join(P["dump"], name + ".features.tsv")
    t0 = time.time()
    run([cfg["fastdia"], "qc", "--lib", panel_lib(cfg), "--run", mzml, "--threads", str(cfg["threads"]),
         "--out", os.path.join(P["dump"], name + ".report.tsv"), "--qc-json", os.path.join(P["dump"], name + ".qc.json"),
         "--dump-features", feats], os.path.join(P["logs"], f"dump_{name}.log"))
    cmd = [sys.executable, os.path.join(HERE, "make_training_set.py"), "--features", feats, "--labels", *labels,
           "--mode", cfg["label_mode"], "--q", str(cfg["label_q"]), "--run-name", name, "--out", npz + ".part.npz"]
    if cfg.get("entrapment_ids"):
        cmd += ["--exclude", cfg["entrapment_ids"]]
    run(cmd, os.path.join(P["logs"], f"label_{name}.log"))
    os.replace(npz + ".part.npz", npz)
    if not cfg["keep_dumps"]:
        for f in (feats, feats + ".qcfeatures.txt"):
            if os.path.exists(f):
                os.remove(f)
    return f"{name}: {time.time() - t0:.0f} s; " + open(os.path.join(P["logs"], f"label_{name}.log")).read().strip().splitlines()[-1]


def step_dump(cfg, index=None):
    runs = run_list(cfg)
    split = json.load(open(split_file(cfg)))
    todo = split["train"] + split["test"]  # test runs too: their npz gives the trainer's held-out estimate
    if index is not None:
        if index >= len(todo):
            log(f"index {index}: nothing to do ({len(todo)} runs)")
            return
        todo = [todo[index]]
    jobs = 1 if index is not None else max(1, int(cfg["jobs"]))
    log(f"dump: {len(todo)} runs, {jobs} in parallel, {cfg['threads']} threads each")
    failed = []
    with concurrent.futures.ThreadPoolExecutor(jobs) as ex:
        futs = {ex.submit(dump_one, cfg, r, runs[r]): r for r in todo}
        for k, fu in enumerate(concurrent.futures.as_completed(futs), 1):
            try:
                log(f"[{k}/{len(todo)}] {fu.result()}")
            except Exception as e:  # keep going; report at the end
                failed.append(futs[fu])
                log(f"[{k}/{len(todo)}] {futs[fu]}: FAILED\n{e}")
    if failed:
        sys.exit(f"{len(failed)} runs failed (logs in {paths(cfg)['logs']}): {failed[:10]}; run the step again to retry them")


def step_train(cfg):
    P = paths(cfg)
    split = json.load(open(split_file(cfg)))
    data = [os.path.join(P["train"], r + ".npz") for r in split["train"] + split["test"]]
    data = [d for d in data if os.path.exists(d)]
    have_test = [r for r in split["test"] if os.path.exists(os.path.join(P["train"], r + ".npz"))]
    tr = cfg["train"]
    cmd = [sys.executable, os.path.join(HERE, "train_qc_model.py"), "--data", *data, "--test-runs", *have_test,
           "--hidden", str(tr["hidden"]), "--epochs", str(tr["epochs"]), "--lr", str(tr["lr"]),
           "--batch", str(tr["batch"]), "--neg-ratio", str(tr["neg_ratio"]), "--seed", str(tr["seed"]),
           "--label", cfg["label"], "--note", cfg.get("note", ""), "--out", model_path(cfg)]
    log(f"train: {len(data) - len(have_test)} training runs, {len(have_test)} test runs")
    run(cmd, os.path.join(P["logs"], "train.log"))
    print(open(os.path.join(P["logs"], "train.log")).read())


def qc_with_model(cfg, names, outdir):
    runs = run_list(cfg)
    res = {}
    for r in names:
        js = os.path.join(outdir, r + ".qc.json")
        rep = os.path.join(outdir, r + ".report.tsv")
        if not os.path.exists(js) or os.path.getmtime(js) < os.path.getmtime(model_path(cfg)):  # redo after retraining
            run([cfg["fastdia"], "qc", "--lib", panel_lib(cfg), "--model", model_path(cfg), "--run", runs[r],
                 "--threads", str(cfg["threads"]), "--out", rep, "--qc-json", js],
                os.path.join(paths(cfg)["logs"], f"qc_{os.path.basename(outdir)}_{r}.log"))
        res[r] = (json.load(open(js)), rep)
    return res


def step_test(cfg):
    pd = require("pandas", "train_pipeline.py")
    P = paths(cfg)
    split = json.load(open(split_file(cfg)))
    if not split["test"]:
        log("no test runs")
        return
    ent = read_ids(cfg["entrapment_ids"]) if cfg.get("entrapment_ids") else None
    r_ent = None
    if ent:
        panel = pd.read_csv(os.path.join(cfg["workdir"], "panel.tsv"), sep="\t")
        n_e = int(panel["Precursor.Id"].isin(ent).sum())
        r_ent = n_e / max(1, len(panel) - n_e)
    rows = []
    for r, (js, rep) in qc_with_model(cfg, split["test"], P["test"]).items():
        labels = [pd.read_csv(f, sep="\t") for f in sorted(glob.glob(os.path.join(P["labels"], f"{r}.src*.tsv")))]
        row = {"run": r, "precursors": js["metrics"]["precursors"], "seconds": js["timing_s"]["total"]}
        for k, t in enumerate(labels):
            row[f"label_source{k}"] = t["precursor_id"].nunique()
        if ent:
            n, ne, fdp = entrapment_fdp(rep, ent, r_ent)
            row["entrapment_fdp_percent"] = round(100 * fdp, 3)
        rows.append(row)
    df = pd.DataFrame(rows)
    out = os.path.join(cfg["workdir"], "test_summary.tsv")
    df.to_csv(out, sep="\t", index=False)
    log(f"test summary -> {out}\n{df.to_string(index=False)}")


def step_reference(cfg):
    P = paths(cfg)
    split = json.load(open(split_file(cfg)))
    names = cfg["reference_runs"] or split["train"]
    res = qc_with_model(cfg, names, P["reference"])
    cmd = [sys.executable, os.path.join(HERE, "add_reference.py"), "--model", model_path(cfg),
           "--qc-json", *[os.path.join(P["reference"], r + ".qc.json") for r in res]]
    summ = os.path.join(cfg["workdir"], "test_summary.tsv")
    sets = []
    if os.path.exists(summ):
        pd = require("pandas", "train_pipeline.py")
        t = pd.read_csv(summ, sep="\t")
        if "entrapment_fdp_percent" in t:
            v = t["entrapment_fdp_percent"].dropna().tolist()
            if v:
                sets.append(f"entrapment=precursor FDP at 1%: median {statistics.median(v):.2f}%, max {max(v):.2f}% "
                            f"over {len(v)} test runs (foreign-proteome entrapment, train_pipeline.py)")
        sets.append(f"test_precursors_median={statistics.median(t['precursors'].tolist()):.0f}")
    if sets:
        cmd += ["--set", *sets]
    run(cmd, os.path.join(P["logs"], "reference.log"))
    log(open(os.path.join(P["logs"], "reference.log")).read().strip())
    log(f"model ready: {model_path(cfg)} (with {panel_lib(cfg)})")


def step_slurm(cfg, config_path):
    P = paths(cfg)
    os.makedirs(P["logs"], exist_ok=True)
    s = cfg["slurm"]
    py = s["python"]
    me = os.path.abspath(__file__)
    conf = os.path.abspath(config_path)
    head = ["#!/bin/bash", f"#SBATCH --cpus-per-task={s['cpus']}"]
    if s.get("partition"):
        head.append(f"#SBATCH --partition={s['partition']}")
    head += [f"#SBATCH {x}" for x in s.get("extra", [])]
    files = {}
    files["1_panel.sh"] = head + ["#SBATCH --job-name=qc_panel", f"#SBATCH --time={s['time_dump']}",
                                  f"#SBATCH --mem={s['mem_train']}", f"#SBATCH --output={P['logs']}/slurm_panel_%j.out",
                                  f"{py} {me} --config {conf} panel"]
    files["2_dump.sh"] = head + ["#SBATCH --job-name=qc_dump", f"#SBATCH --time={s['time_dump']}",
                                 f"#SBATCH --mem={s['mem_dump']}", f"#SBATCH --output={P['logs']}/slurm_dump_%A_%a.out",
                                 f"{py} {me} --config {conf} dump --index $SLURM_ARRAY_TASK_ID"]
    files["3_train_test_reference.sh"] = head + [
        "#SBATCH --job-name=qc_train", f"#SBATCH --time={s['time_train']}", f"#SBATCH --mem={s['mem_train']}",
        f"#SBATCH --output={P['logs']}/slurm_train_%j.out",
        f"{py} {me} --config {conf} dump   # retries any run that failed in the array",
        f"{py} {me} --config {conf} train", f"{py} {me} --config {conf} test", f"{py} {me} --config {conf} reference"]
    outdir = os.path.join(cfg["workdir"], "slurm")
    os.makedirs(outdir, exist_ok=True)
    for name, lines in files.items():
        with open(os.path.join(outdir, name), "w", newline="\n") as f:
            f.write("\n".join(lines) + "\n")
    submit = os.path.join(outdir, "submit.sh")
    with open(submit, "w", newline="\n") as f:
        f.write(f"""#!/bin/bash
# Submit the QC training as three dependent Slurm jobs. The array size comes from the split made by step 1,
# so step 1 runs first (a few minutes), then the array of per-run jobs, then training on one node.
set -e
cd {outdir}
j1=$(sbatch --parsable 1_panel.sh)
echo "panel: job $j1 (waiting for it to finish, to size the array)"
while squeue -h -j $j1 | grep -q .; do sleep 20; done
n=$({py} -c "import json; s=json.load(open('{split_file(cfg)}')); print(len(s['train']) + len(s['test']))")
j2=$(sbatch --parsable --array=0-$((n - 1))%{max(1, int(cfg['jobs']))} 2_dump.sh)
j3=$(sbatch --parsable --dependency=afterany:$j2 3_train_test_reference.sh)
echo "dump array: job $j2 ($n runs); train/test/reference: job $j3"
""")
    log(f"Slurm scripts in {outdir}; submit with: bash {submit}\n"
        f"  (edit {os.path.basename(config_path)} 'slurm' for partition, time, memory; 'jobs' = array tasks at once)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="qc_train.json")
    ap.add_argument("step", choices=["init", "panel", "dump", "train", "test", "reference", "all", "slurm"])
    ap.add_argument("--index", type=int, default=None, help="dump: only the K-th run (0-based; Slurm array task)")
    a = ap.parse_args()
    if a.step == "init":
        if os.path.exists(a.config):
            sys.exit(f"{a.config} exists; not overwritten")
        with open(a.config, "w") as f:
            json.dump(EXAMPLE, f, indent=2)
        print(f"wrote {a.config}: edit the paths, then run: python {sys.argv[0]} --config {a.config} all")
        return
    cfg = load_config(a.config)
    for k in ("fastdia", "library"):
        if not os.path.exists(cfg[k]):
            sys.exit(f"error: {k} not found: {cfg[k]}")
    if cfg.get("entrapment_ids") and not os.path.exists(cfg["entrapment_ids"]):
        sys.exit(f"error: entrapment_ids not found: {cfg['entrapment_ids']} (make it with tools/qc/entrapment_ids.py, "
                 "or set it to \"\" to train without an entrapment check)")
    os.makedirs(cfg["workdir"], exist_ok=True)
    if a.step in ("panel", "all"):
        shutil.copy(a.config, os.path.join(cfg["workdir"], "config_used.json"))
    try:
        if a.step == "slurm":
            step_slurm(cfg, a.config)
        if a.step in ("panel", "all"):
            step_panel(cfg)
        if a.step in ("dump", "all"):
            step_dump(cfg, a.index)
        if a.step in ("train", "all"):
            step_train(cfg)
        if a.step in ("test", "all"):
            step_test(cfg)
        if a.step in ("reference", "all"):
            step_reference(cfg)
    except RuntimeError as e:
        sys.exit(f"error: {e}")


if __name__ == "__main__":
    main()
