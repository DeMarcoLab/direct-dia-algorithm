#!/usr/bin/env python3
"""Train and test the library-to-spectrum matching networks, from one config file (docs/match-network.md).

    python tools/match/match.py init  match.json     write an example config to edit
    python tools/match/match.py check match.json     look for problems before anything long starts
    python tools/match/match.py all   match.json     extract, train, test, rules

Steps (run again after a stop: finished runs are skipped):
  extract  training runs: raw signal of every reported precursor, and of a sample of decoys
  train    for each kind in "networks" (set, graph), two networks, each on one half of the peptides
           -> <workdir>/model/match.pt and graph.pt
  test     test runs: every precursor of the library, scored by the network that never saw its peptide; fastdia's own
           target-decoy q-values; compared with the label reports and with fastdia -> <workdir>/test_summary.tsv;
           the graph network against the set network -> <workdir>/compare.tsv
  rules    changes one thing in the input at a time and counts what is still found -> <workdir>/rules.tsv
  score    one new run:  match.py score match.json --run FILE.mzML --library FILE.fdlib --out REPORT.tsv [--network graph]
"""
import argparse
import concurrent.futures
import fnmatch
import glob
import json
import os
import random
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "qc"))
from qc_common import read_report, require, run_name  # noqa: E402

np = require("numpy", "match.py")
pd = require("pandas", "match.py")

EXAMPLE = {
    "fastdia_match": "fastdia-match.exe",
    "fastdia": "",
    "workdir": "match_work",
    "samples": [
        {"name": "HeLa", "role": "train", "library": "human_ath.fdlib", "entrapment_fasta": "arabidopsis.fasta",
         "runs": ["hela/*.mzML"], "labels": ["hela/report.parquet", "hela/*_Report.tsv"]},
        {"name": "mouse_oocytes", "role": "test", "library": "mouse_ath.fdlib", "entrapment_fasta": "arabidopsis.fasta",
         "runs": ["mouse/*.mzML"], "labels": []},
    ],
    "networks": ["set", "graph"],
    "test_runs": [],
    "test_fraction": 0.1,
    "max_test_runs_per_sample": 5,
    "label_mode": "consensus",
    "label_q": 0.01,
    "rt_tolerance": 0.3,
    "threads": 16,
    "jobs": 2,
    "decoys_random": 20000,
    "decoys_hard": 20000,
    "keep_signal": False,
    "train": {"device": "auto", "rows_total": 60000000, "max_epochs": 30, "batch": 2048, "lr": 0.001, "width": 128,
              "layers": 3, "shuffled_share": 0.5, "shuffled_weight": 0.2, "shard_gb": 4, "seed": 1, "start_from": ""},
}


def log(msg):
    print(time.strftime("%H:%M:%S ") + msg, flush=True)


# ---------------------------------------------------------------- config

def load_config(path):
    with open(path, encoding="utf-8-sig") as f:
        cfg = json.load(f)
    unknown = [k for k in cfg if k not in EXAMPLE] + ["train." + k for k in cfg.get("train", {}) if k not in EXAMPLE["train"]]
    if unknown:
        sys.exit(f"error: {path}: unknown settings {unknown}")
    out = {**EXAMPLE, **cfg, "train": {**EXAMPLE["train"], **cfg.get("train", {})}}
    base = os.path.dirname(os.path.abspath(path))
    full = lambda p: p if not p or os.path.isabs(p) else os.path.join(base, p)  # noqa: E731
    for k in ("workdir", "fastdia_match", "fastdia"):
        out[k] = full(out[k])
    for k in ("fastdia_match", "fastdia"):
        if os.name == "nt" and out[k] and not os.path.exists(out[k]) and os.path.exists(out[k] + ".exe"):
            out[k] += ".exe"
    out["train"]["start_from"] = full(out["train"]["start_from"])
    if not out["networks"] or len(set(out["networks"])) != len(out["networks"]) or set(out["networks"]) - {"set", "graph"}:
        sys.exit('error: networks must be ["set"], ["graph"] or ["set", "graph"]')
    if out["train"]["start_from"] and len(out["networks"]) > 1:
        sys.exit("error: train.start_from goes on from one kind of network; name only that kind in networks")
    names = [s.get("name") for s in out["samples"]]
    if len(set(names)) != len(names) or not all(n and re.fullmatch(r"[\w.-]+", n) for n in names):
        sys.exit("error: every sample needs its own name (letters, digits, _ - .)")
    for s in out["samples"]:
        if s.get("role") not in ("train", "test"):
            sys.exit(f"error: sample {s['name']}: role must be train or test")
        s["library"] = full(s.get("library", ""))
        s["entrapment_fasta"] = full(s.get("entrapment_fasta", ""))
        s["runs"] = [full(p) for p in s.get("runs", [])]
        s["labels"] = [full(p) for p in s.get("labels", [])]
    return out


def expand(patterns):
    return sorted({p for pat in patterns for p in (glob.glob(pat) or ([pat] if os.path.exists(pat) else []))})


def folder(cfg, *parts):
    d = os.path.join(cfg["workdir"], *parts)
    os.makedirs(d, exist_ok=True)
    return d


class Run:
    def __init__(self, sample, path):
        self.sample, self.path, self.name = sample, path, run_name(path)
        self.id = f"{sample['name']}.{self.name}"


def split_runs(cfg):
    """(training runs, test runs). Test runs of a training sample are held out completely. Drawn once, kept in split.json."""
    runs = []
    for s in cfg["samples"]:
        files = expand(s["runs"])
        if not files:
            sys.exit(f"error: sample {s['name']}: no runs match {s['runs']}")
        runs += [Run(s, f) for f in files]
    ids = [r.id for r in runs]
    if len(set(ids)) != len(ids):
        sys.exit(f"error: two runs of one sample share a file name: {sorted({i for i in ids if ids.count(i) > 1})[:5]}")
    f = os.path.join(folder(cfg), "split.json")
    old = json.load(open(f)) if os.path.exists(f) else {}
    rnd, test = random.Random(cfg["train"]["seed"]), set()
    for s in cfg["samples"]:
        mine = [r for r in runs if r.sample is s]
        named = [r.id for r in mine if any(fnmatch.fnmatch(r.name, p) for p in cfg["test_runs"])]
        known = [r.id for r in mine if old.get(r.id) == "test"]
        cap = max(1, cfg["max_test_runs_per_sample"])
        if s["role"] == "test":
            test.update(known or named or sorted(rnd.sample([r.id for r in mine], min(cap, len(mine)))))
        elif known or named:
            test.update(set(known) | set(named))
        elif not cfg["test_runs"] and not any(r.id in old for r in mine) and len(mine) > 1:
            test.update(rnd.sample([r.id for r in mine], min(cap, max(1, round(cfg["test_fraction"] * len(mine))))))
    both = [i for i in named_conflicts(old, test)]
    if both:
        sys.exit(f"error: {both[:3]} were training runs before and are test runs now; use a new workdir")
    now = {r.id: "test" if r.id in test else ("train" if r.sample["role"] == "train" else "unused") for r in runs}
    with open(f, "w") as o:
        json.dump({**old, **now}, o, indent=1)
    return [r for r in runs if now[r.id] == "train"], [r for r in runs if now[r.id] == "test"]


def named_conflicts(old, test):
    return sorted(i for i in test if old.get(i) == "train")


# ---------------------------------------------------------------- labels

def report_tool(path):
    if path.endswith(".parquet"):
        return "DIA-NN"
    with open(path, encoding="utf-8-sig") as f:
        head = f.readline()
    return "Spectronaut" if "EG.PrecursorId" in head else "DIA-NN" if "Precursor.Id" in head else "fastdia"


def label_path(cfg, run):
    return os.path.join(folder(cfg, "labels"), run.id + ".tsv")


def make_labels(cfg, runs):
    """One small table per run (precursor_id, rt). With several tools, 'consensus' keeps what all of them report."""
    for s in cfg["samples"]:
        mine = [r for r in runs if r.sample is s and not os.path.exists(label_path(cfg, r))]
        files = expand(s["labels"])
        if s["labels"] and not files:
            sys.exit(f"error: sample {s['name']}: no label reports match {s['labels']}")
        if not mine or not files:
            continue
        tools = {}
        for f in files:
            tool = report_tool(f)
            log(f"{s['name']}: reading {tool} report {f}")
            t = read_report(f, cfg["label_q"])
            t = t[t["run"].isin([r.name for r in mine])]
            if len(t) and t["rt"].isna().all():
                sys.exit(f"error: {f} has no retention times; in Spectronaut add EG.ApexRT to the report and export again")
            tools.setdefault(tool, []).append(t.dropna(subset=["rt"]))
        for r in mine:
            per = []
            for tool, parts in tools.items():
                t = pd.concat(parts, ignore_index=True)
                t = t[t["run"] == r.name].drop_duplicates("precursor_id").set_index("precursor_id")["rt"]
                if len(t):
                    per.append(t.rename(tool))
            if not per:
                log(f"  warning: no labels for run {r.name}")
                continue
            join = pd.concat(per, axis=1, join="inner" if cfg["label_mode"] == "consensus" else "outer")
            if len(per) > 1:  # the tools must mean the same peak
                join = join[(join.max(axis=1) - join.min(axis=1)) <= cfg["rt_tolerance"]]
            out = join.median(axis=1).rename("rt").rename_axis("precursor_id").reset_index()
            out.to_csv(label_path(cfg, r), sep="\t", index=False)


# ---------------------------------------------------------------- running the programs

def call(cmd, logfile):
    with open(logfile, "w") as f:
        r = subprocess.run([str(c) for c in cmd], stdout=subprocess.PIPE, stderr=f, text=True)
    if r.returncode:
        with open(logfile, errors="replace") as f:
            raise RuntimeError(f"{os.path.basename(str(cmd[0]))} failed ({r.returncode}), see {logfile}\n{f.read()[-1500:]}")
    return r.stdout


def is_extracted(cfg, prefix):
    from match_data import ION_FORMAT
    if not os.path.exists(prefix + ".json"):
        return False
    with open(prefix + ".json") as f:
        return "graph" not in cfg["networks"] or json.load(f)["format"] >= ION_FORMAT


def extract_run(cfg, run, prefix, train, seed=1):
    if is_extracted(cfg, prefix):
        return False
    if os.path.exists(prefix + ".json"):  # from before the graph network; written last, so remove it first
        os.remove(prefix + ".json")
    cmd = [cfg["fastdia_match"], "extract", "--lib", run.sample["library"], "--run", run.path, "--out", prefix,
           "--threads", cfg["threads"]]
    if run.sample["entrapment_fasta"]:
        cmd += ["--entrapment-fasta", run.sample["entrapment_fasta"]]
    if os.path.exists(label_path(cfg, run)):
        cmd += ["--labels", label_path(cfg, run)]
    if train:
        cmd += ["--train", 1, "--decoys-random", cfg["decoys_random"], "--decoys-hard", cfg["decoys_hard"], "--seed", seed]
    call(cmd, os.path.join(folder(cfg, "logs"), f"extract.{run.id}.log"))
    return True


def step_extract(cfg):
    train, _ = split_runs(cfg)
    make_labels(cfg, train)
    usable = [r for r in train if os.path.exists(label_path(cfg, r))]
    if not usable:
        sys.exit("error: no training run has labels")
    d, t0, failed = folder(cfg, "train"), time.time(), []
    log(f"extract: {len(usable)} training runs, {cfg['jobs']} at a time")
    with concurrent.futures.ThreadPoolExecutor(cfg["jobs"]) as pool:
        jobs = {pool.submit(extract_run, cfg, r, os.path.join(d, r.id), True, k + 1): r for k, r in enumerate(usable)}
        for k, j in enumerate(concurrent.futures.as_completed(jobs)):
            r = jobs[j]
            try:
                done = "done" if j.result() else "done before"
                info = json.load(open(os.path.join(d, r.id + ".json")))
                log(f"  [{k + 1}/{len(jobs)}] {r.id}: {done}, {info['rows']} peaks, {info['labels_in_library']} of "
                    f"{info['labels_given']} labels in the library ({time.time() - t0:.0f} s)")
                if info["labels_in_library"] < 0.5 * info["labels_given"]:
                    log("    warning: under half of the labels are in the library: other FASTA, digest or modifications?")
            except RuntimeError as e:
                failed.append(r.id)
                log(f"  [{k + 1}/{len(jobs)}] {r.id}: {e}")
    if len(failed) == len(usable):
        sys.exit("error: every extraction failed")
    if failed:
        log(f"warning: continuing without {len(failed)} failed runs: {failed[:5]}")


# ---------------------------------------------------------------- training

def pick_device(cfg):
    import torch
    want = cfg["train"]["device"]
    if want == "auto":
        want = "cuda" if torch.cuda.is_available() else "cpu"
    dev = torch.device(want)
    log("device: " + (torch.cuda.get_device_name(dev) if dev.type == "cuda" else f"CPU, {torch.get_num_threads()} threads"))
    return dev


METHOD = {"set": "network", "graph": "graph network"}  # as named in the result tables


def model_file(cfg, kind):
    return os.path.join(folder(cfg, "model"), {"set": "match.pt", "graph": "graph.pt"}[kind])


def load_nets(path, device, kind):
    import torch
    from match_net import NETWORKS
    if not os.path.exists(path):
        sys.exit(f"error: {path} not found; run the train step first")
    ck = torch.load(path, map_location=device, weights_only=True)
    if ck.get("kind", "set") != kind:
        sys.exit(f"error: {path} holds a {ck.get('kind', 'set')} network, not a {kind} network")
    nets = []
    for sd in ck["nets"]:
        n = NETWORKS[kind](**ck["args"]).to(device)
        n.load_state_dict(sd)
        nets.append(n.eval())
    return nets, ck


def found_at_1pct(score, y):
    """Share of the true peaks that score above all but 1 % as many false ones."""
    from match_data import qvalues
    q = qvalues(score, (y == 0).astype(np.int8))
    return float((q[y == 1] <= 0.01).mean()) if (y == 1).any() else 0.0


def step_train(cfg):
    for kind in cfg["networks"]:
        train_kind(cfg, kind)


def train_kind(cfg, kind):
    torch = require("torch", "the matching network")
    import torch.nn.functional as nnf
    from match_data import TrainingSet
    from match_net import NETWORKS, augment, autocast, decode, learning_rate, shuffle_prediction
    T = cfg["train"]
    if os.path.exists(model_file(cfg, kind)):
        log(f"train: {model_file(cfg, kind)} exists; delete it to train again")
        return
    train, _ = split_runs(cfg)
    prefixes = [os.path.join(folder(cfg, "train"), r.id) for r in train]
    prefixes = [p for p in prefixes if is_extracted(cfg, p)]
    if not prefixes:
        sys.exit("error: nothing extracted; run the extract step first")
    torch.manual_seed(T["seed"])
    dev = pick_device(cfg)
    data = TrainingSet(prefixes, cfg["rt_tolerance"], T["shard_gb"], T["seed"])
    if data.positives < 100:
        sys.exit(f"error: only {data.positives} labelled peaks matched a candidate; check the labels and rt_tolerance")
    epochs = max(1, min(T["max_epochs"], round(T["rows_total"] / data.n)))
    steps = epochs * (data.n // T["batch"] + 1)
    log(f"train the {METHOD[kind]}: {len(prefixes)} runs, {data.positives} true and {data.n - data.positives} false peaks, {epochs} epochs")
    nets = [NETWORKS[kind](d=T["width"], layers=T["layers"]).to(dev) for _ in range(2)]
    if T["start_from"]:  # fine-tuning: halves stay the same, so each network goes on with the peptides it knows
        nets, ck = load_nets(T["start_from"], dev, kind)
        log(f"starting from {T['start_from']} ({ck['note']})")
    opt = [torch.optim.AdamW(n.parameters(), T["lr"], weight_decay=0.01) for n in nets]
    log(f"  2 networks of {sum(p.numel() for p in nets[0].parameters())} parameters")

    def tensors(b):
        return [torch.from_numpy(v).to(dev, non_blocking=True) for v in b]

    vx, vs, vy, vh = data.validation()
    best, best_loss, step, history, t0 = [None, None], [float("inf")] * 2, 0, [], time.time()
    for ep in range(epochs):
        seen_rows, tot = 0, 0.0
        for n in nets:
            n.train()
        for b in data.epoch(ep, T["batch"]):
            x, sc, y, half = tensors(b)
            lr = learning_rate(step, steps, T["lr"])
            step += 1
            for k, net in enumerate(nets):
                m = half != k
                if int(m.sum()) < 2:
                    continue
                s, t = augment(decode(x[m], sc[m])), y[m]
                # Every step, some true peaks are also shown with their predicted intensities shuffled, and the real
                # pairing must score higher. This is what makes the network read the library. It is a comparison and
                # not a "wrong" label, because a shuffled prediction can still be close to the real one.
                pos = torch.nonzero(t == 1).squeeze(1)
                pos = pos[torch.rand(len(pos), device=dev) < T["shuffled_share"]]
                wrong = shuffle_prediction({a: v[pos] for a, v in s.items()})
                with autocast(dev):
                    out = net({a: torch.cat([v, wrong[a]]) for a, v in s.items()})
                loss = nnf.binary_cross_entropy_with_logits(out[:len(t)], t)
                if len(pos):
                    loss = loss + T["shuffled_weight"] * nnf.softplus(out[len(t):] - out[pos]).mean()
                opt[k].param_groups[0]["lr"] = lr
                opt[k].zero_grad(set_to_none=True)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0)
                opt[k].step()
                if step % 20 == 0:
                    tot += float(loss.detach())
                    seen_rows += 1
        row = {"epoch": ep + 1, "train_loss": tot / max(1, seen_rows), "minutes": (time.time() - t0) / 60}
        for k, net in enumerate(nets):
            m = vh != k  # validation peptides of the half this network may see; it is never judged on the other half
            p = predict(net, vx[m], vs[m], dev)
            v = float(nnf.binary_cross_entropy_with_logits(torch.from_numpy(p), torch.from_numpy(vy[m])))
            row[f"val_loss_{k}"], row[f"val_found_{k}"] = v, found_at_1pct(p, vy[m])
            if v < best_loss[k]:
                best_loss[k] = v
                best[k] = {a: w.detach().cpu().clone() for a, w in net.state_dict().items()}
        if not np.isfinite(row["val_loss_0"] + row["val_loss_1"]):
            sys.exit("error: training diverged; lower train.lr")
        history.append(row)
        pd.DataFrame(history).to_csv(os.path.join(folder(cfg, "model"), "history.tsv" if kind == "set" else f"history_{kind}.tsv"), sep="\t", index=False)
        log(f"  epoch {ep + 1}/{epochs}: loss {row['train_loss']:.4f}, validation {row['val_loss_0']:.4f} / {row['val_loss_1']:.4f}, "
            f"finds {100 * row['val_found_0']:.1f} / {100 * row['val_found_1']:.1f} % of the true peaks at 1 % false")
    torch.save({"kind": kind, "args": nets[0].args, "nets": best, "note": f"trained on {len(prefixes)} runs of "
                + ", ".join(sorted({r.sample['name'] for r in train})), "runs": [os.path.basename(p) for p in prefixes]},
               model_file(cfg, kind))
    log(f"wrote {model_file(cfg, kind)} ({(time.time() - t0) / 60:.1f} min)")


# ---------------------------------------------------------------- scoring

def predict(net, signal, scalars, dev, change=None, batch=8192):
    import torch
    from match_net import autocast, decode
    net.eval()
    out = np.empty(len(scalars), np.float32)
    with torch.inference_mode():
        for a in range(0, len(out), batch):
            x = torch.from_numpy(np.array(signal[a:a + batch])).to(dev)
            s = decode(x, torch.from_numpy(scalars[a:a + batch]).to(dev))
            with autocast(dev):
                out[a:a + batch] = net(change(s) if change else s).cpu().numpy()
    return out


def score_extract(nets, e, dev, change=None):
    """Each row is scored by the network that did not train on its peptide. The two networks' scores are then put on one
    scale by their decoys: 0 = the median decoy precursor, 1 = the decoy that 0.5 % of the decoys beat.
    Returns (scores on that scale, the networks' own scores)."""
    from match_data import best_per_precursor, half_of
    rows, sc, chunk = e.rows, e.scalars(), 1 << 18
    half, raw = half_of(rows["fold"]), np.zeros(len(rows), np.float32)
    for a in range(0, len(rows), chunk):
        x = np.asarray(e.signal[a:a + chunk])
        for k, net in enumerate(nets):
            m = np.flatnonzero(half[a:a + chunk] == k)
            raw[a + m] = predict(net, x[m], sc[a + m], dev, change)
    out = np.zeros_like(raw)
    for k in range(len(nets)):
        m = np.flatnonzero(half == k)
        b = best_per_precursor(rows[m], raw[m])
        d = raw[m][b][rows["decoy"][m][b] == 1]
        if len(d) < 200:
            raise RuntimeError(f"{e.prefix}: only {len(d)} decoys with a candidate peak; too few to set a score threshold")
        lo, hi = np.quantile(d, [0.5, 0.995])
        out[m] = (raw[m] - lo) / max(hi - lo, 1e-6)
    return out, raw


def score_run(cfg, nets, dev, run, prefix, report):
    """`seconds` leaves out the extraction, which the networks share."""
    from match_data import Extract
    t0 = time.time()
    e = Extract(prefix)
    score_extract(nets, e, dev)[0].astype("<f4").tofile(prefix + ".scores.bin")
    e.close()
    out = call([cfg["fastdia_match"], "report", "--lib", run.sample["library"], "--in", prefix, "--scores", prefix + ".scores.bin",
                "--run-name", run.name, "--out", report], os.path.join(folder(cfg, "logs"), f"report.{run.id}.log"))
    return {**json.loads(out), "seconds": round(time.time() - t0, 1)}, e.info


def fnv_mix(s):
    """match_hash() of src/match_io.cpp."""
    mask, h = (1 << 64) - 1, 1469598103934665603
    for ch in s.encode():
        h = ((h ^ ch) * 1099511628211) & mask
    h ^= h >> 33
    h = (h * 0xff51afd7ed558ccd) & mask
    h ^= h >> 33
    h = (h * 0xc4ceb9fe1a85ec53) & mask
    return h ^ (h >> 33)


def peptide_hashes(precursor_ids):
    strip = lambda p: re.sub(r"\(.*?\)|\d+$", "", p).replace("I", "L")  # noqa: E731
    return np.array([fnv_mix(strip(p)) for p in precursor_ids], dtype=np.uint64)


def library_peptides(cfg, library):
    f = os.path.join(folder(cfg, "peptides"), os.path.basename(library) + ".bin")
    if not os.path.exists(f):
        call([cfg["fastdia_match"], "peptides", "--lib", library, "--out", f + ".part"], os.path.join(folder(cfg, "logs"), "peptides.log"))
        os.replace(f + ".part", f)
    return np.fromfile(f, dtype="<u8")


def accessions(fasta):
    out = set()
    with open(fasta, encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                tok = ln[1:].split()[0].split("|")
                out.add(tok[1] if len(tok) > 2 else tok[0])
    return out


def judge(cfg, run, report, info, train_peptides):
    """A fastdia-style report against the entrapment proteome and the labels of the run."""
    r = pd.read_csv(report, sep="\t")
    r = r[(r["decoy"] == 0) & (r["qvalue"] <= 0.01)]
    row = {"precursors": len(r)}
    if run.sample["entrapment_fasta"] and info["entrapment_targets"]:
        foreign = accessions(run.sample["entrapment_fasta"])
        prots = r["proteins"].fillna("").map(lambda p: [t.split("|")[1] if t.count("|") > 1 else t for t in p.split(";")])
        n = int(prots.map(lambda p: bool(p) and all(t in foreign for t in p)).sum())
        ratio = info["entrapment_targets"] / max(1, info["sample_targets"])
        row["entrapment_found"] = n
        row["real_error_percent"] = round(100 * n * (1 + 1 / ratio) / max(1, len(r)), 2)
    if os.path.exists(label_path(cfg, run)):
        lab = pd.read_csv(label_path(cfg, run), sep="\t")
        h = peptide_hashes(lab["precursor_id"])
        inlib = np.isin(h, library_peptides(cfg, run.sample["library"]))
        lab, h = lab[inlib], h[inlib]
        rt = lab["precursor_id"].map(r.drop_duplicates("precursor_id").set_index("precursor_id")["rt_obs"])
        ok = ((rt - lab["rt"]).abs() <= cfg["rt_tolerance"]).to_numpy()
        shared = np.isin(h, train_peptides)
        row["labels"] = len(lab)
        row["labels_found_percent"] = round(100 * ok.mean(), 1) if len(lab) else None
        # the test of the principle: peptides that exist in the training species' FASTA against peptides that do not
        row["labels_only_in_this_species"] = int((~shared).sum())
        row["found_percent_shared"] = round(100 * ok[shared].mean(), 1) if shared.any() else None
        row["found_percent_only_in_this_species"] = round(100 * ok[~shared].mean(), 1) if (~shared).any() else None
        row["at_another_peak"] = int((rt.notna().to_numpy() & ~ok).sum())
    return row


def step_test(cfg):
    _, test = split_runs(cfg)
    if not test:
        sys.exit("error: no test runs")
    make_labels(cfg, test)
    dev = pick_device(cfg)
    models = {kind: load_nets(model_file(cfg, kind), dev, kind)[0] for kind in cfg["networks"]}
    train_libs = {s["library"] for s in cfg["samples"] if s["role"] == "train"}
    train_peptides = np.unique(np.concatenate([library_peptides(cfg, lib) for lib in train_libs]))
    d, table, failed = folder(cfg, "test"), [], []
    for k, run in enumerate(test):
        p = os.path.join(d, run.id)
        try:
            t0, new = time.time(), []
            extract_run(cfg, run, p, False)
            cut = time.time() - t0
            for kind, nets in models.items():
                rep = p + (".report.tsv" if kind == "set" else f".{kind}.report.tsv")
                made, info = score_run(cfg, nets, dev, run, p, rep)
                new.append({"sample": run.sample["name"], "run": run.name, "method": METHOD[kind], **judge(cfg, run, rep, info, train_peptides),
                            "protein_groups": made["protein_groups"], "seconds": round(cut + made["seconds"], 1)})
            if cfg["fastdia"]:
                rep, t0 = p + ".fastdia.tsv", time.time()
                if not os.path.exists(rep):
                    call([cfg["fastdia"], "search", "--lib", run.sample["library"], "--run", run.path, "--out", rep + ".part",
                          "--threads", cfg["threads"]], os.path.join(folder(cfg, "logs"), f"fastdia.{run.id}.log"))
                    os.replace(rep + ".part", rep)
                new.append({"sample": run.sample["name"], "run": run.name, "method": "fastdia", **judge(cfg, run, rep, info, train_peptides),
                            "seconds": round(time.time() - t0, 1)})
        except RuntimeError as e:
            failed.append(run.id)
            log(f"  [{k + 1}/{len(test)}] {run.id}: {e}")
            continue
        table += new
        for row in new:
            log(f"  [{k + 1}/{len(test)}] {run.id} {row['method']}: {row['precursors']} precursors, real error "
                f"{row.get('real_error_percent', '?')} %, finds {row.get('labels_found_percent', '?')} % of the labels")
        # keep the signal of one run per sample for the rules step; a whole library is several GB
        first = run.id == next(r.id for r in test if r.sample is run.sample and r.id not in failed)
        if not cfg["keep_signal"] and not first:
            for ext in (".x.bin", ".rows.bin", ".json", ".scores.bin"):
                os.remove(p + ext)
        pd.DataFrame(table).to_csv(os.path.join(cfg["workdir"], "test_summary.tsv"), sep="\t", index=False)
    if not table:
        sys.exit("error: every test run failed")
    log(f"wrote {os.path.join(cfg['workdir'], 'test_summary.tsv')}")
    for kind in models:
        bad = [r["run"] for r in table if r["method"] == METHOD[kind] and r.get("real_error_percent", 0) > 1]
        if bad:
            log(f"warning: the real error of the {METHOD[kind]} is above 1 % in {bad}: do not trust its counts there")
    if len(models) == 2:
        compare(cfg, table)


def compare(cfg, table):
    """The graph network against the set network, run by run."""
    by, out = {(r["sample"], r["run"], r["method"]): r for r in table}, []
    for (sample, run, method), a in by.items():
        b = by.get((sample, run, METHOD["graph"]))
        if method != METHOD["set"] or not b:
            continue
        row = {"sample": sample, "run": run}
        for name in ("precursors", "real_error_percent", "labels_found_percent"):
            if name in a and name in b:
                row[name + "_set"], row[name + "_graph"] = a[name], b[name]
        row["graph_gain_percent"] = round(100 * (b["precursors"] / max(1, a["precursors"]) - 1), 1)
        out.append(row)
    t = pd.DataFrame(out)
    t.to_csv(os.path.join(cfg["workdir"], "compare.tsv"), sep="\t", index=False)
    for sample, g in t.groupby("sample", sort=False):
        log(f"  {sample}: the graph network finds more in {int((g['graph_gain_percent'] > 0).sum())} of {len(g)} runs, median "
            f"{g['graph_gain_percent'].median():+.1f} %")
    log(f"wrote {os.path.join(cfg['workdir'], 'compare.tsv')}")


def step_rules(cfg):
    """Same trained networks, one thing changed in the input of targets and decoys alike. Two answers per change:
    how many precursors are still found, and how often a known true peak scores higher with its real input than with the
    changed one (50 % = the network does not care, 100 % = it always notices)."""
    import torch
    from match_data import Extract, example_labels
    from match_net import RULES
    _, test = split_runs(cfg)
    prefixes = [(r, os.path.join(folder(cfg, "test"), r.id)) for r in test]
    prefixes = [(r, p) for r, p in prefixes if os.path.exists(p + ".json")]
    if not prefixes:
        sys.exit("error: no test run is extracted; run the test step first")
    dev = pick_device(cfg)
    models = {kind: load_nets(model_file(cfg, kind), dev, kind)[0] for kind in cfg["networks"]}
    table, seen = [], set()
    for run, p in prefixes:
        if run.sample["name"] in seen:  # one run per sample
            continue
        seen.add(run.sample["name"])
        e = Extract(p)
        # the reported peaks of reported precursors, if the run has labels
        true = np.flatnonzero(example_labels(e.rows, cfg["rt_tolerance"]) == 1)
        for kind, nets in models.items():
            base = unchanged = None
            for name, change in RULES.items():
                if (name == "MS1 removed" and not e.info["has_ms1"]) or (name == "ion numbers shuffled" and kind == "set"):
                    continue
                torch.manual_seed(0)
                s, raw = score_extract(nets, e, dev, change)
                s.astype("<f4").tofile(p + ".rule.bin")
                out = call([cfg["fastdia_match"], "report", "--lib", run.sample["library"], "--in", p, "--scores", p + ".rule.bin",
                            "--run-name", run.name, "--out", p + ".rule.tsv"], os.path.join(folder(cfg, "logs"), f"rules.{run.id}.log"))
                n = json.loads(out)["precursors"]
                if base is None:
                    base, unchanged = n, raw
                row = {"sample": run.sample["name"], "run": run.name, "method": METHOD[kind], "change": name, "precursors": n,
                       "percent_of_unchanged": round(100 * n / max(1, base), 1)}
                if len(true) and name != "nothing changed":
                    row["true_match_preferred_percent"] = round(100 * float((unchanged[true] > raw[true]).mean()), 1)
                table.append(row)
                log(f"  {run.id} {METHOD[kind]}: {name}: {n} precursors ({row['percent_of_unchanged']} %), true match preferred in "
                    f"{row.get('true_match_preferred_percent', '-')} %")
        e.close()
        for ext in (".rule.bin", ".rule.tsv"):
            os.remove(p + ext)
    pd.DataFrame(table).to_csv(os.path.join(cfg["workdir"], "rules.tsv"), sep="\t", index=False)
    log(f"wrote {os.path.join(cfg['workdir'], 'rules.tsv')}")


# ---------------------------------------------------------------- check, score

def step_check(cfg):
    problems = []
    for k in ("fastdia_match", "fastdia"):
        if not cfg[k]:
            continue
        try:
            subprocess.run([cfg[k], "help"], capture_output=True, check=True)
            log(f"{k}: ok")
        except (OSError, subprocess.CalledProcessError) as e:
            problems.append(f"{k}: cannot run {cfg[k]} ({e})")
    try:
        import torch
        if torch.cuda.is_available():
            log(f"PyTorch {torch.__version__}, GPU {torch.cuda.get_device_name(0)}")
        else:
            log(f"PyTorch {torch.__version__}: WARNING, no GPU found; training on the CPU takes many hours")
    except ImportError:
        problems.append("PyTorch is not installed (docs/match-network.md, step 1)")
    for s in cfg["samples"]:
        for what in ("library", "entrapment_fasta"):
            if (s[what] or what == "library") and not os.path.isfile(s[what]):
                problems.append(f"{s['name']}: {what} {s[what] or '(empty)'} not found")
        if not s["entrapment_fasta"]:
            log(f"{s['name']}: no entrapment_fasta, so the real error cannot be measured")
        if s["role"] == "train" and not s["labels"]:
            problems.append(f"{s['name']}: a training sample needs labels")
    log("networks: " + ", ".join(cfg["networks"]))
    if not any(s["role"] == "train" for s in cfg["samples"]):
        problems.append("no sample has the role train")
    if not problems:
        train, test = split_runs(cfg)
        make_labels(cfg, train + test)
        for s in cfg["samples"]:
            a, b = [r for r in train if r.sample is s], [r for r in test if r.sample is s]
            lab = [r for r in a + b if os.path.exists(label_path(cfg, r))]
            n = [sum(1 for _ in open(label_path(cfg, r))) - 1 for r in lab]
            log(f"{s['name']}: {len(a)} training and {len(b)} test runs; {len(lab)} have labels"
                + (f", {int(np.median(n))} precursors each (median)" if n else ""))
            if a and not any(r in lab for r in a):
                names = sorted({r.name for r in a})[:3]
                problems.append(f"{s['name']}: no labels match the run names, e.g. {names} (the mzML and the searched file need the same name)")
        need = 0.2 * len(train) + 20
        free = shutil.disk_usage(cfg["workdir"]).free / 1e9
        log(f"disk: about {need:.0f} GB needed in {cfg['workdir']}, {free:.0f} GB free")
        if free < need:
            problems.append("not enough free disk space")
    if problems:
        sys.exit("problems found:\n  - " + "\n  - ".join(problems))
    log("check passed")


def step_score(cfg, a):
    if not (a.run and a.library and a.out):
        sys.exit("error: score needs --run, --library and --out")
    dev = pick_device(cfg)
    kind = a.network or cfg["networks"][0]
    if kind not in cfg["networks"]:
        sys.exit(f"error: {kind} is not in networks in {a.config}")
    nets, _ = load_nets(model_file(cfg, kind), dev, kind)
    run = Run({"name": "score", "library": os.path.abspath(a.library), "entrapment_fasta": ""}, os.path.abspath(a.run))
    p = os.path.join(folder(cfg, "score"), run.id)
    for ext in (".json", ".x.bin", ".rows.bin"):  # another library may have been used before
        if os.path.exists(p + ext):
            os.remove(p + ext)
    t0 = time.time()
    extract_run(cfg, run, p, False)
    made, _ = score_run(cfg, nets, dev, run, p, os.path.abspath(a.out))
    for ext in (".json", ".x.bin", ".rows.bin", ".scores.bin"):
        os.remove(p + ext)
    log(f"{made['precursors']} precursors, {made['protein_groups']} protein groups at 1 % FDR -> {a.out} ({time.time() - t0:.0f} s)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["init", "check", "extract", "train", "test", "rules", "all", "score"])
    ap.add_argument("config")
    ap.add_argument("--run", help="score: the mzML")
    ap.add_argument("--library", help="score: the .fdlib")
    ap.add_argument("--out", help="score: the report to write")
    ap.add_argument("--network", choices=["set", "graph"], help="score: which network (default: the first in networks)")
    a = ap.parse_args()
    if a.step == "init":
        if os.path.exists(a.config):
            sys.exit(f"error: {a.config} exists")
        with open(a.config, "w") as f:
            json.dump(EXAMPLE, f, indent=2)
        print(f"wrote {a.config}; edit it, then run: python tools/match/match.py check {a.config}")
        return
    cfg = load_config(a.config)
    if a.step == "score":
        return step_score(cfg, a)
    steps = {"check": step_check, "extract": step_extract, "train": step_train, "test": step_test, "rules": step_rules}
    for name in (["check", "extract", "train", "test", "rules"] if a.step == "all" else [a.step]):
        steps[name](cfg)


if __name__ == "__main__":
    main()
