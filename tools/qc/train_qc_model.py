#!/usr/bin/env python3
"""Train the frozen QC network on labelled runs and write it as a .fdqc file for `fastdia qc --model`.

    python tools/qc/train_qc_model.py --data train/*.npz [--test-runs RUN_A RUN_B | --test-frac 0.2] \
        --label "HeLa-QC Exploris 480 250pg" --out hela_qc.fdqc

A small multilayer perceptron (default 64-32 ReLU units, one logit out), class-balanced logistic loss,
Adam, written in numpy (no GPU needed; ~20 M candidates train in minutes to an hour on a workstation).
The split is by run, so the test runs show how the model does on a run it never saw. The test report gives,
per test run, the IDs at 1 % FDR that the frozen model reaches with fastdia's rule (best candidate per
precursor, target-decoy q-values) next to the number of labelled precursors.

The model records its training runs and labels. It has no entrapment result yet: run fastdia qc with it on
an entrapment library and record the result with tools/qc/add_reference.py --set entrapment=... before
trusting its q-values (docs/goals.md R7a, R12).
"""
import argparse
import datetime
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qc_common import EXCLUDED_FEATURES, require  # noqa: E402


def load(paths, np, test, neg_ratio, rng):
    """Concatenate the runs. In training runs, keep at most neg_ratio x positives negatives (random), so hundreds
    of runs fit in memory; test runs are kept whole (their ID count needs every decoy)."""
    Xs, ys, precs, decoys, runs, names = [], [], [], [], [], None
    for p in paths:
        z = np.load(p, allow_pickle=False)
        f = list(z["features"])
        if names is None:
            names = f
        elif f != names:
            sys.exit(f"error: {p} has different feature columns than {paths[0]} (dumped by another fastdia version?)")
        X, y, r = z["X"], z["y"], str(z["run"])
        keep = np.arange(len(y))
        if neg_ratio > 0 and r not in test:
            pos, neg = np.where(y > 0)[0], np.where(y == 0)[0]
            m = int(neg_ratio * max(1, len(pos)))
            if len(neg) > m:
                neg = np.sort(rng.choice(neg, m, replace=False))
            keep = np.sort(np.concatenate([pos, neg]))
        Xs.append(X[keep]); ys.append(y[keep]); precs.append(z["prec"][keep]); decoys.append(z["decoy"][keep])
        runs.append(np.full(len(keep), r, dtype=object))
    return (np.concatenate(Xs), np.concatenate(ys).astype(np.float32), np.concatenate(precs), np.concatenate(decoys),
            np.concatenate(runs), names)


def run_names(paths, np):
    return [str(np.load(p, allow_pickle=False)["run"]) for p in paths]


class Mlp:
    def __init__(self, sizes, rng, np):
        self.np = np
        self.W = [rng.normal(0, np.sqrt(2.0 / a), size=(b, a)).astype(np.float32) for a, b in zip(sizes[:-1], sizes[1:])]
        self.b = [np.zeros(b, dtype=np.float32) for b in sizes[1:]]
        self.m = [np.zeros_like(w) for w in self.W + self.b]
        self.v = [np.zeros_like(w) for w in self.W + self.b]
        self.t = 0

    def forward(self, X):
        np = self.np
        acts = [X]
        h = X
        for k, (W, b) in enumerate(zip(self.W, self.b)):
            h = h @ W.T + b
            if k < len(self.W) - 1:
                h = np.maximum(h, 0)
            acts.append(h)
        return acts

    def logit(self, X, batch=65536):
        return self.np.concatenate([self.forward(X[i:i + batch])[-1][:, 0] for i in range(0, len(X), batch)])

    def step(self, X, y, w, lr, l2):
        np = self.np
        acts = self.forward(X)
        z = acts[-1][:, 0]
        p = 1 / (1 + np.exp(-np.clip(z, -30, 30)))
        g = ((p - y) * w)[:, None].astype(np.float32)  # d loss / d logit, weights sum to 1 per batch
        gW, gb = [None] * len(self.W), [None] * len(self.W)
        for k in range(len(self.W) - 1, -1, -1):
            gW[k] = g.T @ acts[k] + l2 * self.W[k]
            gb[k] = g.sum(0)
            if k:
                g = (g @ self.W[k]) * (acts[k] > 0)
        self.t += 1
        b1, b2, eps = 0.9, 0.999, 1e-8
        for i, (par, grad) in enumerate(zip(self.W + self.b, gW + gb)):
            self.m[i] = b1 * self.m[i] + (1 - b1) * grad
            self.v[i] = b2 * self.v[i] + (1 - b2) * grad * grad
            mh = self.m[i] / (1 - b1 ** self.t)
            vh = self.v[i] / (1 - b2 ** self.t)
            par -= (lr * mh / (np.sqrt(vh) + eps)).astype(np.float32)


def ids_at(score, prec, decoy, np, fdr=0.01):
    """fastdia's rule: best candidate per precursor, then target-decoy q-values over those."""
    pd = require("pandas", "train_qc_model.py")
    d = pd.DataFrame({"s": score, "p": prec, "d": decoy}).sort_values("s", ascending=False)
    best = d.drop_duplicates("p")
    dec = best["d"].values.astype(float)
    fdp = np.cumsum(dec) / np.maximum(1, np.cumsum(1 - dec))
    q = np.minimum.accumulate(fdp[::-1])[::-1]
    return int(((q <= fdr) & (dec == 0)).sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", nargs="+", required=True, help=".npz files from make_training_set.py (globs ok)")
    ap.add_argument("--test-runs", nargs="*", default=None, help="runs held out for testing")
    ap.add_argument("--test-frac", type=float, default=0.2, help="share of runs held out when --test-runs is absent")
    ap.add_argument("--hidden", default="64,32", help="hidden layer widths (default 64,32)")
    ap.add_argument("--epochs", type=int, default=20)
    ap.add_argument("--batch", type=int, default=4096)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--l2", type=float, default=1e-5)
    ap.add_argument("--neg-ratio", type=float, default=5.0,
                    help="negatives kept per positive in each training run (random; 0 = all). Default 5")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--label", default="HeLa-QC", help="name stored in the model (shown by fastdia qc)")
    ap.add_argument("--note", default="", help="free text stored in the model (instrument, load, gradient, labels)")
    ap.add_argument("--out", required=True, help="model file (.fdqc)")
    a = ap.parse_args()
    np = require("numpy", "train_qc_model.py")

    paths = sorted({p for pat in a.data for p in (glob.glob(pat) or [pat])})
    rng = np.random.default_rng(a.seed)
    runs = sorted(set(run_names(paths, np)))
    if a.test_runs is not None:
        test = set(a.test_runs)
    else:
        n_test = max(1, int(round(a.test_frac * len(runs)))) if len(runs) > 1 else 0
        test = set(rng.permutation(runs)[:n_test])
    X, y, prec, decoy, run, names = load(paths, np, test, a.neg_ratio, rng)
    keep_cols = [j for j, n in enumerate(names) if n not in EXCLUDED_FEATURES]
    X[~np.isfinite(X)] = np.nan
    mean = np.nanmean(X, axis=0)
    bad = np.isnan(X)
    X[bad] = np.take(mean, np.where(bad)[1])
    del bad
    sd = X.std(axis=0)
    keep_cols = [j for j in keep_cols if sd[j] > 1e-8]  # constant columns: score groups switched off in fastdia
    names = [names[j] for j in keep_cols]
    Z = X[:, keep_cols]
    del X
    mean, sd = mean[keep_cols], sd[keep_cols]
    Z -= mean
    Z /= sd

    is_test = np.array([r in test for r in run])
    tr = np.where(~is_test)[0]
    if len(tr) == 0:
        sys.exit("error: no training runs left")
    npos = y[tr].sum()
    w = np.where(y > 0, 0.5 / max(1, npos), 0.5 / max(1, len(tr) - npos)).astype(np.float32)

    sizes = [Z.shape[1]] + [int(h) for h in a.hidden.split(",") if h] + [1]
    net = Mlp(sizes, rng, np)
    print(f"{len(runs)} runs ({len(test)} test), {len(tr)} training candidates ({int(npos)} positive), "
          f"{Z.shape[1]} features, layers {sizes}")

    def loss(idx):
        z = net.logit(Z[idx])
        return float(np.mean(np.logaddexp(0, -z) * y[idx] + np.logaddexp(0, z) * (1 - y[idx])))

    for ep in range(a.epochs):
        order = rng.permutation(tr)
        for i in range(0, len(order), a.batch):
            b = order[i:i + a.batch]
            wb = w[b] / w[b].sum()
            net.step(Z[b], y[b], wb, a.lr, a.l2)
        msg = f"epoch {ep + 1}: train loss {loss(tr[:200000]):.4f}"
        if is_test.any():
            msg += f", test loss {loss(np.where(is_test)[0][:200000]):.4f}"
        print(msg)

    report = []
    for r in sorted(test):
        idx = np.where(run == r)[0]
        s = net.logit(Z[idx])
        n_ids = ids_at(s, prec[idx], decoy[idx], np)
        n_lab = len(set(prec[idx][y[idx] > 0]))
        report.append(f"{r}:{n_ids}/{n_lab}")
        print(f"test run {r}: {n_ids} precursors at 1% FDR (frozen model), {n_lab} labelled positives in the panel")

    info = [f"label={a.label}",
            f"created={datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
            "trainer=tools/qc/train_qc_model.py",
            f"training_runs={len(runs) - len(test)}",
            f"training_run_names={','.join(r for r in runs if r not in test)}",
            f"test_runs={' '.join(report)}",
            f"candidates={len(tr)} positives={int(npos)}",
            f"layers={'-'.join(map(str, sizes))} epochs={a.epochs} lr={a.lr} seed={a.seed} neg_ratio={a.neg_ratio}"]
    if a.note:
        info.append(f"note={a.note}")
    with open(a.out, "w") as o:
        o.write("fastdia-qc-model 1\n")
        for kv in info:
            o.write(f"info {kv}\n")
        o.write(f"features {len(names)}\n")
        for n, m_, s_ in zip(names, mean, sd):
            o.write(f"{n} {m_:.9g} {s_:.9g}\n")
        o.write(f"layers {len(net.W)}\n")
        for k, (W, b) in enumerate(zip(net.W, net.b)):
            o.write(f"layer {W.shape[1]} {W.shape[0]} {'relu' if k < len(net.W) - 1 else 'linear'}\n")
            for row in W:
                o.write(" ".join(f"{v:.9g}" for v in row) + "\n")
            o.write(" ".join(f"{v:.9g}" for v in b) + "\n")
        o.write("end\n")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
