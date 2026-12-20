#!/usr/bin/env python3
"""Check fastdia's C++ AlphaPeptDeep inference against peptdeep itself.

Makes random tryptic-like peptides (carbamidomethyl C, some oxidised M, lengths 7-30, charges 1-4),
predicts RT and b/y fragment intensities with peptdeep (PyTorch) and with `fastdia apd-check`, and
compares them. Run it in the AlphaPeptDeep environment (environment-alphapeptdeep.yml):

    conda run -n fastdia-apd python tools/apd_check.py --fastdia build/fastdia --n 2000

peptdeep also predicts neutral-loss ions of oxidised Met and scales all ions by the largest one;
fastdia predicts b/y ions only, so both are compared scaled to their largest b/y ion (step 4 does the same).

Exits non-zero if any value differs by more than --tol (default 1e-4; intensities are scaled to max 1,
RT is AlphaPeptDeep's normalised RT). The model file comes from tools/apd_weights.py.
"""
import argparse
import os
import random
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _deps import require  # noqa: E402

AAS = "ACDEFGHIKLMNPQRSTVWY"
FRAG_TYPES = ["b_z1", "b_z2", "y_z1", "y_z2"]


def random_peptides(n, seed):
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        L = rng.randint(7, 30)
        s = [rng.choice(AAS) for _ in range(L - 1)] + [rng.choice("KR")]
        # fastdia notation: 'm' = oxidised Met (about a third of the Mets)
        s = ["m" if c == "M" and rng.random() < 0.35 else c for c in s]
        out.append(("".join(s), rng.randint(1, 4)))
    return out


def peptdeep_predict(peps, nce, instrument):
    np = require("numpy", "comparing predictions")
    pd = require("pandas", "comparing predictions")
    from peptdeep.pretrained_models import ModelManager
    mm = ModelManager(device="cpu")
    mm.load_installed_models()
    mm.nce = nce
    mm.instrument = instrument
    mm.verbose = False
    rows = []
    for seq, z in peps:
        mods, sites = [], []
        for i, c in enumerate(seq):
            if c == "C":
                mods.append("Carbamidomethyl@C"); sites.append(str(i + 1))
            elif c == "m":
                mods.append("Oxidation@M"); sites.append(str(i + 1))
        rows.append({"sequence": seq.upper(), "mods": ";".join(mods), "mod_sites": ";".join(sites), "charge": z})
    df = pd.DataFrame(rows)
    df["nAA"] = df["sequence"].str.len()
    df["row"] = np.arange(len(df))
    t = time.time()
    r = mm.predict_all(df, predict_items=["rt", "ms2"], frag_types=FRAG_TYPES, multiprocessing=False)
    dt = time.time() - t
    p = r["precursor_df"].sort_values("row")
    inten = r["fragment_intensity_df"][FRAG_TYPES].to_numpy()
    out = {}
    for _, row in p.iterrows():
        v = inten[int(row.frag_start_idx):int(row.frag_stop_idx)].reshape(-1)
        # peptdeep scales by the largest of all 8 fragment types, including the neutral-loss (modloss)
        # head that fastdia does not run; rescale the b/y part to max 1 as fastdia (and step 4) does
        v = v / v.max() if v.max() > 0 else v
        out[int(row.row)] = (float(row.rt_pred), v)
    return out, dt


def main():
    np = require("numpy", "comparing predictions")
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fastdia", default="build/fastdia")
    ap.add_argument("--model", default=None, help=".fdmodel (default: fastdia's default location)")
    ap.add_argument("--n", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--nce", type=float, default=28.0)
    ap.add_argument("--instrument", default="QE")
    ap.add_argument("--tol", type=float, default=1e-4)
    a = ap.parse_args()
    peps = random_peptides(a.n, a.seed)
    ref, t_ref = peptdeep_predict(peps, a.nce, a.instrument)
    with tempfile.TemporaryDirectory() as d:
        src, dst = os.path.join(d, "in.tsv"), os.path.join(d, "out.tsv")
        with open(src, "w") as f:
            for s, z in peps:
                f.write(f"{s}\t{z}\n")
        cmd = [a.fastdia, "apd-check", "--in", src, "--out", dst, "--nce", str(a.nce), "--instrument", a.instrument]
        if a.model:
            cmd += ["--model", a.model]
        subprocess.run(cmd, check=True)
        got = []
        with open(dst) as f:
            for line in f:
                s, z, rt, v = line.rstrip("\n").split("\t")
                got.append((float(rt), np.array([float(x) for x in v.split(",")])))
    d_rt = max(abs(got[i][0] - ref[i][0]) for i in range(len(peps)))
    # where one side is 0 (peptdeep's 1e-4 cut-off was applied before the rescaling above), the other
    # must be tiny; elsewhere the values must agree to --tol
    d_ms2, d_zero = 0.0, 0.0
    for i in range(len(peps)):
        g, r = got[i][1], ref[i][1]
        both = (g > 0) & (r > 0)
        if both.any():
            d_ms2 = max(d_ms2, float(np.max(np.abs(g[both] - r[both]))))
        if (~both).any():
            d_zero = max(d_zero, float(np.max(np.abs(g[~both] - r[~both]))))
    cos = min(float(np.dot(got[i][1], ref[i][1]) / max(1e-12, np.linalg.norm(got[i][1]) * np.linalg.norm(ref[i][1])))
              for i in range(len(peps)))
    print(f"{len(peps)} peptides: max |RT diff| {d_rt:.2e}, max |intensity diff| {d_ms2:.2e} "
          f"(where one is 0: {d_zero:.1e}), "
          f"min cosine {cos:.6f} (peptdeep {t_ref:.1f} s)")
    if d_rt > a.tol or d_ms2 > a.tol or d_zero > 1e-3:
        sys.exit(f"fastdia's AlphaPeptDeep inference differs from peptdeep by more than {a.tol}")


if __name__ == "__main__":
    main()
