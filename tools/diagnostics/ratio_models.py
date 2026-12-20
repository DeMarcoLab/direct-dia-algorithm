#!/usr/bin/env python3
"""Which model predicts the MS2/MS1 ratio of a peptide best? (Alex, 2026-12-19)

Reads a FASTDIA_DUMP_FEATURES table, takes the best peak of every confident target (q <= 1%, MS1
present), and compares models of ratio = log_area - ms1_log_int by 5-fold cross-validated RMS. Then
reports how far the decoys' and the borderline targets' best peaks sit from each model's prediction
(the separation the classifier would get from the feature).

  python3 tools/diagnostics/ratio_models.py features.tsv
"""
import sys

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold

AA = "ACDEFGHIKLMNPQRSTVWY"


def peptide_terms(prec):
    """prec looks like PEPTM(UniMod:35)IDEK2: sequence then charge."""
    seq, z = prec[:-1], int(prec[-1])
    ox = seq.count("UniMod:35")
    s = seq.replace("(UniMod:35)", "").replace("(UniMod:4)", "")
    comp = [s.count(a) for a in AA]
    nterm = [s[:3].count(a) for a in "DEKRHP"]
    cterm = [s[-3:].count(a) for a in "DEKRHP"]
    return [z == 2, z >= 3, len(s), ox] + comp + nterm + cterm


def main(path):
    d = pd.read_csv(path, sep="\t")
    d = d[(d.is_best == 1) & (d.ms1_log_int > 0)].copy()
    d["ratio"] = d.log_area - d.ms1_log_int
    T = np.array([peptide_terms(p) for p in d.prec], dtype=float)
    base = np.column_stack([T[:, :3], d.mz / 1000.0])
    full = np.column_stack([base, T[:, 3:]])
    conf = ((d.decoy == 0) & (d.qvalue <= 0.01)).to_numpy()
    y = d.ratio.to_numpy()
    models = {
        "linear: charge, length, m/z": (base, lambda: Ridge(alpha=1.0)),
        "linear: + composition, termini, Met-ox": (full, lambda: Ridge(alpha=1.0)),
        "trees: all terms": (full, lambda: HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05)),
    }
    print(f"{conf.sum()} confident targets with MS1; ratio sd {y[conf].std():.3f}")
    border = ((d.decoy == 0) & (d.qvalue > 0.01) & (d.qvalue <= 0.3)).to_numpy()
    dec = (d.decoy == 1).to_numpy()
    for name, (X, make) in models.items():
        pred = np.zeros(len(y))
        idx = np.flatnonzero(conf)
        for tr, te in KFold(5, shuffle=True, random_state=1).split(idx):
            m = make().fit(X[idx[tr]], y[idx[tr]])
            pred[idx[te]] = m.predict(X[idx[te]])
        m = make().fit(X[conf], y[conf])
        pred[~conf] = m.predict(X[~conf])
        res = y - pred
        rms = np.sqrt(np.mean(res[conf] ** 2))
        print(f"{name:42s} CV RMS {rms:.3f} | median |dev| confident {np.median(np.abs(res[conf])):.3f}, "
              f"borderline targets {np.median(np.abs(res[border])):.3f}, decoys {np.median(np.abs(res[dec])):.3f}")


if __name__ == "__main__":
    main(sys.argv[1])
