"""Offline feasibility test for the protein-guided scout search.

Given a finished DIA-NN report and the FASTA it was searched with, estimate:
  * protein recall: of the proteins identified in the full search, how many would be
    found if only the top-k ranked peptides of every protein were searched (scout stage);
  * search-space size: scout library + expand library (all peptides of found proteins),
    as a fraction of the full library.

Proxy assumption: a scout peptide counts as "found" if the full search identified it.
A real scout search may find a few more (smaller library, less competition) or fewer
(classifier trained on fewer PSMs); see feasibility/README.md.

Usage: python -I scout_recall.py REPORT.parquet FASTA OUT_PREFIX [--train-on OTHER.parquet OTHER.fasta]
"""
import argparse
import re
from collections import defaultdict

try:
    import numpy as np
    import pandas as pd
    from sklearn.ensemble import HistGradientBoostingClassifier
except ImportError as e:
    raise SystemExit(f"error: scout_recall.py needs numpy, pandas, pyarrow and scikit-learn ({e}).\n"
                     "Install the project environment: conda env create -f environment.yml; "
                     "conda activate fastdia (see docs/usage.md section 1).")

AA = "ACDEFGHIKLMNPQRSTVWY"
# Kyte-Doolittle hydropathy, used as a crude RT/ionisation proxy
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
MONO = dict(A=71.03711, R=156.10111, N=114.04293, D=115.02694, C=160.03065, E=129.04259,
            Q=128.05858, G=57.02146, H=137.05891, I=113.08406, L=113.08406, K=128.09496,
            M=131.04049, F=147.06841, P=97.05276, S=87.03203, T=101.04768, W=186.07931,
            Y=163.06333, V=99.06841)


def read_fasta(path):
    prots, acc, seq = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if acc:
                    prots[acc] = "".join(seq)
                parts = line[1:].split("|")
                acc = parts[1] if len(parts) > 2 else line[1:].split()[0]
                seq = []
            else:
                seq.append(line.strip())
    if acc:
        prots[acc] = "".join(seq)
    return prots


def digest(prots, missed=1, min_len=7, max_len=30):
    """Trypsin/P (cut after K/R, also before P, as DIA-NN's default), N-term Met excision variant."""
    pep2prot = defaultdict(set)
    pep_info = {}
    for acc, s in prots.items():
        sites = [i + 1 for i, c in enumerate(s) if c in "KR" and i + 1 < len(s)]
        bounds = [0] + sites + [len(s)]
        starts = [(bounds[i], i) for i in range(len(bounds) - 1)]
        cands = []
        for i in range(len(bounds) - 1):
            for mc in range(missed + 1):
                if i + mc + 1 < len(bounds):
                    cands.append((bounds[i], bounds[i + mc + 1], mc))
        if s.startswith("M"):  # protein N-term Met removal
            for mc in range(missed + 1):
                if mc + 1 < len(bounds):
                    cands.append((1, bounds[mc + 1], mc))
        for a, b, mc in cands:
            p = s[a:b]
            if min_len <= len(p) <= max_len and set(p) <= set(AA):
                pep2prot[p].add(acc)
                if p not in pep_info or mc < pep_info[p][0]:
                    pep_info[p] = (mc, a == 0 or a == 1, b == len(s))
    return pep2prot, pep_info


def features(peps, pep_info):
    rows = []
    for p in peps:
        mc, nterm, cterm = pep_info[p]
        comp = [p.count(a) / len(p) for a in AA]
        kd = np.mean([KD[c] for c in p])
        mass = sum(MONO[c] for c in p) + 18.0106
        nbasic = p.count("K") + p.count("R") + p.count("H")
        rows.append(comp + [len(p), mc, nterm, cterm, kd, mass, nbasic,
                            p[0] == "Q", "M" in p, "DP" in p, "NG" in p, p.count("P"),
                            KD[p[0]], KD[p[-1]], (mass + 2 * 1.00728) / 2])
    cols = [f"f_{a}" for a in AA] + ["len", "mc", "nterm", "cterm", "kd", "mass", "nbasic",
                                     "nQ", "hasM", "DP", "NG", "nP", "kd_first", "kd_last", "mz2"]
    return pd.DataFrame(rows, columns=cols, index=list(peps))


def heuristic_score(X):
    """Hand-made 'proteotypic' rules, no data needed."""
    s = np.zeros(len(X))
    s -= 2.0 * X["mc"].values
    s -= 1.5 * X["hasM"].values
    s -= 1.0 * X["nQ"].values
    s -= 0.5 * (X["DP"].values + X["NG"].values)
    s -= 0.15 * np.abs(X["len"].values - 13)
    mz = X["mz2"].values
    s -= 1.0 * ((mz < 400) | (mz > 1000))
    s += 0.5 * X["kd"].clip(-2, 1).values  # mildly hydrophobic flies better, very hydrophilic elutes early
    return s


def load_report(path, qcut=0.01):
    d = pd.read_parquet(path) if path.endswith(".parquet") else pd.read_csv(path, sep="\t")
    d = d[d["Q.Value"] <= qcut]
    return d


def evaluate(pep2prot, pep_info, ident, ranking_scores, ks=(1, 2, 3, 5), runs=None):
    """ident: set of identified peptides (experiment-wide)."""
    # proteotypic peptides only rank a protein; a protein is 'found' in the full search if
    # it has >=1 identified proteotypic peptide
    prot_peps = defaultdict(list)
    for p, accs in pep2prot.items():
        if len(accs) == 1:
            prot_peps[next(iter(accs))].append(p)
    all_peps_of = defaultdict(list)
    for p, accs in pep2prot.items():
        for a in accs:
            all_peps_of[a].append(p)
    n_total = len(pep2prot)
    found_full = {a for a, ps in prot_peps.items() if any(p in ident for p in ps)}
    out = []
    for name, sc in ranking_scores.items():
        for k in ks:
            scout, found_scout = set(), set()
            for a, ps in prot_peps.items():
                top = sorted(ps, key=lambda p: -sc[p])[:k]
                scout.update(top)
                if any(p in ident for p in top):
                    found_scout.add(a)
            expand = set()
            for a in found_scout:
                expand.update(all_peps_of[a])
            recall = len(found_scout & found_full) / max(1, len(found_full))
            # peptides of found proteins that the expand stage would still identify
            pep_recall = len({p for p in ident if p in pep2prot and pep2prot[p] & found_scout}) / max(1, len(ident & set(pep2prot)))
            out.append(dict(ranking=name, k=k, proteins_full=len(found_full),
                            proteins_scout=len(found_scout & found_full), protein_recall=recall,
                            peptide_recall=pep_recall, scout_frac=len(scout) / n_total,
                            expand_frac=len(expand) / n_total,
                            total_frac=(len(scout) + len(expand)) / n_total,
                            est_speedup=n_total / (len(scout) + len(expand))))
    return pd.DataFrame(out), found_full, prot_peps


def learned_scores(pep2prot, pep_info, ident, X, seed=0):
    """Protein-level 2-fold cross-validation: train on proteins A, score proteins B, swap.
    Label = peptide identified; training rows = proteotypic peptides of proteins found in the full search."""
    prot_of = {p: next(iter(a)) for p, a in pep2prot.items() if len(a) == 1}
    found = {prot_of[p] for p in ident if p in prot_of}
    accs = np.array(sorted({a for a in prot_of.values()}))
    rng = np.random.default_rng(seed)
    fold = dict(zip(accs, rng.integers(0, 2, len(accs))))
    peps = np.array(list(prot_of))
    f = np.array([fold[prot_of[p]] for p in peps])
    y = np.array([p in ident for p in peps])
    in_found = np.array([prot_of[p] in found for p in peps])
    scores = pd.Series(0.0, index=X.index)
    for k in (0, 1):
        tr = (f != k) & in_found
        clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, random_state=seed)
        clf.fit(X.loc[peps[tr]].values, y[tr])
        te = peps[f == k]
        scores.loc[te] = clf.predict_proba(X.loc[te].values)[:, 1]
    return scores


def train_model(pep2prot, ident, X):
    prot_of = {p: next(iter(a)) for p, a in pep2prot.items() if len(a) == 1}
    found = {prot_of[p] for p in ident if p in prot_of}
    peps = np.array([p for p in prot_of if prot_of[p] in found])
    clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, random_state=0)
    clf.fit(X.loc[peps].values, np.array([p in ident for p in peps]))
    return clf


def run(report, fasta, train_on=None):
    prots = read_fasta(fasta)
    pep2prot, pep_info = digest(prots)
    d = load_report(report)
    seqs = set(d["Stripped.Sequence"].unique())
    in_digest = seqs & set(pep2prot)
    print(f"proteins in FASTA {len(prots):,}; digest peptides {len(pep2prot):,}; identified peptides {len(seqs):,}; "
          f"of which in digest {len(in_digest):,} ({len(in_digest)/len(seqs):.1%})")
    X = features(list(pep2prot), pep_info)
    rng = np.random.default_rng(1)
    scores = {
        "random": pd.Series(rng.random(len(X)), index=X.index),
        "heuristic": pd.Series(heuristic_score(X), index=X.index),
        "learned_cv": learned_scores(pep2prot, pep_info, in_digest, X),
    }
    if train_on:
        o_report, o_fasta = train_on
        o_p2p, o_info = digest(read_fasta(o_fasta))
        o_ident = set(load_report(o_report)["Stripped.Sequence"]) & set(o_p2p)
        o_X = features(list(o_p2p), o_info)
        clf = train_model(o_p2p, o_ident, o_X)
        scores["learned_transfer"] = pd.Series(clf.predict_proba(X.values)[:, 1], index=X.index)
    res, found_full, prot_peps = evaluate(pep2prot, pep_info, in_digest, scores)
    # per-run view: median per-run protein recall for k=3 (expand library is still the union)
    per_run = []
    for run_name, g in d.groupby("Run"):
        idr = set(g["Stripped.Sequence"]) & set(pep2prot)
        for name, sc in scores.items():
            ff = {a for a, ps in prot_peps.items() if any(p in idr for p in ps)}
            fs = {a for a in ff if any(p in idr for p in sorted(prot_peps[a], key=lambda p: -sc[p])[:3])}
            per_run.append(dict(run=run_name, ranking=name, proteins=len(ff), recall_k3=len(fs) / max(1, len(ff))))
    per_run = pd.DataFrame(per_run)
    return res, per_run


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("report")
    ap.add_argument("fasta")
    ap.add_argument("out_prefix")
    ap.add_argument("--train-on", nargs=2, metavar=("REPORT", "FASTA"))
    a = ap.parse_args()
    res, per_run = run(a.report, a.fasta, a.train_on)
    pd.set_option("display.width", 200)
    print(res.round(3).to_string(index=False))
    print(per_run.groupby("ranking")["recall_k3"].describe().round(3))
    res.to_csv(a.out_prefix + "_summary.tsv", sep="\t", index=False)
    per_run.groupby("ranking")["recall_k3"].describe().to_csv(a.out_prefix + "_per_run_k3.tsv", sep="\t")
