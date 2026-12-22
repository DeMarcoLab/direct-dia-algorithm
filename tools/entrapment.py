#!/usr/bin/env python3
"""Entrapment check of the false discovery rate.

Entrapment = add proteins that cannot be in the sample to the FASTA, search, and count how
many of them are reported. Following Wen et al. (Nature Methods 2025), with r = entrapment /
original database size, the "combined" estimate of the false discovery proportion among
reported precursors is

    FDP ~= N_e * (1 + 1/r) / (N_t + N_e)

where N_e = reported precursors that map only to entrapment proteins and N_t = the others.
If it is clearly above the reported q-value cut-off (e.g. 1 %), FDR control is broken.

1. Make the FASTA (shuffled copies of the original proteins, tryptic C-terminal K/R kept):
     python3 tools/entrapment.py make --fasta human.fasta --out human_entrap.fasta [--ratio 1]
2. Search with that FASTA as usual (the predicted library is made for it):
     python3 tools/fastdia_run.py --fasta human_entrap.fasta --run a.mzML --scout-top 3 --out rep.tsv ...
   (to check DIA-NN too, run tools/compare_with_diann.py with the same FASTA)
3. Evaluate a fastdia or DIA-NN report:
     python3 tools/entrapment.py evaluate --report rep.tsv [--ratio 1] [--q 0.01]
"""
import argparse
import csv
import os
import random
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _deps import require  # noqa: E402

PREFIX = "ENTRAP_"


def read_fasta(path):
    out, name, seq = [], None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(seq)))
                name, seq = line[1:], []
            elif line:
                seq.append(line)
    if name is not None:
        out.append((name, "".join(seq)))
    return out


def shuffle_tryptic(seq, rng, keep_first_met=True, seen=None):
    """Shuffle residues inside each tryptic segment, keeping the cleavage residue (K/R) at its end, and an initiator
    Met in front, so the shuffled protein also has peptides without it (Met excision) and protein N-terminal ones.
    seen: a dict shared by the proteins of a FASTA; a segment met before then gets the same shuffled copy again."""
    out, seg = [], []

    def mixed():
        orig = "".join(seg)
        rng.shuffle(seg)  # also for repeats, so the first occurrences do not depend on them
        return "".join(seg) if seen is None else seen.setdefault(orig, "".join(seg))

    if keep_first_met and seq.startswith("M"):
        out, seq = ["M"], seq[1:]
    for c in seq:
        if c in "KR":
            out += [mixed(), c]
            seg = []
        else:
            seg.append(c)
    return "".join(out + [mixed()])


def entrap_header(name, k):
    """UniProt-style header so DIA-NN reads accession and gene per entry: without it DIA-NN takes the
    second word as the gene of every entrapment protein ('entrapment'), making them all one gene."""
    first = name.split()[0] if name.split() else name
    parts = first.split("|")
    acc, entry = (parts[1], parts[2]) if len(parts) >= 3 and parts[0] in ("sp", "tr") else (first, first)
    m = re.search(r"\bGN=(\S+)", name)
    gene = m.group(1) if m else acc
    p = f"{PREFIX}{k}_"
    return f"tr|{p}{acc}|{p}{entry} entrapment (shuffled) OS=entrapment GN={p}{gene}"


def make(a):
    prots = read_fasta(a.fasta)
    rng = random.Random(a.seed)
    with open(a.out, "w") as f:
        for name, seq in prots:
            f.write(f">{name}\n{seq}\n")
        for k in range(a.ratio):
            for name, seq in prots:
                f.write(f">{entrap_header(name, k)}\n{shuffle_tryptic(seq, rng)}\n")
    print(f"wrote {a.out}: {len(prots)} proteins + {a.ratio * len(prots)} entrapment proteins (r = {a.ratio})")


def is_entrapment(proteins):
    accs = [p for p in proteins.replace(",", ";").split(";") if p]
    return bool(accs) and all(p.startswith(PREFIX) or p.split("|")[-1].startswith(PREFIX) for p in accs)


def evaluate_rows(rows, r, q):
    n_t = n_e = 0
    for prot, qv in rows:
        if qv > q:
            continue
        if is_entrapment(prot):
            n_e += 1
        else:
            n_t += 1
    fdp = n_e * (1 + 1 / r) / (n_t + n_e) if n_t + n_e else 0.0
    return n_t, n_e, fdp


def load_report(path):
    if path.endswith(".parquet"):
        pd = require("pandas", "reading a DIA-NN .parquet report")
        require("pyarrow", "reading a DIA-NN .parquet report")
        d = pd.read_parquet(path)
        if "Decoy" in d.columns:
            d = d[d["Decoy"] == 0]
        qcol = "Scout.Q.Value" if "Scout.Q.Value" in d.columns else "Q.Value"  # tools/diann_scout.py result
        return list(zip(d["Protein.Ids"].astype(str), d[qcol].astype(float)))
    with open(path, newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        rows = []
        for x in rd:
            if "qvalue" in x:  # fastdia
                if x.get("decoy", "0") == "1":
                    continue
                rows.append((x["proteins"], float(x["qvalue"])))
            else:  # DIA-NN tsv (or tools/diann_scout.py result)
                if x.get("Decoy", "0") in ("1", "1.0"):
                    continue
                rows.append((x["Protein.Ids"], float(x.get("Scout.Q.Value") or x["Q.Value"])))
        return rows


def evaluate(a):
    n_t, n_e, fdp = evaluate_rows(load_report(a.report), a.ratio, a.q)
    print(f"{os.path.basename(a.report)}: {n_t + n_e} precursors at q <= {a.q}, {n_e} entrapment only")
    print(f"estimated false discovery proportion (combined method, r = {a.ratio}): {100 * fdp:.2f} %"
          f" (reported cut-off {100 * a.q:.2f} %)")
    if fdp > 2 * a.q:
        print("WARNING: more than twice the reported FDR; FDR control is not trustworthy here")
        return 1
    return 0


def self_test():
    rng = random.Random(1)
    s = shuffle_tryptic("ABCDKEFGRHIJ", rng)
    assert s[4] == "K" and s[8] == "R" and sorted(s) == sorted("ABCDKEFGRHIJ"), s
    seen = {}
    a, b = (shuffle_tryptic("ABCDEFGHKLMNPQSTVWK", rng, seen=seen) for _ in range(2))
    assert a == b, (a, b)
    rows = [("P1", 0.001)] * 98 + [("ENTRAP_0_P2", 0.005)] + [("P3;ENTRAP_0_P4", 0.005)] + [("ENTRAP_0_P5", 0.5)]
    n_t, n_e, fdp = evaluate_rows(rows, 1, 0.01)
    assert (n_t, n_e) == (99, 1) and abs(fdp - 0.02) < 1e-12, (n_t, n_e, fdp)
    print("self-test passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    m = sub.add_parser("make")
    m.add_argument("--fasta", required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--ratio", type=int, default=1, help="entrapment copies per original protein (r)")
    m.add_argument("--seed", type=int, default=1)
    e = sub.add_parser("evaluate")
    e.add_argument("--report", required=True)
    e.add_argument("--ratio", type=float, default=1.0)
    e.add_argument("--q", type=float, default=0.01)
    sub.add_parser("self-test")
    a = ap.parse_args()
    if a.cmd == "make":
        make(a)
    elif a.cmd == "evaluate":
        sys.exit(evaluate(a))
    elif a.cmd == "self-test":
        self_test()
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
