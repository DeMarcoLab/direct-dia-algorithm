#!/usr/bin/env python3
"""List the entrapment precursors of a library made from a sample FASTA + a foreign proteome (docs/goals.md R12).

    python tools/qc/entrapment_ids.py --library human_ath.parquet --entrap-fasta arabidopsis.fasta --out entrap_ids.txt

A precursor is entrapment when all its proteins come from --entrap-fasta and its peptide sequence is not also
a peptide of the sample proteome. Reads the DIA-NN .parquet library in batches (a few GB of memory at most).
The list feeds build_panel.py --entrap-ids, make_training_set.py --exclude and train_pipeline.py.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qc_common import require  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--library", required=True, help="DIA-NN library .parquet (targets; decoy rows are skipped)")
    ap.add_argument("--entrap-fasta", required=True, help="the foreign proteome's FASTA (UniProt headers)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pq = require("pyarrow.parquet", "entrapment_ids.py")
    foreign = set()
    with open(a.entrap_fasta) as f:
        for ln in f:
            if ln.startswith(">"):
                tok = ln[1:].split()[0]
                parts = tok.split("|")
                foreign.add(parts[1] if len(parts) > 2 else tok)
    prec = {}
    pf = pq.ParquetFile(a.library)
    cols = [c for c in ("Precursor.Id", "Stripped.Sequence", "Protein.Ids", "Decoy") if c in pf.schema_arrow.names]
    if len(cols) < 3:
        sys.exit(f"error: {a.library} lacks Precursor.Id / Stripped.Sequence / Protein.Ids")
    for b in pf.iter_batches(columns=cols, batch_size=500000):
        d = b.to_pydict()
        dec = d.get("Decoy", [0] * len(d["Precursor.Id"]))
        for i, s, p, dc in zip(d["Precursor.Id"], d["Stripped.Sequence"], d["Protein.Ids"], dec):
            if not dc and i not in prec:
                prec[i] = (s, all(x in foreign for x in str(p).split(";")))
    sample_peps = {s for s, is_f in prec.values() if not is_f}
    ent = sorted(i for i, (s, is_f) in prec.items() if is_f and s not in sample_peps)
    with open(a.out, "w") as o:
        o.write("\n".join(ent) + "\n")
    print(f"{len(prec)} target precursors, {len(ent)} entrapment -> {a.out}")


if __name__ == "__main__":
    main()
