#!/usr/bin/env python3
"""Step 2 with AlphaPeptDeep: predict retention times and fragment spectra for a precursor list.

The alternative to DIA-NN's built-in predictor. AlphaPeptDeep (MannLabs,
Apache-2.0) is used with its published pre-trained models; nothing is trained. Steps 1, 3 and 4
stay in fastdia: the precursors come from `fastdia digest`, and the table written here is turned
into an .fdlib by `fastdia import-lib` like any DIA-NN library.

    fastdia digest --fasta human.fasta --out human.precursors.tsv
    python tools/alphapeptdeep_library.py --precursors human.precursors.tsv --out human.apd.tsv \
        --instrument Exploris480 --nce 28
    fastdia import-lib --lib human.apd.tsv --out-lib human.apd.fdlib --predictor "AlphaPeptDeep ..."

tools/diann_library.py and tools/fastdia_run.py do all three with --predictor alphapeptdeep.

AlphaPeptDeep needs numpy < 2 and pandas < 3, so it lives in its own conda environment
(environment-alphapeptdeep.yml, env "fastdia-apd"); see docs/usage.md section 4.

Input: a table with Modified.Sequence (DIA-NN style, e.g. AC(UniMod:4)M(UniMod:35)K) and
Precursor.Charge; Protein.Ids and any other columns (Genes, Proteotypic, ...) are copied to the
output. Every UniMod modification AlphaPeptDeep knows is predicted; note that fastdia's import
currently keeps only carbamidomethyl C and oxidised M.

Output: a DIA-NN-style library table (Modified.Sequence, Precursor.Charge, Precursor.Mz, RT,
Protein.Ids, Product.Mz, Relative.Intensity, Fragment.Type, Fragment.Series.Number,
Fragment.Charge, Fragment.Loss.Type, Decoy), top --top b/y fragments per precursor that pass
fastdia's fragment filters, intensities scaled to the largest = 1, RT = AlphaPeptDeep's
normalised RT x 100 (fastdia rescales RT to 0-1 and calibrates per run).

    python tools/alphapeptdeep_library.py --self-test      # small prediction, checks the output
"""
import argparse
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _deps import require  # noqa: E402

FRAG_TYPES = ["b_z1", "b_z2", "y_z1", "y_z2"]
OUT_COLUMNS = ["Modified.Sequence", "Stripped.Sequence", "Precursor.Charge", "Precursor.Mz", "RT", "Protein.Ids",
               "Product.Mz", "Relative.Intensity", "Fragment.Type", "Fragment.Series.Number", "Fragment.Charge",
               "Fragment.Loss.Type", "Decoy"]
# fastdia's import filters (FragmentParams in include/fastdia/library.hpp): applied before the top-N
# choice so that N fragments survive the import.
MIN_ION, MIN_FRAG_MZ, MAX_FRAG_MZ = 3, 200.0, 1800.0
MOD_RE = re.compile(r"[\(\[]UniMod:(\d+)[\)\]]")


class ModMapper:
    """DIA-NN UniMod notation -> AlphaBase 'Name@Site' names, using AlphaBase's modification table."""

    def __init__(self):
        from alphabase.constants.modification import MOD_DF
        self.by_id = {}
        for name, uid in zip(MOD_DF["mod_name"], MOD_DF["unimod_id"]):
            try:
                uid = int(uid)
            except (TypeError, ValueError):
                continue
            if uid > 0:
                self.by_id.setdefault(uid, []).append(name)
        self.cache = {}

    def name(self, uid, residue, nterm, cterm=False):
        key = (uid, residue, nterm, cterm)
        if key not in self.cache:
            names = self.by_id.get(uid, [])
            want = ([f"@{residue}^Any_N-term", "@Any_N-term", "@Protein_N-term"] if nterm else
                    [f"@{residue}^Any_C-term", "@Any_C-term", "@Protein_C-term"] if cterm else [f"@{residue}"])
            hit = next((n for w in want for n in names if n.endswith(w)), None)
            self.cache[key] = hit
        return self.cache[key]

    def convert(self, modseq):
        """Returns (sequence, mods, mod_sites) in AlphaBase form, or None if a mod is unknown."""
        seq, mods, sites = [], [], []
        i = 0
        s = modseq.strip("_")
        while i < len(s):
            c = s[i]
            if c in "([":
                m = MOD_RE.match(s, i)
                if not m:
                    return None
                uid = int(m.group(1))
                nterm = len(seq) == 0
                residue = s[m.end()] if nterm and m.end() < len(s) else (seq[-1] if seq else "")
                n = self.name(uid, residue, nterm)
                site = "0" if nterm else str(len(seq))
                if n is None and not nterm and m.end() == len(s):  # after the last residue: a C-terminal mod
                    n, site = self.name(uid, residue, False, True), "-1"
                if n is None:
                    return None
                mods.append(n)
                sites.append(site)
                i = m.end()
            else:
                seq.append(c)
                i += 1
        return "".join(seq), ";".join(mods), ";".join(sites)


def fetch_models(url, path):
    """Download the pretrained models once (~30 MB, AlphaPeptDeep GitHub release) into ~/peptdeep.
    Done here rather than by peptdeep's own downloader, which turns TLS certificate checks off."""
    if os.path.exists(path):
        return
    import urllib.request
    print(f"downloading AlphaPeptDeep pretrained models: {url} -> {path}", file=sys.stderr)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with urllib.request.urlopen(url, timeout=120) as r, open(path + ".part", "wb") as f:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
    os.replace(path + ".part", path)


def load_models(device, threads, nce, instrument):
    torch = require("torch", "AlphaPeptDeep prediction (environment-alphapeptdeep.yml)")
    require("peptdeep", "AlphaPeptDeep prediction (environment-alphapeptdeep.yml)")
    if threads:
        torch.set_num_threads(threads)
    from peptdeep.pretrained_models import ModelManager, get_model_url, get_model_zip_file_path
    import peptdeep
    fetch_models(get_model_url(), get_model_zip_file_path())
    mm = ModelManager(device=device)
    mm.load_installed_models()
    mm.nce = nce
    mm.instrument = instrument
    mm.verbose = False
    return mm, f"AlphaPeptDeep {peptdeep.__version__} pretrained, nce {nce:g}, {instrument} ({mm.instrument})"


def predict_chunk(mm, df, top, min_rel, processes=1):
    """Predict one chunk; returns the output rows as a DataFrame."""
    import numpy as np
    import pandas as pd
    work = df[["sequence", "mods", "mod_sites", "charge"]].copy()
    work["row"] = np.arange(len(work))
    work["nAA"] = work["sequence"].str.len()
    r = mm.predict_all(work, predict_items=["rt", "ms2"], frag_types=FRAG_TYPES, multiprocessing=processes > 1,
                       process_num=processes, min_required_precursor_num_for_mp=1000,
                       mp_batch_size=max(1000, len(work) // (4 * processes)))
    p = r["precursor_df"]
    if "precursor_mz" not in p.columns:
        from alphabase.peptide.precursor import update_precursor_mz
        p = update_precursor_mz(p)
    inten = r["fragment_intensity_df"][FRAG_TYPES].to_numpy(np.float32)
    mz = r["fragment_mz_df"][FRAG_TYPES].to_numpy(np.float64)
    start = p["frag_start_idx"].to_numpy()
    stop = p["frag_stop_idx"].to_numpy()
    n_pos = stop - start  # fragment positions per precursor (nAA - 1)
    # one entry per (fragment row, type): precursor index, position from the N-terminus, type index
    prec = np.repeat(np.arange(len(p)), n_pos * len(FRAG_TYPES))
    rows = np.concatenate([np.arange(a, b) for a, b in zip(start, stop)]) if len(p) else np.zeros(0, int)
    pos = np.repeat(rows - np.repeat(start, n_pos), len(FRAG_TYPES))  # 0-based position
    ftype = np.tile(np.arange(len(FRAG_TYPES)), len(rows))
    rows = np.repeat(rows, len(FRAG_TYPES))
    val = inten[rows, ftype]
    fmz = mz[rows, ftype]
    is_b = ftype < 2
    fz = np.where(ftype % 2 == 0, 1, 2)
    nAA = np.repeat(p["nAA"].to_numpy(), n_pos * len(FRAG_TYPES))
    num = np.where(is_b, pos + 1, nAA - pos - 1)
    pz = p["charge"].to_numpy()[prec]
    keep = ((val > 0) & (num >= MIN_ION) & (fmz >= MIN_FRAG_MZ) & (fmz <= MAX_FRAG_MZ)
            & ((fz == 1) | (fz < pz)))
    prec, val, fmz, is_b, fz, num = prec[keep], val[keep], fmz[keep], is_b[keep], fz[keep], num[keep]
    order = np.lexsort((-val, prec))
    prec, val, fmz, is_b, fz, num = prec[order], val[order], fmz[order], is_b[order], fz[order], num[order]
    first = np.r_[0, np.flatnonzero(np.diff(prec)) + 1] if len(prec) else np.zeros(0, int)
    group_start = np.repeat(first, np.diff(np.r_[first, len(prec)]))
    rank = np.arange(len(prec)) - group_start
    vmax = val[group_start]
    keep = (rank < top) & (val >= min_rel * vmax)
    prec, val, fmz, is_b, fz, num, vmax = (x[keep] for x in (prec, val, fmz, is_b, fz, num, vmax))
    src = df.iloc[p["row"].to_numpy()[prec]]
    out = pd.DataFrame({
        "Modified.Sequence": src["Modified.Sequence"].to_numpy(),
        "Stripped.Sequence": src["sequence"].to_numpy(),
        "Precursor.Charge": src["charge"].to_numpy(),
        "Precursor.Mz": p["precursor_mz"].to_numpy()[prec].round(6),
        "RT": (p["rt_pred"].to_numpy()[prec] * 100).round(4),
        "Protein.Ids": src["Protein.Ids"].to_numpy() if "Protein.Ids" in src else "",
        "Product.Mz": fmz.round(6),
        "Relative.Intensity": (val / vmax).round(5),
        "Fragment.Type": np.where(is_b, "b", "y"),
        "Fragment.Series.Number": num,
        "Fragment.Charge": fz,
        "Fragment.Loss.Type": "noloss",
        "Decoy": 0,
    })
    for c in df.columns:
        if c not in out.columns and c not in ("sequence", "mods", "mod_sites", "charge"):
            out[c] = src[c].to_numpy()
    return out


def read_precursors(path):
    pd = require("pandas", "reading the precursor table")
    if path.endswith(".parquet"):
        df = pd.read_parquet(path)
    else:
        df = pd.read_csv(path, sep="\t" if not path.endswith(".csv") else ",", dtype=str, keep_default_na=False)
    for c in ("Modified.Sequence", "Precursor.Charge"):
        if c not in df.columns:
            sys.exit(f"{path}: needs a {c} column (fastdia digest writes one)")
    keep = [c for c in df.columns if c in ("Modified.Sequence", "Precursor.Charge", "Protein.Ids", "Genes",
                                            "Protein.Names", "Proteotypic")]
    return df[keep].drop_duplicates(["Modified.Sequence", "Precursor.Charge"]).reset_index(drop=True)


def build(a):
    mm, desc = load_models(a.device, a.threads, a.nce, a.instrument)
    df = read_precursors(a.precursors)
    mapper = ModMapper()
    conv = [mapper.convert(m) for m in df["Modified.Sequence"]]
    bad = sum(c is None for c in conv)
    if bad:
        print(f"skipped {bad} precursors with modifications AlphaPeptDeep does not know", file=sys.stderr)
    ok = [c is not None for c in conv]
    df = df[ok].reset_index(drop=True)
    conv = [c for c in conv if c is not None]
    df["sequence"] = [c[0] for c in conv]
    df["mods"] = [c[1] for c in conv]
    df["mod_sites"] = [c[2] for c in conv]
    df["charge"] = df["Precursor.Charge"].astype(int)
    print(f"{desc}: {len(df)} precursors, device {a.device}, threads {a.threads or 'default'}", file=sys.stderr)
    t0 = time.time()
    t_pred = 0.0
    tmp = a.out + ".part"
    n_frag = 0
    with open(tmp, "w", newline="") as f:
        for s in range(0, len(df), a.chunk):
            t = time.time()
            out = predict_chunk(mm, df.iloc[s:s + a.chunk].reset_index(drop=True), a.top, a.min_rel, a.processes)
            t_pred += time.time() - t
            cols = OUT_COLUMNS + [c for c in out.columns if c not in OUT_COLUMNS]
            out[cols].to_csv(f, sep="\t", index=False, header=(s == 0))
            n_frag += len(out)
            done = min(s + a.chunk, len(df))
            print(f"  {done}/{len(df)} precursors, {time.time() - t0:.0f} s", file=sys.stderr, flush=True)
    os.replace(tmp, a.out)
    total = time.time() - t0
    print(f"wrote {a.out}: {len(df)} precursors, {n_frag} fragments; prediction {t_pred:.0f} s, "
          f"total {total:.0f} s ({len(df) / max(t_pred, 1e-9):.0f} precursors/s)", file=sys.stderr)
    print(f"predictor: {desc}", file=sys.stderr)
    return desc


def self_test():
    import tempfile
    d = tempfile.mkdtemp()
    src = os.path.join(d, "p.tsv")
    with open(src, "w") as f:
        f.write("Modified.Sequence\tPrecursor.Charge\tProtein.Ids\n")
        f.write("LGEYGFQNALIVR\t2\tP02768\nAC(UniMod:4)M(UniMod:35)DEFGHIK\t2\tX1\nAC(UniMod:4)M(UniMod:35)DEFGHIK\t3\tX1\n"
                "(UniMod:1)SEQUENCEPEPTIDEK\t2\tX2\nPEPT(UniMod:21)IDEK\t2\tX3\n")
    a = argparse.Namespace(precursors=src, out=os.path.join(d, "lib.tsv"), device="cpu", threads=1, nce=28.0,
                           instrument="Lumos", top=12, min_rel=0.0, chunk=2, processes=1)
    build(a)
    pd = require("pandas", "the self-test")
    lib = pd.read_csv(a.out, sep="\t")
    assert list(lib.columns[:len(OUT_COLUMNS)]) == OUT_COLUMNS, lib.columns
    g = lib.groupby(["Modified.Sequence", "Precursor.Charge"])
    assert g.ngroups == 5, g.ngroups
    assert (g.size() <= 12).all() and (g["Relative.Intensity"].max() == 1).all()
    assert (lib["Fragment.Series.Number"] >= MIN_ION).all()
    z2 = lib[lib["Precursor.Charge"] == 2]
    assert (z2["Fragment.Charge"] == 1).all(), "z=2 precursors get only 1+ fragments"
    y = lib[(lib["Modified.Sequence"] == "LGEYGFQNALIVR") & (lib["Fragment.Type"] == "y")
            & (lib["Fragment.Series.Number"] == 3) & (lib["Fragment.Charge"] == 1)]
    assert len(y) == 0 or abs(y["Product.Mz"].iloc[0] - 387.2714) < 0.01, y  # y3 IVR
    print(f"self-test ok ({len(lib)} fragment rows)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--precursors", help="precursor table (fastdia digest --out, or any DIA-NN-style table)")
    ap.add_argument("--out", help="library table to write (.tsv)")
    ap.add_argument("--instrument", default="Lumos",
                    help="instrument for the MS2 model, e.g. Lumos, QE, Exploris480, Astral, timsTOF (default Lumos)")
    ap.add_argument("--nce", type=float, default=30.0, help="normalised collision energy (default 30)")
    ap.add_argument("--device", default="cpu", help="cpu, gpu (CUDA) or mps (Apple silicon); default cpu")
    ap.add_argument("--threads", type=int, default=0, help="CPU threads for torch (default: torch's choice)")
    ap.add_argument("--processes", type=int, default=1,
                    help="worker processes (AlphaPeptDeep's multiprocessing; CPU only). Use with --threads 1")
    ap.add_argument("--top", type=int, default=12, help="fragments kept per precursor (default 12)")
    ap.add_argument("--min-rel", type=float, default=0.0, help="drop fragments below this fraction of the top one")
    ap.add_argument("--chunk", type=int, default=200_000, help="precursors predicted per batch (memory vs speed)")
    ap.add_argument("--self-test", action="store_true", help="predict a few peptides and check the output")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not a.precursors or not a.out:
        ap.error("give --precursors and --out (or --self-test)")
    build(a)


if __name__ == "__main__":
    main()
