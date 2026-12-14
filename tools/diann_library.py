#!/usr/bin/env python3
"""Find, generate or import the predicted spectral library that fastdia searches with.

fastdia does not predict spectra itself: it uses a library predicted once by DIA-NN's built-in
deep-learning predictor (or any library in DIA-NN's table format). This module keeps those
libraries in one place, keyed by FASTA + digest settings, so the prediction runs only once.

Default location:  $FASTDIA_LIB_DIR, else ~/.fastdia/libraries
File names:        <fasta name>.<settings key>.<ext>, where ext is
                     .predicted.speclib  DIA-NN's predicted library (binary, DIA-NN only)
                     .parquet            the same converted by DIA-NN (table)
                     .tsv                the same as a tab-separated table
                     .fdlib              fastdia's own cache (decoys added, fast to load)
                     .json               where it came from and with which settings

Run as a script to prepare a library without searching:
  python3 tools/diann_library.py --fasta human.fasta [--diann /path/to/diann] [--library FILE] [--yes]
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

DEFAULTS = dict(missed_cleavages=1, min_length=7, max_length=30, min_charge=2, max_charge=3,
                min_mz=400.0, max_mz=1200.0, var_mods=1)
LIB_COLUMNS = ("Product.Mz", "ProductMz", "FragmentMz")  # a table with one of these is a library


def add_settings_args(ap):
    ap.add_argument("--missed-cleavages", type=int, default=DEFAULTS["missed_cleavages"])
    ap.add_argument("--min-length", type=int, default=DEFAULTS["min_length"])
    ap.add_argument("--max-length", type=int, default=DEFAULTS["max_length"])
    ap.add_argument("--min-charge", type=int, default=DEFAULTS["min_charge"])
    ap.add_argument("--max-charge", type=int, default=DEFAULTS["max_charge"])
    ap.add_argument("--min-mz", type=float, default=DEFAULTS["min_mz"])
    ap.add_argument("--max-mz", type=float, default=DEFAULTS["max_mz"])
    ap.add_argument("--var-mods", type=int, default=DEFAULTS["var_mods"])


def add_library_args(ap):
    ap.add_argument("--diann", help="DIA-NN executable, used to generate or convert a library")
    ap.add_argument("--library", help="import this library (.predicted.speclib, .parquet, .tsv or .fdlib) "
                                      "instead of looking in the default location")
    ap.add_argument("--lib-dir", help="library folder (default $FASTDIA_LIB_DIR or ~/.fastdia/libraries)")
    ap.add_argument("--generate", action="store_true", help="generate with DIA-NN without asking if none is found")
    ap.add_argument("--yes", action="store_true", help="never ask; fail if no library can be found or made")


def settings_of(a):
    return {k: getattr(a, k) for k in DEFAULTS}


def settings_flags(s):
    """Same settings as fastdia command-line options."""
    return ["--missed-cleavages", str(s["missed_cleavages"]), "--min-length", str(s["min_length"]),
            "--max-length", str(s["max_length"]), "--min-charge", str(s["min_charge"]),
            "--max-charge", str(s["max_charge"]), "--min-mz", str(s["min_mz"]), "--max-mz", str(s["max_mz"]),
            "--var-mods", str(s["var_mods"])]


def diann_digest_flags(s):
    """DIA-NN options for the same digest as fastdia: trypsin (no cut before P), fixed CAM C, Met-ox."""
    f = ["--cut", "K*,R*,!*P", "--missed-cleavages", str(s["missed_cleavages"]),
         "--min-pep-len", str(s["min_length"]), "--max-pep-len", str(s["max_length"]),
         "--min-pr-charge", str(s["min_charge"]), "--max-pr-charge", str(s["max_charge"]),
         "--min-pr-mz", str(s["min_mz"]), "--max-pr-mz", str(s["max_mz"]),
         "--fixed-mod", "UniMod:4,57.021464,C", "--var-mods", str(s["var_mods"])]
    if s["var_mods"] > 0:
        f += ["--var-mod", "UniMod:35,15.994915,M"]
    return f


def lib_dir(a):
    d = a.lib_dir or os.environ.get("FASTDIA_LIB_DIR") or os.path.join(os.path.expanduser("~"), ".fastdia", "libraries")
    os.makedirs(d, exist_ok=True)
    return d


def library_key(fasta, settings):
    h = hashlib.sha1()
    with open(fasta, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    h.update(json.dumps(settings, sort_keys=True).encode())
    stem = os.path.basename(fasta)
    for ext in (".fasta", ".fa", ".faa", ".fas"):
        if stem.lower().endswith(ext):
            stem = stem[: -len(ext)]
    return f"{stem}.{h.hexdigest()[:10]}"


def run(cmd, log):
    print("$ " + " ".join(cmd), file=sys.stderr)
    with open(log, "a") as f:
        p = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if p.returncode != 0:
        sys.exit(f"command failed ({p.returncode}); see {log}")


def is_library_table(path):
    if path.endswith(".parquet"):
        try:
            import pyarrow.parquet as pq
        except ImportError:
            return True  # cannot check; assume yes
        names = pq.ParquetFile(path).schema_arrow.names
    else:
        with open(path) as f:
            names = f.readline().replace(",", "\t").strip().split("\t")
    return any(c in names for c in LIB_COLUMNS)


def parquet_to_tsv(src, dst):
    try:
        import pyarrow.parquet as pq
    except ImportError:
        sys.exit("converting a .parquet library needs pyarrow (and pandas): pip install pandas pyarrow")
    pf = pq.ParquetFile(src)
    t0 = time.time()
    first = True
    tmp = dst + ".part"
    with open(tmp, "w", newline="") as out:
        for batch in pf.iter_batches(batch_size=500_000):
            batch.to_pandas().to_csv(out, sep="\t", index=False, header=first)
            first = False
    os.replace(tmp, dst)
    print(f"converted {src} -> {dst} ({time.time() - t0:.0f} s)", file=sys.stderr)


def speclib_to_parquet(diann, src, dst_dir, name, threads, log):
    """DIA-NN converts any library it reads into its .parquet format."""
    if not diann:
        sys.exit(f"{src} is DIA-NN's binary format; give --diann so DIA-NN can convert it to .parquet")
    out = os.path.join(dst_dir, name + ".parquet")
    before = time.time()
    cmd = [diann, "--lib", src, "--out-lib", out, "--temp", dst_dir, "--verbose", "1"]
    if threads:
        cmd += ["--threads", str(threads)]
    run(cmd, log)
    if not os.path.exists(out):
        # some DIA-NN versions only write the library when --gen-spec-lib is given
        run(cmd + ["--gen-spec-lib"], log)
    if not os.path.exists(out):
        cands = [os.path.join(dst_dir, f) for f in os.listdir(dst_dir) if f.endswith(".parquet")
                 and os.path.getmtime(os.path.join(dst_dir, f)) >= before]
        cands = [c for c in cands if is_library_table(c)]
        if not cands:
            sys.exit(f"DIA-NN did not write a .parquet library; see {log}")
        os.replace(max(cands, key=os.path.getmtime), out)
    return out


def generate_with_diann(diann, fasta, settings, d, name, threads, log):
    """Library-free prediction from the FASTA: DIA-NN writes <name>.predicted.speclib."""
    if not diann:
        sys.exit("generating a library needs --diann /path/to/diann")
    cmd = [diann, "--fasta", fasta, "--fasta-search", "--predictor", "--gen-spec-lib",
           "--out-lib", os.path.join(d, name + ".parquet"), "--temp", d, "--verbose", "1"] + diann_digest_flags(settings)
    if threads:
        cmd += ["--threads", str(threads)]
    t0 = time.time()
    run(cmd, log)
    spec = os.path.join(d, name + ".predicted.speclib")
    if not os.path.exists(spec):
        cands = [os.path.join(d, f) for f in os.listdir(d) if f.endswith(".speclib") and os.path.getmtime(os.path.join(d, f)) >= t0]
        if not cands:
            sys.exit(f"DIA-NN did not write a .predicted.speclib; see {log}")
        os.replace(max(cands, key=os.path.getmtime), spec)
    print(f"DIA-NN predicted library: {spec} ({time.time() - t0:.0f} s)", file=sys.stderr)
    return spec


def to_fdlib(fastdia, source, d, name, settings, a, log):
    """Bring any supported library to <name>.fdlib through the chain speclib -> parquet -> tsv -> fdlib."""
    src = source
    if src.endswith(".fdlib"):
        if os.path.abspath(src) != os.path.abspath(os.path.join(d, name + ".fdlib")):
            shutil.copyfile(src, os.path.join(d, name + ".fdlib"))
        return os.path.join(d, name + ".fdlib")
    if src.endswith(".speclib"):
        src = speclib_to_parquet(a.diann, src, d, name, getattr(a, "threads", 0), log)
    if src.endswith(".parquet"):
        tsv = os.path.join(d, name + ".tsv")
        parquet_to_tsv(src, tsv)
        src = tsv
    fd = os.path.join(d, name + ".fdlib")
    run([fastdia, "import-lib", "--lib", src, "--out-lib", fd] + settings_flags(settings), log)
    with open(os.path.join(d, name + ".json"), "w") as f:
        json.dump(dict(source=os.path.abspath(source), settings=settings, created=time.ctime()), f, indent=2)
    return fd


def find_existing(d, name, fasta):
    """Libraries already in the default folder for this key, then candidates next to the FASTA."""
    for ext in (".fdlib", ".tsv", ".parquet", ".predicted.speclib"):
        p = os.path.join(d, name + ext)
        if os.path.exists(p):
            return p, []
    stem = name.split(".")[0]
    here = os.path.dirname(os.path.abspath(fasta))
    cands = []
    for f in sorted(os.listdir(here)):
        p = os.path.join(here, f)
        if f.endswith(".speclib") or (f.endswith((".parquet", ".tsv")) and stem in f and is_library_table(p)):
            cands.append(p)
    return None, cands


def ask(prompt, choices):
    while True:
        r = input(prompt).strip().lower()
        if r in choices:
            return r


def resolve_library(a, fastdia):
    """Returns the path of a ready .fdlib for a.fasta + settings, making it if needed."""
    settings = settings_of(a)
    d = lib_dir(a)
    name = library_key(a.fasta, settings)
    log = os.path.join(d, name + ".log")
    if a.library:
        return to_fdlib(fastdia, a.library, d, name, settings, a, log)
    found, cands = find_existing(d, name, a.fasta)
    if found:
        print(f"library: {found}", file=sys.stderr)
        return found if found.endswith(".fdlib") else to_fdlib(fastdia, found, d, name, settings, a, log)
    print(f"No predicted library for {os.path.basename(a.fasta)} with these settings in {d}", file=sys.stderr)
    if a.generate:
        return to_fdlib(fastdia, generate_with_diann(a.diann, a.fasta, settings, d, name, getattr(a, "threads", 0), log),
                        d, name, settings, a, log)
    if a.yes or not sys.stdin.isatty():
        sys.exit("give --library FILE to import one, or --generate --diann PATH to predict it with DIA-NN")
    print("Options:", file=sys.stderr)
    opts = {}
    for i, c in enumerate(cands, 1):
        print(f"  [{i}] import {c}", file=sys.stderr)
        opts[str(i)] = c
    print("  [g] generate it now with DIA-NN" + ("" if a.diann else " (needs --diann)"), file=sys.stderr)
    print("  [p] give the path of a library to import", file=sys.stderr)
    print("  [q] quit", file=sys.stderr)
    r = ask("> ", set(opts) | {"g", "p", "q"})
    if r == "q":
        sys.exit(1)
    if r == "g":
        if not a.diann:
            a.diann = input("path to the DIA-NN executable: ").strip()
        return to_fdlib(fastdia, generate_with_diann(a.diann, a.fasta, settings, d, name, getattr(a, "threads", 0), log),
                        d, name, settings, a, log)
    path = opts[r] if r in opts else input("library file: ").strip()
    return to_fdlib(fastdia, path, d, name, settings, a, log)


def library_source(fdlib):
    """The original library a .fdlib was imported from (for giving DIA-NN the same library)."""
    meta = fdlib[: -len(".fdlib")] + ".json"
    base = fdlib[: -len(".fdlib")]
    for ext in (".predicted.speclib", ".parquet", ".tsv"):
        if os.path.exists(base + ext):
            return base + ext
    if os.path.exists(meta):
        with open(meta) as f:
            src = json.load(f).get("source")
        if src and os.path.exists(src) and not src.endswith(".fdlib"):
            return src
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--fastdia", default="build/fastdia")
    ap.add_argument("--threads", type=int, default=0)
    add_library_args(ap)
    add_settings_args(ap)
    a = ap.parse_args()
    print(resolve_library(a, a.fastdia))


if __name__ == "__main__":
    main()
