#!/usr/bin/env python3
"""Find, generate or import the predicted spectral library that fastdia searches with.

fastdia does not predict spectra itself (step 2): it uses a library predicted once by a pre-trained
predictor, chosen with --predictor:
  diann          DIA-NN's built-in predictor (default): DIA-NN digests the FASTA and predicts
  alphapeptdeep  AlphaPeptDeep's pre-trained models. Default (--apd-backend fastdia): fastdia runs the
                 models itself (fastdia predict-lib; weights converted once by tools/apd_weights.py, no
                 PyTorch needed). --apd-backend python: fastdia digests the FASTA (fastdia digest) and
                 tools/alphapeptdeep_library.py predicts with peptdeep, in its own environment
                 (environment-alphapeptdeep.yml)
Any library in DIA-NN's table format can also be imported. This module keeps the libraries in one
place, keyed by FASTA + digest settings (+ predictor), so the prediction runs only once.

Default location:  $FASTDIA_LIB_DIR, else ~/.fastdia/libraries
File names:        <fasta name>.<settings key>.<ext>, where ext is
                     .predicted.speclib  DIA-NN's predicted library (binary, DIA-NN only)
                     .parquet            the same converted by DIA-NN (table)
                     .tsv                the same as a tab-separated table
                     .fdlib              fastdia's own cache (decoys added, fast to load)
                     .json               where it came from and with which settings

The .fdlib holds steps 1-4 already done (digest, prediction, decoys, flattened fragments), so
a search that finds it skips them. It does not depend on the gradient: retention times are
relative and calibrated per run. Give one a name with --label (e.g. HeLa) and reuse it by name:
  python3 tools/fastdia_run.py --library HeLa --run a.mzML        (no FASTA needed)
  python3 tools/diann_library.py --list                           (what is in the folder)

Run as a script to prepare a library without searching:
  python3 tools/diann_library.py --fasta human.fasta [--diann /path/to/diann] [--library FILE] [--label NAME] [--yes]
  python3 tools/diann_library.py --fasta human.fasta --predictor alphapeptdeep --generate \
      [--apd-instrument Exploris480 --apd-nce 28]
      (add --apd-backend python [--apd-python ~/miniforge3/envs/fastdia-apd/bin/python] for peptdeep itself)
"""
import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _deps import require  # noqa: E402
import mods as modlist  # noqa: E402

# Digest defaults: Spectronaut's (2026-12-21): length 7-52, Carbamidomethyl (C) fixed, Acetyl (Protein N-term) and
# Oxidation (M) variable, up to 5 of them, initiator Met removed or kept. var_mods = max variable mods per peptide.
DEFAULTS = dict(missed_cleavages=1, min_length=7, max_length=52, min_charge=2, max_charge=3,
                min_mz=400.0, max_mz=1200.0, var_mods=5, fixed_mods=modlist.DEFAULT_FIXED,
                variable_mods=modlist.DEFAULT_VARIABLE, met_excision=True)
LIB_COLUMNS = ("Product.Mz", "ProductMz", "FragmentMz")  # a table with one of these is a library
PREDICTORS = ("diann", "alphapeptdeep")
APD_ENV = "fastdia-apd"  # conda env from environment-alphapeptdeep.yml


def add_settings_args(ap):
    ap.add_argument("--missed-cleavages", type=int, default=DEFAULTS["missed_cleavages"])
    ap.add_argument("--min-length", type=int, default=DEFAULTS["min_length"])
    ap.add_argument("--max-length", type=int, default=DEFAULTS["max_length"])
    ap.add_argument("--min-charge", type=int, default=DEFAULTS["min_charge"])
    ap.add_argument("--max-charge", type=int, default=DEFAULTS["max_charge"])
    ap.add_argument("--min-mz", type=float, default=DEFAULTS["min_mz"])
    ap.add_argument("--max-mz", type=float, default=DEFAULTS["max_mz"])
    ap.add_argument("--var-mods", type=int, default=DEFAULTS["var_mods"],
                    help="max variable modifications per peptide (default 5)")
    ap.add_argument("--fixed-mods", default=DEFAULTS["fixed_mods"],
                    help="fixed modifications, comma-separated, as listed by 'fastdia mods' (default "
                         "Carbamidomethyl (C); none for none)")
    ap.add_argument("--variable-mods", default=DEFAULTS["variable_mods"],
                    help="variable modifications (default Acetyl (Protein N-term), Oxidation (M))")
    ap.add_argument("--no-met-excision", dest="met_excision", action="store_false",
                    help="do not also digest proteins without their initiator Met (default: both)")


def add_library_args(ap):
    ap.add_argument("--diann", help="DIA-NN executable, used to generate or convert a library")
    ap.add_argument("--library", help="use this library: a ready .fdlib, the label or name of one in the library "
                                      "folder (see --list), or a file to import (.predicted.speclib, .parquet, .tsv)")
    ap.add_argument("--label", help="name to store with a newly made library (e.g. HeLa), to select it later "
                                    "with --library NAME")
    ap.add_argument("--lib-dir", help="library folder (default $FASTDIA_LIB_DIR or ~/.fastdia/libraries)")
    ap.add_argument("--generate", action="store_true",
                    help="generate with the chosen --predictor without asking if none is found")
    ap.add_argument("--predictor", choices=PREDICTORS, default="diann",
                    help="step 2 predictor for a new library: diann (default) or alphapeptdeep")
    ap.add_argument("--apd-python", help="python of the AlphaPeptDeep environment (default $FASTDIA_APD_PYTHON, "
                                         "this python if it has peptdeep, else 'conda run -n fastdia-apd python')")
    ap.add_argument("--apd-instrument", default="Lumos",
                    help="AlphaPeptDeep MS2 model instrument: Lumos, QE, Exploris480, Astral, timsTOF, ... (default Lumos)")
    ap.add_argument("--apd-nce", type=float, default=30.0, help="AlphaPeptDeep collision energy (default 30)")
    ap.add_argument("--apd-device", default="cpu", help="AlphaPeptDeep device for --apd-backend python: cpu, gpu or "
                                                         "mps (default cpu)")
    ap.add_argument("--apd-backend", choices=["fastdia", "python"], default="fastdia",
                    help="who runs AlphaPeptDeep's models: fastdia (default, C++ inside fastdia predict-lib, no PyTorch) "
                         "or python (peptdeep in the fastdia-apd environment)")
    ap.add_argument("--apd-model", help="AlphaPeptDeep weights for --apd-backend fastdia (default $FASTDIA_MODEL_DIR or "
                                        "~/.fastdia/models/alphapeptdeep-v3.fdmodel; made by tools/apd_weights.py "
                                        "on first use)")
    ap.add_argument("--yes", action="store_true", help="never ask; fail if no library can be found or made")
    ap.add_argument("--decoys", choices=["predicted", "mutated"], default="predicted",
                    help="fastdia only. predicted (default): DIA-NN also predicts a shuffled copy of the FASTA, used as decoys; "
                         "mutated: fastdia mutates two residues of each target (faster to build, but ~2x the real "
                         "FDR in an entrapment test, docs/reports/fastdia-id-gap.md)")


def uniprot_fasta(spec):
    """A FASTA path stays as it is; a UniProt proteome ID or name (human, UP000005640) is downloaded once."""
    import fetch_fasta
    return fetch_fasta.resolve(spec, log=lambda m: print(m, file=sys.stderr))


def settings_of(a):
    s = {k: getattr(a, k) for k in DEFAULTS}
    s["fixed_mods"] = modlist.normalise(s["fixed_mods"])  # canonical names, so the library name is stable
    s["variable_mods"] = modlist.normalise(s["variable_mods"])
    return s


def key_settings(a, settings):
    """What the library name depends on. DIA-NN keeps the original key (existing libraries stay found);
    AlphaPeptDeep adds the predictor and its instrument/NCE, so both libraries can live side by side."""
    if getattr(a, "predictor", "diann") == "alphapeptdeep":
        return dict(settings, predictor="alphapeptdeep", instrument=a.apd_instrument, nce=a.apd_nce)
    return settings


def apd_description(a):
    how = "peptdeep" if getattr(a, "apd_backend", "fastdia") == "python" else "fastdia C++ inference"
    return f"AlphaPeptDeep pretrained (instrument {a.apd_instrument}, nce {a.apd_nce:g}; {how})"


def settings_of_defaults():
    return settings_of(argparse.Namespace(**DEFAULTS))


def settings_flags(s, keys=None):
    """Same settings as fastdia command-line options (only `keys` if given)."""
    out = []
    for k in DEFAULTS:
        if keys is not None and k not in keys:
            continue
        if k == "met_excision":
            out += [] if s[k] else ["--no-met-excision"]
        else:
            out += ["--" + k.replace("_", "-"), str(s[k])]
    return out


def diann_digest_flags(s):
    """DIA-NN options for the same digest as fastdia: trypsin (no cut before P), fixed CAM C, Met-ox."""
    f = ["--cut", "K*,R*,!*P", "--missed-cleavages", str(s["missed_cleavages"]),
         "--min-pep-len", str(s["min_length"]), "--max-pep-len", str(s["max_length"]),
         "--min-pr-charge", str(s["min_charge"]), "--max-pr-charge", str(s["max_charge"]),
         "--min-pr-mz", str(s["min_mz"]), "--max-pr-mz", str(s["max_mz"]), "--var-mods", str(s["var_mods"])]
    f += modlist.diann_flags(s.get("fixed_mods", modlist.DEFAULT_FIXED),
                             s.get("variable_mods", modlist.LEGACY_VARIABLE) if s["var_mods"] > 0 else "none")
    if s.get("met_excision"):
        f += ["--met-excision"]
    return f


def lib_dir(a):
    d = a.lib_dir or os.environ.get("FASTDIA_LIB_DIR") or os.path.join(os.path.expanduser("~"), ".fastdia", "libraries")
    os.makedirs(d, exist_ok=True)
    return d


def library_key(fasta, settings):
    settings = dict(settings)
    # libraries made before modifications could be chosen (fastdia < 0.0.6) keep their names
    if (settings.get("fixed_mods") == "Carbamidomethyl (C)" and settings.get("variable_mods") == "Oxidation (M)"
            and settings.get("met_excision") is False):
        for k in ("fixed_mods", "variable_mods", "met_excision"):
            settings.pop(k)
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
    print(f"messages are also saved in {log}", file=sys.stderr, flush=True)
    logged = 0.0
    with open(log, "a", encoding="utf-8") as f:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                             text=True, encoding="utf-8", errors="replace", bufsize=1)
        for line in p.stdout:
            print(line, end="", file=sys.stderr, flush=True)
            if line.startswith("progress:"):  # the log keeps one a minute
                if time.time() - logged < 60:
                    continue
                logged = time.time()
            f.write(line)
            f.flush()
        code = p.wait()
    if code != 0:
        sys.exit(f"command failed ({code}); see {log}")


def is_library_table(path):
    if path.endswith(".parquet"):
        pq = require("pyarrow.parquet", "reading a .parquet library")
        names = pq.ParquetFile(path).schema_arrow.names
    else:
        with open(path) as f:
            names = f.readline().replace(",", "\t").strip().split("\t")
    return any(c in names for c in LIB_COLUMNS)


def parquet_to_tsv(src, dst):
    pq = require("pyarrow.parquet", "converting a .parquet library")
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


DECOY_SEED = 20261216


def decoy_fasta(fasta, out):
    """Shuffled copy of the FASTA (residues shuffled inside each tryptic segment, K/R kept at its end), so
    every target peptide has a decoy of the same composition and length. The same segment gets the same decoy in every
    protein, so near-copies of a protein (TrEMBL, isoforms) do not multiply the decoys. Accessions get a DECOY_ prefix."""
    from entrapment import shuffle_tryptic
    import random
    rng = random.Random(DECOY_SEED)
    name, seq, seen = None, [], {}

    def flush(f):
        if name is not None:
            acc = name.split()[0]
            f.write(f">DECOY_{acc}\n{shuffle_tryptic(''.join(seq), rng, seen=seen)}\n")

    with open(fasta) as src, open(out + ".part", "w") as f:
        for line in src:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                flush(f)
                name, seq = line[1:], []
            elif line:
                seq.append(line.strip())
        flush(f)
    os.replace(out + ".part", out)
    return out


def decoy_table(fastdia, a, d, name, settings, log):
    """Decoys for a.fasta as a TSV table: its shuffled copy predicted by the same predictor as the targets,
    made once and kept next to the library."""
    tsv = os.path.join(d, name + ".decoys.tsv")
    if os.path.exists(tsv):
        return tsv
    apd = getattr(a, "predictor", "diann") == "alphapeptdeep"
    if not apd and not getattr(a, "diann", None):
        sys.exit("--decoys predicted needs --diann (DIA-NN predicts the shuffled decoy FASTA once per library); "
                 "or use --decoys mutated")
    fa = decoy_fasta(a.fasta, os.path.join(d, name + ".decoys.fasta"))
    print(f"predicting decoys from {fa} with {'AlphaPeptDeep' if apd else 'DIA-NN'} (once per FASTA + settings)",
          file=sys.stderr)
    if apd:
        out = generate_with_alphapeptdeep(fastdia, fa, settings, d, name + ".decoys", a, log)
        os.replace(out, tsv)
        tmp = [fa]
    else:
        spec = generate_with_diann(a.diann, fa, settings, d, name + ".decoys", getattr(a, "threads", 0), log)
        pq = speclib_to_parquet(a.diann, spec, d, name + ".decoys", getattr(a, "threads", 0), log)
        parquet_to_tsv(pq, tsv)
        tmp = [spec, pq, fa]
    for p in tmp:
        if os.path.exists(p):
            os.remove(p)
    return tsv


def fdlib_name(name, a):
    return name + (".pdecoy" if getattr(a, "decoys", "mutated") == "predicted" else "")


def apd_python(a):
    """Command prefix that runs python in the AlphaPeptDeep environment."""
    exe = a.apd_python or os.environ.get("FASTDIA_APD_PYTHON")
    if exe:
        return [exe]
    if importlib.util.find_spec("peptdeep") is not None:  # this python already has it
        return [sys.executable]
    conda = shutil.which("conda") or shutil.which("mamba") or shutil.which("micromamba")
    if conda:
        return [conda, "run", "-n", APD_ENV, "python"]
    sys.exit("AlphaPeptDeep needs its own environment: conda env create -f environment-alphapeptdeep.yml, "
             "then pass --apd-python <that env>/bin/python (or set FASTDIA_APD_PYTHON). See docs/usage.md section 4.")


def generate_with_alphapeptdeep(fastdia, fasta, settings, d, name, a, log):
    """Step 1 in fastdia (fastdia digest), step 2 with AlphaPeptDeep; returns the library table."""
    prec = os.path.join(d, name + ".precursors.tsv")
    out = os.path.join(d, name + ".tsv")
    t0 = time.time()
    run([fastdia, "digest", "--fasta", fasta, "--out", prec] + settings_flags(settings), log)
    cmd = apd_python(a) + [os.path.join(os.path.dirname(os.path.abspath(__file__)), "alphapeptdeep_library.py"),
                           "--precursors", prec, "--out", out, "--instrument", a.apd_instrument,
                           "--nce", str(a.apd_nce), "--device", a.apd_device]
    threads = getattr(a, "threads", 0) or os.cpu_count() or 1
    if a.apd_device == "cpu" and threads > 1:
        cmd += ["--processes", str(threads), "--threads", "1"]  # ~1.5x faster than one process with N threads
    else:
        cmd += ["--threads", str(threads)]
    run(cmd, log)
    os.remove(prec)
    print(f"AlphaPeptDeep library: {out} ({time.time() - t0:.0f} s)", file=sys.stderr)
    return out


def bundled_apd_model(fastdia):
    """The .fdmodel that the release packages install next to the fastdia binary (docs/install.md), or None."""
    exe = shutil.which(fastdia) or fastdia
    d = os.path.dirname(os.path.abspath(exe))
    for p in (os.path.join(d, "..", "share", "fastdia", "models"), os.path.join(d, "models")):
        p = os.path.normpath(os.path.join(p, "alphapeptdeep-v3.fdmodel"))
        if os.path.exists(p):
            return p
    return None


def apd_model(a, fastdia=None):
    """The .fdmodel for fastdia's own AlphaPeptDeep inference: --apd-model, else the converted file in
    ~/.fastdia/models, else the one installed with fastdia, else converted from the release once."""
    import apd_weights
    path = getattr(a, "apd_model", None) or apd_weights.default_out()
    if not getattr(a, "apd_model", None) and not os.path.exists(path) and fastdia:
        path = bundled_apd_model(fastdia) or path
    if not os.path.exists(path):
        print(f"converting AlphaPeptDeep's pretrained models for fastdia (once): {path}", file=sys.stderr)
        subprocess.check_call([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "apd_weights.py"),
                               "--out", path])
    return path


def generate_with_fastdia_apd(fastdia, a, settings, d, name, log):
    """Steps 1-4 in one fastdia call (predict-lib): digest, AlphaPeptDeep MS2/RT in C++, decoys from the shuffled
    FASTA predicted by the same model (or mutated), flatten. Writes <name>[.pdecoy].fdlib and its .json."""
    fd = os.path.join(d, fdlib_name(name, a) + ".fdlib")
    t0 = time.time()
    threads = getattr(a, "threads", 0)
    label = getattr(a, "label", None)
    run([fastdia, "predict-lib", "--fasta", a.fasta, "--out-lib", fd, "--model", apd_model(a, fastdia),
         "--instrument", a.apd_instrument, "--nce", str(a.apd_nce), "--decoys", getattr(a, "decoys", "predicted")]
        + settings_flags(settings) + (["--threads", str(threads)] if threads else [])
        + (["--label", label] if label else []), log)
    with open(os.path.join(d, fdlib_name(name, a) + ".json"), "w") as f:
        json.dump(dict(source="fastdia predict-lib", fasta=os.path.abspath(a.fasta), label=label or "",
                       predictor=apd_description(a), settings=settings, decoys=getattr(a, "decoys", "predicted"),
                       created=time.ctime()), f, indent=2)
    print(f"AlphaPeptDeep library (fastdia): {fd} ({time.time() - t0:.0f} s)", file=sys.stderr)
    return fd


def generate(fastdia, a, settings, d, name, log):
    if a.predictor == "alphapeptdeep" and getattr(a, "apd_backend", "fastdia") == "fastdia":
        return generate_with_fastdia_apd(fastdia, a, settings, d, name, log)
    if a.predictor == "alphapeptdeep":
        return generate_with_alphapeptdeep(fastdia, a.fasta, settings, d, name, a, log)
    return generate_with_diann(a.diann, a.fasta, settings, d, name, getattr(a, "threads", 0), log)


def to_fdlib(fastdia, source, d, name, settings, a, log):
    """Bring any supported library to <name>.fdlib through the chain speclib -> parquet -> tsv -> fdlib.
    With --decoys predicted the result is <name>.pdecoy.fdlib (the target files keep <name>)."""
    src = source
    fdn = fdlib_name(name, a)
    if src.endswith(".fdlib"):
        if os.path.abspath(src) != os.path.abspath(os.path.join(d, fdn + ".fdlib")):
            shutil.copyfile(src, os.path.join(d, fdn + ".fdlib"))
        return os.path.join(d, fdn + ".fdlib")
    if src.endswith(".speclib"):
        src = speclib_to_parquet(a.diann, src, d, name, getattr(a, "threads", 0), log)
    if src.endswith(".parquet"):
        tsv = os.path.join(d, name + ".tsv")
        parquet_to_tsv(src, tsv)
        src = tsv
    fd = os.path.join(d, fdn + ".fdlib")
    label = getattr(a, "label", None)
    decoys = []
    if getattr(a, "decoys", "mutated") == "predicted":
        if getattr(a, "fasta", None):
            decoys = ["--decoy-lib", decoy_table(fastdia, a, d, name, settings, log)]
        else:
            sys.exit("--decoys predicted needs --fasta (the decoys are predicted from its shuffled copy); "
                     "or use --decoys mutated")
    made_by_apd = getattr(a, "predictor", "diann") == "alphapeptdeep" and not getattr(a, "library", None)
    predictor = apd_description(a) if made_by_apd else ("DIA-NN built-in predictor" if not getattr(a, "library", None)
                                                         else "imported table")
    run([fastdia, "import-lib", "--lib", src, "--out-lib", fd, "--predictor", predictor] + settings_flags(settings)
        + decoys + (["--label", label] if label else [])
        + (["--fasta", a.fasta] if getattr(a, "fasta", None) else []), log)  # gene names for gene-level FDR
    with open(os.path.join(d, fdn + ".json"), "w") as f:
        json.dump(dict(source=os.path.abspath(source), fasta=os.path.abspath(a.fasta) if a.fasta else "",
                       label=label or "", predictor=predictor, settings=settings,
                       decoys=getattr(a, "decoys", "mutated"), created=time.ctime()), f, indent=2)
    return fd


def read_meta(fdlib):
    meta = fdlib[: -len(".fdlib")] + ".json"
    if os.path.exists(meta):
        with open(meta) as f:
            return json.load(f)
    return {}


def list_libraries(d):
    """The .fdlib files in the library folder with their label, settings and source."""
    out = []
    if not os.path.isdir(d):
        return out
    for f in sorted(os.listdir(d)):
        if f.endswith(".fdlib"):
            p = os.path.join(d, f)
            m = read_meta(p)
            out.append(dict(path=p, name=f[: -len(".fdlib")], label=m.get("label", ""), predictor=m.get("predictor", ""),
                            fasta=m.get("fasta", ""), source=m.get("source", ""), created=m.get("created", ""),
                            settings=m.get("settings", {}), mb=os.path.getsize(p) / 1e6))
    return out


def find_by_name(d, ref):
    """A library in the folder whose label, name or name stem matches ref (case-insensitive)."""
    r = ref.lower()
    hits = [x for x in list_libraries(d) if r in (x["label"].lower(), x["name"].lower())]
    if not hits:
        hits = [x for x in list_libraries(d) if x["name"].lower().split(".")[0] == r]
    if len(hits) > 1:
        sys.exit(f"--library {ref} matches {len(hits)} libraries in {d}; give the full name:\n  "
                 + "\n  ".join(x["name"] for x in hits))
    return hits[0]["path"] if hits else None


def find_existing(d, name, fasta, fdn=None, predictor="diann"):
    """Libraries already in the default folder for this key, then candidates next to the FASTA
    (DIA-NN only: a library found next to the FASTA says nothing about which predictor made it)."""
    p = os.path.join(d, (fdn or name) + ".fdlib")
    if os.path.exists(p):
        return p, []
    for ext in (".tsv", ".parquet", ".predicted.speclib"):
        p = os.path.join(d, name + ext)
        if os.path.exists(p):
            return p, []
    if predictor != "diann":
        return None, []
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
    if a.library and not os.path.exists(a.library):
        found = find_by_name(d, a.library)
        if not found:
            sys.exit(f"--library {a.library}: no such file, and no library with that label or name in {d} "
                     "(see --list)")
        a.library = found
    if a.library and a.library.endswith(".fdlib"):
        print(f"library: {a.library} (steps 1-4 reused)", file=sys.stderr)
        return a.library  # ready to search: used in place, settings stored inside it
    if not a.fasta:
        sys.exit("give --fasta (to find or make its library) or --library (a ready .fdlib or its label)")
    name = library_key(a.fasta, key_settings(a, settings))
    log = os.path.join(d, name + ".log")
    if a.library:
        return to_fdlib(fastdia, a.library, d, name, settings, a, log)
    found, cands = find_existing(d, name, a.fasta, fdlib_name(name, a), getattr(a, "predictor", "diann"))
    if found:
        print(f"library: {found}", file=sys.stderr)
        return found if found.endswith(".fdlib") else to_fdlib(fastdia, found, d, name, settings, a, log)
    who = "AlphaPeptDeep" if a.predictor == "alphapeptdeep" else "DIA-NN"
    print(f"No {who}-predicted library for {os.path.basename(a.fasta)} with these settings in {d}", file=sys.stderr)
    if a.generate:
        return to_fdlib(fastdia, generate(fastdia, a, settings, d, name, log), d, name, settings, a, log)
    if a.yes or not sys.stdin.isatty():
        sys.exit("give --library FILE to import one, or --generate to predict it (--diann PATH for DIA-NN, "
                 "or --predictor alphapeptdeep)")
    print("Options:", file=sys.stderr)
    opts = {}
    for i, c in enumerate(cands, 1):
        print(f"  [{i}] import {c}", file=sys.stderr)
        opts[str(i)] = c
    print("  [g] generate it now with DIA-NN" + ("" if a.diann else " (needs --diann)"), file=sys.stderr)
    print("  [a] generate it now with AlphaPeptDeep (pre-trained, run inside fastdia)", file=sys.stderr)
    print("  [p] give the path of a library to import", file=sys.stderr)
    print("  [q] quit", file=sys.stderr)
    r = ask("> ", set(opts) | {"g", "a", "p", "q"})
    if r == "q":
        sys.exit(1)
    if r in ("g", "a"):
        if r == "g" and not a.diann:
            a.diann = input("path to the DIA-NN executable: ").strip()
        if (r == "a") != (a.predictor == "alphapeptdeep"):  # the library name depends on the predictor
            a.predictor = "alphapeptdeep" if r == "a" else "diann"
            name = library_key(a.fasta, key_settings(a, settings))
            log = os.path.join(d, name + ".log")
        return to_fdlib(fastdia, generate(fastdia, a, settings, d, name, log), d, name, settings, a, log)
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


def print_libraries(d):
    libs = list_libraries(d)
    print(f"{len(libs)} libraries in {d}")
    for x in libs:
        s = x["settings"]
        st = (f"mc {s.get('missed_cleavages')}, len {s.get('min_length')}-{s.get('max_length')}, "
              f"z {s.get('min_charge')}-{s.get('max_charge')}, m/z {s.get('min_mz')}-{s.get('max_mz')}, "
              f"var mods {s.get('var_mods')}") if s else "settings: see fastdia lib-info"
        print(f"  {x['label'] or '-':<12} {x['name']}  ({x['mb']:.0f} MB, {x['created'] or '?'})\n"
              f"               FASTA {x['fasta'] or '?'}; {st}\n"
              f"               predictor: {x['predictor'] or 'see fastdia lib-info'}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", help="FASTA file, or a UniProt proteome ID or name (UP000005640, human, mouse, yeast, ...), downloaded once")
    ap.add_argument("--fastdia", default="build/fastdia")
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--list", action="store_true", help="list the libraries in the library folder and exit")
    add_library_args(ap)
    add_settings_args(ap)
    a = ap.parse_args()
    if a.fasta:
        a.fasta = uniprot_fasta(a.fasta)
    if a.list:
        print_libraries(lib_dir(a))
        return
    print(resolve_library(a, a.fastdia))


if __name__ == "__main__":
    main()
