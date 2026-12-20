#!/usr/bin/env python3
"""End-to-end test of the library workflow without a real DIA-NN.

A fake 'diann' (this file, called with --fake-diann) answers the two DIA-NN calls the
workflow makes: predicting a library from a FASTA (it copies the simulated 'true' library)
and converting a library to .parquet. Needs pandas + pyarrow.

  python3 tools/test_workflow.py build/fastdia
  python3 tools/test_workflow.py build/fastdia --apd-python PATH   # also step 2 with real AlphaPeptDeep (peptdeep)
  python3 tools/test_workflow.py build/fastdia --apd-native        # also step 2 with fastdia predict-lib
                                                                    # (downloads AlphaPeptDeep's weights once)
"""
import os
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _deps import require  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def fake_diann(argv):
    args = dict(zip(argv[::2], argv[1::2])) if False else {}
    i = 0
    flags = set()
    while i < len(argv):
        if i + 1 < len(argv) and not argv[i + 1].startswith("--"):
            args[argv[i]] = argv[i + 1]
            i += 2
        else:
            flags.add(argv[i])
            i += 1
    pd = require("pandas", "the workflow test")
    require("pyarrow", "the workflow test")
    truth = os.environ["FAKE_DIANN_LIBRARY"]  # the simulated library, TSV
    if "--fasta-search" in flags:  # predict: write <out-lib stem>.predicted.speclib
        out = args["--out-lib"]
        spec = out[: -len(".parquet")] + ".predicted.speclib"
        if args.get("--fasta", "").endswith(".decoys.fasta"):  # --decoys predicted: a decoy-like library
            t = pd.read_csv(truth, sep="\t")
            t = t[~t["Modified.Sequence"].str.contains("(", regex=False)].copy()

            def rev(s):  # pseudo-reverse: same composition, last residue kept
                return s[-2::-1] + s[-1] if len(s) > 2 else s

            t["Modified.Sequence"] = t["Modified.Sequence"].map(rev)
            if "Stripped.Sequence" in t:
                t["Stripped.Sequence"] = t["Stripped.Sequence"].map(rev)
            t["Precursor.Id"] = t["Modified.Sequence"] + t["Precursor.Charge"].astype(str)
            t["Product.Mz"] = t["Product.Mz"] + 7.31  # fragments that match nothing in the simulated run
            t.to_csv(spec, sep="\t", index=False)
        else:
            shutil.copyfile(truth, spec)  # stands in for DIA-NN's binary format
        return 0
    if "--lib" in args and "--out-lib" in args:  # convert
        pd.read_csv(args["--lib"], sep="\t").to_parquet(args["--out-lib"])
        return 0
    print("fake diann: unexpected call", argv, file=sys.stderr)
    return 2


def main():
    require("pandas", "the workflow test")  # check up front: the fake DIA-NN needs them too
    require("pyarrow", "the workflow test")
    if len(sys.argv) > 1 and sys.argv[1] == "--fake-diann":
        sys.exit(fake_diann(sys.argv[2:]))
    argv = sys.argv[1:]
    apd = None
    native = "--apd-native" in argv
    if native:
        argv.remove("--apd-native")
    if "--apd-python" in argv:
        i = argv.index("--apd-python")
        apd = argv[i + 1]
        del argv[i:i + 2]
    fastdia = os.path.abspath(argv[0] if argv else "build/fastdia")
    d = tempfile.mkdtemp()
    fasta, mzml, lib = (os.path.join(d, f) for f in ("syn.fasta", "syn.mzML", "truth.tsv"))
    subprocess.check_call([fastdia, "simulate", "--proteins", "300", "--out-mzml", mzml, "--out-fasta", fasta,
                           "--out-lib", lib])
    fake = os.path.join(d, "diann.cmd" if os.name == "nt" else "diann")
    with open(fake, "w") as f:
        if os.name == "nt":
            f.write(f'@"{sys.executable}" "{os.path.abspath(__file__)}" --fake-diann %*\n')
        else:
            f.write(f'#!/bin/sh\nexec "{sys.executable}" "{os.path.abspath(__file__)}" --fake-diann "$@"\n')
    os.chmod(fake, 0o755)
    env = dict(os.environ, FAKE_DIANN_LIBRARY=lib, FASTDIA_LIB_DIR=os.path.join(d, "libs"))
    run = [sys.executable, os.path.join(HERE, "fastdia_run.py"), "--fasta", fasta, "--run", mzml,
           "--fastdia", fastdia, "--diann", fake, "--yes"]

    # 1. nothing in the library folder and --yes: must fail with a hint
    p = subprocess.run(run + ["--out", os.path.join(d, "r0.tsv")], env=env, capture_output=True, text=True)
    assert p.returncode != 0 and "--generate" in p.stderr, p.stderr
    # 2. --generate: fake DIA-NN predicts, converts; fastdia imports and searches (scout top 3)
    subprocess.check_call(run + ["--generate", "--scout-top", "3", "--out", os.path.join(d, "r1.tsv")], env=env)
    libs = os.listdir(os.path.join(d, "libs"))
    assert any(f.endswith(".fdlib") for f in libs) and any(f.endswith(".predicted.speclib") for f in libs), libs
    # 3. second run finds the library in the default folder (no --generate, no DIA-NN call needed)
    subprocess.check_call(run[:-3] + ["--yes", "--out", os.path.join(d, "r2.tsv")],
                          env=dict(env, FAKE_DIANN_LIBRARY="/nonexistent"))
    n = sum(1 for _ in open(os.path.join(d, "r2.tsv"))) - 1
    assert n > 1000, n
    # 4. import a .parquet given by the user into a fresh folder
    pd = require("pandas", "the workflow test")
    require("pyarrow", "the workflow test")
    pq = os.path.join(d, "user_lib.parquet")
    pd.read_csv(lib, sep="\t").to_parquet(pq)
    libs2 = dict(env, FASTDIA_LIB_DIR=os.path.join(d, "libs2"))
    subprocess.check_call(run + ["--library", pq, "--label", "HeLa", "--out", os.path.join(d, "r3.tsv")], env=libs2)
    # 5. reuse the saved library by its label, with no FASTA and no DIA-NN: steps 1-4 skipped
    reuse = [sys.executable, os.path.join(HERE, "fastdia_run.py"), "--library", "hela", "--run", mzml,
             "--fastdia", fastdia, "--yes", "--out", os.path.join(d, "r4.tsv")]
    p = subprocess.run(reuse, env=dict(libs2, FAKE_DIANN_LIBRARY="/nonexistent"), capture_output=True, text=True)
    assert p.returncode == 0 and "steps 1-4 reused" in p.stderr and "[HeLa]" in p.stderr, p.stderr
    with open(os.path.join(d, "r3.tsv")) as f3, open(os.path.join(d, "r4.tsv")) as f4:
        assert f3.read() == f4.read(), "same library, same run: reports must match"
    lst = subprocess.run([sys.executable, os.path.join(HERE, "fastdia_run.py"), "--list"], env=libs2,
                         capture_output=True, text=True, check=True).stdout
    assert "HeLa" in lst and "1 libraries" in lst, lst
    # 6. an unknown label fails with a hint
    p = subprocess.run(reuse[:3] + ["nope"] + reuse[4:], env=libs2, capture_output=True, text=True)
    assert p.returncode != 0 and "--list" in p.stderr, p.stderr
    if apd:
        test_alphapeptdeep(fastdia, apd, fasta, mzml, d, env)
    if native:
        test_alphapeptdeep_native(fastdia, fasta, mzml, d, env)
    print(f"workflow test passed ({n} precursors at 1% FDR with the imported library)")


def test_alphapeptdeep(fastdia, apd, fasta, mzml, d, env):
    """7. --predictor alphapeptdeep --apd-backend python: fastdia digests, peptdeep predicts, fastdia imports and
    searches. The synthetic run was made with the stand-in predictor, so only the plumbing is checked, not IDs."""
    env = dict(env, FASTDIA_LIB_DIR=os.path.join(d, "libs-apd"), FAKE_DIANN_LIBRARY="/nonexistent")
    base = [sys.executable, os.path.join(HERE, "fastdia_run.py"), "--fasta", fasta, "--run", mzml, "--fastdia", fastdia,
            "--yes"]
    run = base + ["--predictor", "alphapeptdeep", "--apd-backend", "python", "--apd-python", apd, "--threads", "2"]
    subprocess.check_call(run + ["--generate", "--label", "apd", "--out", os.path.join(d, "r5.tsv")], env=env)
    libs = os.listdir(env["FASTDIA_LIB_DIR"])
    fd = [f for f in libs if f.endswith(".fdlib")]
    assert len(fd) == 1 and not any(f.endswith(".precursors.tsv") for f in libs), libs
    info = subprocess.run([fastdia, "lib-info", os.path.join(env["FASTDIA_LIB_DIR"], fd[0])], capture_output=True,
                          text=True, check=True).stdout
    assert "predictor=AlphaPeptDeep" in info.replace(": ", "="), info
    digest = os.path.join(d, "digest.tsv")
    subprocess.check_call([fastdia, "digest", "--fasta", fasta, "--out", digest])
    n_digest = sum(1 for _ in open(digest)) - 1
    n_lib = int(info.split("n_targets=")[1].split()[0])
    assert n_lib == n_digest, (n_lib, n_digest)  # every digested precursor got a prediction
    # the AlphaPeptDeep library is found again by its own key; the DIA-NN one is not mixed up with it
    p = subprocess.run(run + ["--out", os.path.join(d, "r6.tsv")], env=env, capture_output=True, text=True)
    assert p.returncode == 0 and "--generate" not in p.stderr, p.stderr
    p = subprocess.run(base + ["--out", os.path.join(d, "r7.tsv")], env=env, capture_output=True, text=True)
    assert p.returncode != 0 and "No DIA-NN-predicted library" in p.stderr, p.stderr
    print(f"AlphaPeptDeep workflow ok ({n_lib} precursors predicted and imported)")


def test_alphapeptdeep_native(fastdia, fasta, mzml, d, env):
    """8. --predictor alphapeptdeep (default backend): fastdia predict-lib runs the models itself, with decoys
    predicted from the shuffled FASTA; the library is found again by its key."""
    env = dict(env, FASTDIA_LIB_DIR=os.path.join(d, "libs-apd-native"), FAKE_DIANN_LIBRARY="/nonexistent")
    run = [sys.executable, os.path.join(HERE, "fastdia_run.py"), "--fasta", fasta, "--run", mzml, "--fastdia", fastdia,
           "--yes", "--predictor", "alphapeptdeep", "--threads", "2"]
    subprocess.check_call(run + ["--generate", "--label", "apdc", "--out", os.path.join(d, "r8.tsv")], env=env)
    fd = [f for f in os.listdir(env["FASTDIA_LIB_DIR"]) if f.endswith(".fdlib")]
    assert len(fd) == 1, fd
    info = subprocess.run([fastdia, "lib-info", os.path.join(env["FASTDIA_LIB_DIR"], fd[0])], capture_output=True,
                          text=True, check=True).stdout
    assert "C++ inference" in info and "decoys=predicted" in info.replace(": ", "="), info
    digest = os.path.join(d, "digest-native.tsv")
    subprocess.check_call([fastdia, "digest", "--fasta", fasta, "--out", digest])
    n_digest = sum(1 for _ in open(digest)) - 1
    n_lib = int(info.split("n_targets=")[1].split()[0])
    assert n_lib == n_digest, (n_lib, n_digest)
    p = subprocess.run(run + ["--out", os.path.join(d, "r9.tsv")], env=env, capture_output=True, text=True)
    assert p.returncode == 0 and "--generate" not in p.stderr, p.stderr
    print(f"AlphaPeptDeep (fastdia predict-lib) workflow ok ({n_lib} precursors)")


if __name__ == "__main__":
    main()
