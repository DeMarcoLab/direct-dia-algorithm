#!/usr/bin/env python3
"""End-to-end test of the HeLa QC tools on simulated runs (no real data, no DIA-NN).

    python tools/qc/test_qc_workflow.py build/fastdia

Simulates 4 runs of one proteome, searches them normally (their fastdia reports stand in for the
DIA-NN/Spectronaut labels), builds the panel and the panel library, dumps training data, trains a model on
3 runs, searches the 4th with `fastdia qc --model`, adds a reference and checks the QC report.
"""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def run(cmd):
    print("$ " + " ".join(cmd), flush=True)
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout + r.stderr)
        sys.exit(f"FAILED: {' '.join(cmd)}")
    return r.stdout + r.stderr


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    exe = os.path.abspath(sys.argv[1])
    py = sys.executable
    with tempfile.TemporaryDirectory() as d:
        j = lambda *p: os.path.join(d, *p)  # noqa: E731
        runs = []
        for k, seed in enumerate([11, 12, 13, 14]):
            mz = j(f"run{k}.mzML")
            run([exe, "simulate", "--proteins", "80", "--seed", str(seed), "--present", "0.5",
                 "--out-mzml", mz, "--out-fasta", j("prot.fasta"), "--out-lib", j("lib.tsv")])
            runs.append(mz)
        run([exe, "import-lib", "--lib", j("lib.tsv"), "--out-lib", j("full.fdlib")])
        reports = []
        for k, mz in enumerate(runs):
            run([exe, "search", "--lib", j("full.fdlib"), "--run", mz, "--out", j(f"labels{k}.tsv"), "--threads", "2"])
            reports.append(j(f"labels{k}.tsv"))
        run([py, os.path.join(HERE, "build_panel.py"), "--reports", *reports, "--min-frac", "0.25", "--out", j("panel.tsv")])
        out = run([exe, "subset-lib", "--lib", j("full.fdlib"), "--keep", j("panel.tsv"), "--out-lib", j("panel.fdlib"),
                   "--label", "test-panel"])
        assert "empirical RT for" in out, out
        for k, mz in enumerate(runs):
            run([exe, "qc", "--lib", j("panel.fdlib"), "--run", mz, "--out", j(f"qc_train{k}.tsv"),
                 "--dump-features", j(f"run{k}.features.tsv"), "--threads", "2"])
            run([py, os.path.join(HERE, "make_training_set.py"), "--features", j(f"run{k}.features.tsv"),
                 "--labels", reports[k], "--out", j(f"run{k}.npz")])
        out = run([py, os.path.join(HERE, "train_qc_model.py"), "--data", *[j(f"run{k}.npz") for k in range(4)],
                   "--test-runs", "run3", "--epochs", "4", "--label", "test-model", "--out", j("m.fdqc")])
        print(out)
        out = run([exe, "qc", "--lib", j("panel.fdlib"), "--model", j("m.fdqc"), "--run", runs[3],
                   "--out", j("qc3.tsv"), "--threads", "2"])
        print(out)
        rep = json.load(open(j("run3.qc.json")))
        ids_qc = rep["metrics"]["precursors"]
        ids_label = sum(1 for _ in open(reports[3])) - 1
        print(f"run3: qc model {ids_qc} precursors, normal search on the full library {ids_label}")
        assert rep["status"] == "no reference", rep["status"]
        assert ids_qc > 0.5 * ids_label, (ids_qc, ids_label)
        for k in range(3):
            run([exe, "qc", "--lib", j("panel.fdlib"), "--model", j("m.fdqc"), "--run", runs[k],
                 "--out", j(f"qcref{k}.tsv"), "--qc-json", j(f"ref{k}.qc.json"), "--threads", "2"])
        run([py, os.path.join(HERE, "add_reference.py"), "--model", j("m.fdqc"),
             "--qc-json", *[j(f"ref{k}.qc.json") for k in range(3)], "--set", "entrapment=none (simulated test)"])
        run([exe, "qc", "--lib", j("panel.fdlib"), "--model", j("m.fdqc"), "--run", runs[3], "--out", j("qc3b.tsv"),
             "--threads", "2"])
        rep = json.load(open(j("run3.qc.json")))
        assert rep["status"] in ("ok", "check") and rep["reference"], rep
        print(f"status {rep['status']}, flags {rep['flags']}")
    print("QC workflow test passed")


if __name__ == "__main__":
    main()
