#!/usr/bin/env python3
"""End-to-end test of the HeLa QC tools on simulated runs (no real data, no DIA-NN).

    python tools/qc/test_qc_workflow.py build/fastdia

Simulates 4 runs of one proteome, searches them normally (their fastdia reports stand in for the
DIA-NN/Spectronaut labels), then runs tools/qc/train_pipeline.py end to end (panel, panel library, training
data, training on 3 runs, test on the 4th, reference) and checks the model, the QC report, resuming and the
Slurm scripts.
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
        # the training pipeline, as a user runs it (fastdia's reports stand in for DIA-NN/Spectronaut labels)
        cfg = {"fastdia": exe, "library": j("full.fdlib"), "runs": [j("run*.mzML")], "labels": reports,
               "label_mode": "consensus", "entrapment_ids": "", "test_runs": ["run3"], "panel_min_frac": 0.25,
               "workdir": j("work"), "threads": 2, "jobs": 2, "model_name": "m", "label": "test-model",
               "train": {"epochs": 4}}
        with open(j("qc_train.json"), "w") as f:
            json.dump(cfg, f)
        pipe = os.path.join(HERE, "train_pipeline.py")
        print(run([py, pipe, "--config", j("qc_train.json"), "all"]))
        rep = json.load(open(j("work", "test", "run3.qc.json")))
        ids_qc = rep["metrics"]["precursors"]
        ids_label = sum(1 for _ in open(reports[3])) - 1
        print(f"run3: qc model {ids_qc} precursors, normal search on the full library {ids_label}")
        assert ids_qc > 0.5 * ids_label, (ids_qc, ids_label)
        model = j("work", "model", "m.fdqc")
        assert "reference " in open(model).read(), "reference metrics missing from the model"
        # every QC run afterwards
        run([exe, "qc", "--lib", j("work", "panel.fdlib"), "--model", model, "--run", runs[3], "--out", j("qc3.tsv"),
             "--threads", "2"])
        rep = json.load(open(j("run3.qc.json")))
        assert rep["status"] in ("ok", "check") and rep["reference"], rep
        print(f"status {rep['status']}, flags {rep['flags']}")
        # resumable: a second run of the pipeline skips finished runs
        out = run([py, pipe, "--config", j("qc_train.json"), "dump"])
        assert out.count("done before") == 4, out
        out = run([py, pipe, "--config", j("qc_train.json"), "slurm"])
        assert os.path.exists(j("work", "slurm", "submit.sh")), out
    print("QC workflow test passed")


if __name__ == "__main__":
    main()
