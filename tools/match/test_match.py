#!/usr/bin/env python3
"""End-to-end test of the matching network on simulated runs (no real data; a few minutes on a CPU).

    python tools/match/test_match.py build/fastdia build/fastdia-match

Species A trains; its library also holds proteins that are not in the runs (entrapment). Species B, with other
proteins, is only tested. This shows that the code works, not how well the network does on real spectra.
"""
import json
import os
import subprocess
import sys
import tempfile

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def run(*cmd):
    print("$ " + " ".join(map(str, cmd)), flush=True)
    r = subprocess.run([str(c) for c in cmd], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if r.returncode:
        print(r.stdout)
        sys.exit("FAILED")
    return r.stdout


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    fd, fm = (os.path.abspath(p) for p in sys.argv[1:3])
    with tempfile.TemporaryDirectory() as tmp:
        d = sys.argv[3] if len(sys.argv) > 3 else tmp  # a folder to keep the results in
        os.makedirs(d, exist_ok=True)
        j = lambda *p: os.path.join(d, *p)  # noqa: E731
        A, ALL = 200, 600  # proteins 1-200: species A; 201-400: entrapment; 401-600: species B
        run(fd, "simulate", "--proteins", ALL, "--out-mzml", j("B1.mzML"), "--out-fasta", j("all.fasta"), "--out-lib", j("all.tsv"),
            "--present", 0.4, "--seed", 21)
        for k in range(1, 5):
            run(fd, "simulate", "--proteins", A, "--out-mzml", j(f"A{k}.mzML"), "--out-fasta", j("a.fasta"), "--present", 0.4, "--seed", k)
        lib = pd.read_csv(j("all.tsv"), sep="\t")
        number = lib["Protein.Ids"].str.split(";").str[0].str[3:].astype(int)
        lib[number <= 2 * A].to_csv(j("A.tsv"), sep="\t", index=False)
        lib[number > 2 * A].to_csv(j("B.tsv"), sep="\t", index=False)
        with open(j("all.fasta")) as f, open(j("entrap.fasta"), "w") as o:
            for rec in f.read().split(">")[1:]:
                if A < int(rec.split()[0][3:]) <= 2 * A:
                    o.write(">" + rec)
        for s in "AB":
            run(fd, "import-lib", "--lib", j(s + ".tsv"), "--out-lib", j(s + ".fdlib"))
        for r in ("A1", "A2", "A3", "A4", "B1"):  # fastdia's own reports stand in for DIA-NN / Spectronaut
            run(fd, "search", "--lib", j(r[0] + ".fdlib"), "--run", j(r + ".mzML"), "--out", j(r + ".labels.tsv"))
        cfg = {"fastdia_match": fm, "fastdia": fd, "workdir": j("work"), "threads": 2, "jobs": 2, "test_runs": ["A4"],
               "samples": [{"name": "A", "role": "train", "library": "A.fdlib", "entrapment_fasta": "entrap.fasta",
                            "runs": ["A*.mzML"], "labels": ["A*.labels.tsv"]},
                           {"name": "B", "role": "test", "library": "B.fdlib", "runs": ["B*.mzML"], "labels": ["B*.labels.tsv"]}],
               "train": {"max_epochs": 6, "batch": 256, "lr": 0.002, "width": 64, "layers": 2, "device": "cpu"}}
        with open(j("match.json"), "w") as f:
            json.dump(cfg, f)
        py, tool = sys.executable, os.path.join(HERE, "match.py")
        print(run(py, tool, "all", j("match.json")))
        t = pd.read_csv(j("work", "test_summary.tsv"), sep="\t").set_index(["run", "method"])
        print(t.T.to_string())
        rules = pd.read_csv(j("work", "rules.tsv"), sep="\t")
        print(rules.to_string())
        for m in ("network", "graph network"):
            for r in ("A4", "B1"):
                assert t.loc[(r, m), "labels_found_percent"] > 60, f"the {m} misses too many known peptides"
            assert t.loc[("A4", m), "real_error_percent"] < 3
            assert t.loc[("B1", m), "found_percent_only_in_this_species"] > 60
        assert len(pd.read_csv(j("work", "compare.tsv"), sep="\t")) == 2
        # the network reads the library and notices traces that do not elute together
        seen = rules.set_index(["run", "method", "change"])["true_match_preferred_percent"]
        for r in ("A4", "B1"):
            for m in ("network", "graph network"):
                assert seen[(r, m, "predicted intensities shuffled")] > 85 and seen[(r, m, "fragments no longer elute together")] > 85
        again = run(py, tool, "extract", j("match.json"))
        assert again.count("done before") == 3, again
        out = run(py, tool, "score", j("match.json"), "--run", j("A1.mzML"), "--library", j("A.fdlib"), "--out", j("one.tsv"),
                  "--network", "graph")
        assert "precursors" in out and os.path.getsize(j("one.tsv")) > 10000
        # learning without labels, in the same folder: the runs are cut out again with unreported targets, and the two
        # trained networks are kept
        cfg["networks"] = ["set", "graph", "set+pretrain", "graph+pretrain+errors"]
        cfg["unlabelled"] = 4000
        cfg["train"]["max_epochs"] = 2
        with open(j("match.json"), "w") as f:
            json.dump(cfg, f)
        out = "".join(run(py, tool, step, j("match.json")) for step in ("extract", "train", "test"))
        print(out)
        assert "done before" not in out and out.count("exists; delete it") == 2, out
        t = pd.read_csv(j("work", "test_summary.tsv"), sep="\t").set_index(["run", "method"])
        for m in ("network, pretrained", "graph network, pretrained + errors"):
            for r in ("A4", "B1"):
                assert t.loc[(r, m), "labels_found_percent"] > 60, f"the {m} misses too many known peptides"
                assert t.loc[(r, m), "found_percent_weakest_tenth"] <= 100
            assert t.loc[("A4", m), "real_error_percent"] < 3
        assert len(pd.read_csv(j("work", "compare.tsv"), sep="\t")) == 6
    print("matching network test passed")


if __name__ == "__main__":
    main()
