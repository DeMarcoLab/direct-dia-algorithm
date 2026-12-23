#!/usr/bin/env python3
"""Test of tools/qc/train_qc.py, from the UniProt download (tools/fetch_fasta.py) to a model that `fastdia qc` uses,
without the internet, DIA-NN or real runs: a local server stands in for UniProt, tools/test_workflow.py's fake DIA-NN
predicts, and the runs are simulated and labelled by a normal search. (The training itself: tests/test_qc.cpp.)

    python tools/qc/test_train_qc.py build/fastdia
"""
import concurrent.futures
import gzip
import http.server
import json
import os
import subprocess
import sys
import tempfile
import threading
import urllib.parse

import pyarrow as pa
import pyarrow.csv as csv
import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.dirname(HERE)


def serve(proteomes):
    class H(http.server.BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_GET(self):
            q = urllib.parse.parse_qs(urllib.parse.urlparse(self.path).query).get("query", [""])[0]
            body = next((v for k, v in proteomes.items() if f"proteome:{k}" in q), "")
            data = gzip.compress(body.encode())
            self.send_response(200)
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv


def main():
    fastdia = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "build/fastdia")
    with tempfile.TemporaryDirectory() as d:
        sim = os.path.join(d, "sim")
        runs = os.path.join(d, "runs")
        os.makedirs(runs)

        def simulate(k):  # the same sample; the last 10 proteins of the FASTA are added below, so they are in no run
            subprocess.run([fastdia, "simulate", "--proteins", "60", "--seed", str(k), "--out-mzml",
                            os.path.join(runs, f"run{k}.mzML"), "--out-fasta", f"{sim}{k}.fasta", "--present", "0.6"],
                           check=True, capture_output=True)
        subprocess.run([fastdia, "simulate", "--proteins", "70", "--out-mzml", sim + ".mzML", "--out-fasta",
                        sim + ".fasta", "--out-lib", sim + ".tsv"], check=True, capture_output=True)
        with concurrent.futures.ThreadPoolExecutor(2) as ex:
            list(ex.map(simulate, range(3)))
        entries = open(sim + ".fasta").read().split(">")[1:]
        sample = "".join(">" + e for e in entries[:-10])
        foreign = "".join(">" + e for e in entries[-10:])
        srv = serve({"UP000000001": sample, "UP000000002": foreign})
        fake = os.path.join(d, "diann.cmd" if os.name == "nt" else "diann")
        with open(fake, "w") as f:
            if os.name == "nt":
                f.write(f'@"{sys.executable}" "{os.path.join(TOOLS, "test_workflow.py")}" --fake-diann %*\n')
            else:
                f.write(f'#!/bin/sh\nexec "{sys.executable}" "{os.path.join(TOOLS, "test_workflow.py")}" '
                        f'--fake-diann "$@"\n')
        os.chmod(fake, 0o755)
        env = dict(os.environ, FASTDIA_UNIPROT_URL=f"http://127.0.0.1:{srv.server_address[1]}",
                   FASTDIA_FASTA_DIR=os.path.join(d, "fasta_cache"), FASTDIA_LIB_DIR=os.path.join(d, "libs"),
                   FAKE_DIANN_LIBRARY=sim + ".tsv", NO_PROXY="127.0.0.1,localhost", no_proxy="127.0.0.1,localhost")
        labels = os.path.join(d, "report.parquet")
        wd = os.path.join(d, "model")
        cmd = [sys.executable, os.path.join(HERE, "train_qc.py"), "--proteome", "UP000000001", "--entrapment",
               "UP000000002", "--diann", fake, "--fastdia", fastdia, "--workdir", wd, "--runs", runs,
               "--labels", labels, "--test-runs", "*2", "--decoys", "mutated", "--threads", "2"]
        p = subprocess.run(cmd + ["--until", "fasta"], env=env, capture_output=True, text=True)
        assert p.returncode == 0, p.stdout + p.stderr
        combined = os.path.join(wd, "fasta", "UP000000001+UP000000002.fasta")
        assert open(combined).read().count(">") == 70, "combined FASTA should hold both proteomes"
        p = subprocess.run(cmd + ["--until", "library"], env=env, capture_output=True, text=True)
        assert p.returncode == 0, p.stdout + p.stderr
        library = p.stdout.strip().splitlines()[-1].split("library: ")[-1]
        assert library.endswith(".fdlib") and os.path.isfile(library), library
        # labels: a normal search, as a DIA-NN .parquet report
        found = os.path.join(d, "found.tsv")
        subprocess.run([fastdia, "search", "--lib", library, "--out", found, "--no-stage2", "--no-protein-evidence"] +
                       [x for k in range(3) for x in ("--run", os.path.join(runs, f"run{k}.mzML"))],
                       check=True, capture_output=True)
        t = csv.read_csv(found, parse_options=csv.ParseOptions(delimiter="\t"))
        pq.write_table(pa.table({"Run": t["run"], "Precursor.Id": t["precursor_id"], "Q.Value": t["qvalue"],
                                 "RT": t["rt_obs"], "Decoy": t["decoy"]}), labels)
        # training; the FASTA and the library are reused
        p = subprocess.run(cmd, env=env, capture_output=True, text=True)
        assert p.returncode == 0 and "using" in p.stdout, p.stdout + p.stderr
        row = open(os.path.join(wd, "test.tsv")).read().splitlines()[1].split("\t")
        assert row[0] == "run2" and int(row[1]) > 0.8 * int(row[2]) > 500 and float(row[3][:-1]) < 5, row  # few counts
        # the model on the runs (their metrics become the normal range), then on one run
        model = os.path.join(wd, "model.fdqc")
        before = open(model).read()
        qc = [fastdia, "qc", "--lib", os.path.join(wd, "panel.fdlib"), "--model", model, "--out", os.path.join(d, "qc.tsv")]
        subprocess.run(qc + ["--set-reference"] + [x for k in range(3) for x in ("--run", os.path.join(runs, f"run{k}.mzML"))],
                       check=True, capture_output=True)
        assert open(model).read().split("reference ")[0] == before[:-len("end\n")], "only the normal range is added"
        report = os.path.join(d, "run2.qc.json")
        assert json.load(open(report))["metrics"]["precursors"] == int(row[1]), "qc finds what the training reported"
        subprocess.run(qc + ["--run", os.path.join(runs, "run2.mzML")], check=True, capture_output=True)
        qc_json = json.load(open(report))
        assert qc_json["status"] in ("ok", "check") and qc_json["reference"], qc_json
        # FASTA by UniProt ID in the normal library tool
        p = subprocess.run([sys.executable, os.path.join(TOOLS, "fetch_fasta.py"), "UP000000002"], env=env,
                           capture_output=True, text=True)
        assert p.returncode == 0 and p.stdout.strip().endswith("UP000000002_reviewed.fasta"), p.stdout + p.stderr
        srv.shutdown()
        print(f"train_qc test passed ({row[1]} precursors in the test run, {row[2]} labelled, real error rate {row[3]})")


if __name__ == "__main__":
    main()
