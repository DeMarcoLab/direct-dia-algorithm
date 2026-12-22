#!/usr/bin/env python3
"""Test of tools/qc/train_qc.py up to the config, and of the UniProt download (tools/fetch_fasta.py), without the
internet or DIA-NN: a local server stands in for UniProt and tools/test_workflow.py's fake DIA-NN predicts.

    python tools/qc/test_train_qc.py build/fastdia
"""
import gzip
import http.server
import json
import os
import subprocess
import sys
import tempfile
import threading
import urllib.parse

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
        subprocess.run([fastdia, "simulate", "--proteins", "120", "--out-mzml", sim + ".mzML", "--out-fasta",
                        sim + ".fasta", "--out-lib", sim + ".tsv"], check=True, capture_output=True)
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
        labels = os.path.join(d, "Report.tsv")
        open(labels, "w").write("R.FileName\tEG.PrecursorId\tEG.Qvalue\tEG.ApexRT\n")
        wd = os.path.join(d, "model")
        cmd = [sys.executable, os.path.join(HERE, "train_qc.py"), "--proteome", "UP000000001", "--entrapment",
               "UP000000002", "--diann", fake, "--fastdia", fastdia, "--workdir", wd, "--runs", d,
               "--labels", labels, "--reference-runs", "s*", "--threads", "2"]
        p = subprocess.run(cmd + ["--until", "fasta"], env=env, capture_output=True, text=True)
        assert p.returncode == 0, p.stdout + p.stderr
        combined = os.path.join(wd, "fasta", "UP000000001+UP000000002.fasta")
        assert open(combined).read().count(">") == 120, "combined FASTA should hold both proteomes"
        p = subprocess.run(cmd + ["--until", "config"], env=env, capture_output=True, text=True)
        assert p.returncode == 0, p.stdout + p.stderr
        cfg = json.load(open(os.path.join(wd, "qc_train.json")))
        assert cfg["library"].endswith(".pdecoy.fdlib") and os.path.isfile(cfg["library"]), cfg["library"]
        ids = open(cfg["entrapment_ids"]).read().split()
        assert ids, "no entrapment precursors listed"
        assert cfg["reference_runs"] == ["sim"] and cfg["runs"] == [os.path.join(d, "*.mzML")], cfg
        # cached download, rerun is a no-op for fasta/library
        p = subprocess.run(cmd + ["--until", "config"], env=env, capture_output=True, text=True)
        assert p.returncode == 0 and "using" in p.stdout, p.stdout + p.stderr
        # FASTA by UniProt ID in the normal library tool
        p = subprocess.run([sys.executable, os.path.join(TOOLS, "fetch_fasta.py"), "UP000000002"], env=env,
                           capture_output=True, text=True)
        assert p.returncode == 0 and p.stdout.strip().endswith("UP000000002_reviewed.fasta"), p.stdout + p.stderr
        srv.shutdown()
        print(f"train_qc test passed ({len(ids)} entrapment precursors)")


if __name__ == "__main__":
    main()
