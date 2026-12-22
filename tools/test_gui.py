#!/usr/bin/env python3
"""Checks for tools/gui.py: every fastdia option has a field, the Python tools' options are read, and the local
server runs a job end to end.

    python tools/test_gui.py [--fastdia build/fastdia]
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import gui  # noqa: E402


def known_fastdia_options():
    src = open(os.path.join(ROOT, "app", "main.cpp"), encoding="utf-8").read()
    block = re.search(r"known = \{(.*?)\};", src, re.S).group(1)
    return set(re.findall(r'"([a-z0-9-]+)"', block))


def check_coverage():
    known = known_fastdia_options()
    used = set()
    for _, _, opts in gui.FASTDIA_COMMANDS.values():
        used |= {(o if isinstance(o, str) else o[0]) for o in opts}
    used.discard("file")  # lib-info's positional argument
    missing, stale = known - used, used - known
    assert not missing, f"fastdia options without a GUI field: {sorted(missing)}"
    assert not stale, f"GUI fields fastdia does not know: {sorted(stale)}"
    assert all(o in gui.O for o in used), "an option has no kind/help in gui.O"
    print(f"coverage: all {len(known)} fastdia options have a field")


def call(base, path, token, body=None):
    req = urllib.request.Request(base + path, data=None if body is None else json.dumps(body).encode(),
                                 headers={"X-Token": token, "Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            return r.status, json.loads(r.read() or b"{}") if path != "/" else r.read()
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read() or b"{}")


def wait_job(base, token, jid, limit=300):
    t0 = time.time()
    while time.time() - t0 < limit:
        _, j = call(base, f"/api/job?id={jid}", token)
        if j["status"] not in ("running", "stopping"):
            return j
        time.sleep(0.3)
    raise AssertionError(f"job {jid} did not finish")


def check_server(fastdia):
    token = "test-token"
    with tempfile.TemporaryDirectory() as wd:
        p = subprocess.Popen([sys.executable, os.path.join(HERE, "gui.py"), "--port", "0", "--no-browser",
                              "--token", token, "--workdir", wd, "--fastdia", fastdia],
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        try:
            base = None
            for line in p.stdout:
                m = re.search(r"(http://127\.0\.0\.1:\d+)/", line)
                if m:
                    base = m.group(1)
                    break
            assert base, "server did not start"
            code, page = call(base, "/", "")
            assert code == 200 and b"fastdia" in page
            assert call(base, "/api/spec", "wrong")[0] == 403, "token not checked"
            code, spec = call(base, "/api/spec", token)
            assert code == 200 and not spec["errors"], f"tools not readable: {spec['errors']}"
            assert all(g["form"] in spec["forms"] for g in spec["guided"])
            code, r = call(base, "/api/preview", token, {"form": "fastdia:search", "values": {}})
            assert code == 400 and "needed" in r["error"], r
            code, r = call(base, "/api/run", token, {"form": "fastdia:simulate", "values": {
                "proteins": "30", "out-mzml": "sim.mzML", "out-fasta": "sim.fasta", "out-lib": "sim.tsv"}})
            assert code == 200, r
            j = wait_job(base, token, r["id"])
            assert j["status"] == "done", "\n".join(j["lines"][-20:])
            assert os.path.exists(os.path.join(wd, "sim.mzML"))
            # several runs given as a folder, and a .raw converted first (stand-in converter, not on Windows)
            os.makedirs(os.path.join(wd, "runs"))
            shutil.copy(os.path.join(wd, "sim.mzML"), os.path.join(wd, "runs", "a.mzML"))
            code, r = call(base, "/api/preview", token, {"form": "fastdia:search", "values": {
                "run": "runs\nsim.mzML", "lib": "sim.tsv"}})
            assert code == 200 and r["steps"][-1].count("--run") == 2, r
            if os.name != "nt":
                conv = os.path.join(wd, "fake_trfp.py")
                with open(conv, "w") as f:
                    f.write("#!" + sys.executable + "\nimport sys, shutil, os\n"
                            "a = dict(x.split('=', 1) for x in sys.argv[1:])\n"
                            "shutil.copy(" + repr(os.path.join(wd, "sim.mzML")) + ", os.path.join(a['-o'], "
                            "os.path.splitext(os.path.basename(a['-i']))[0] + '.mzML'))\n")
                os.chmod(conv, 0o755)
                open(os.path.join(wd, "runs", "b.raw"), "w").close()
                assert call(base, "/api/settings", token, {"converter": conv})[0] == 200
                code, r = call(base, "/api/run", token, {"form": "fastdia:qc", "values": {
                    "run": "runs", "lib": "sim.tsv", "out": "qc.tsv"}})
                assert code == 200, r
                j = wait_job(base, token, r["id"])
                assert j["status"] == "done" and len(j["steps"]) == 2, "\n".join(j["lines"][-20:])
                assert os.path.exists(os.path.join(wd, "runs", "b.mzML"))
                assert any(p.endswith("qc.tsv") for p in j["outputs"]), j["outputs"]
                code, r = call(base, "/api/plots?path=qc.tsv", token)
                assert code == 200 and r["kind"] == "report", r
                ids = {p["id"] for p in r["plots"]}
                assert {"n_precursor_id", "rt", "quant", "completeness", "cv", "corr"} <= ids, ids
                assert len(r["info"]["table"]["rows"]) == 2
                code, r = call(base, "/api/plots?path=qc.tsv&run=a", token)
                assert code == 200 and "corr" not in {p["id"] for p in r["plots"]}
                code, r = call(base, "/api/plots?path=.", token)
                assert code == 200 and r["kind"] == "qc history" and r["plots"], r
            code, r = call(base, "/api/run", token, {"form": "py:entrapment.py", "sub": "self-test", "values": {}})
            j = wait_job(base, token, r["id"])
            assert j["status"] == "done", "\n".join(j["lines"][-20:])
            code, r = call(base, "/api/text", token, {"path": "cfg.json", "text": "{broken"})
            assert code == 400, "saved broken JSON"
            print(f"server: page, token check, simulate job and entrapment self-test pass ({len(spec['forms'])} forms)")
        finally:
            p.terminate()
            p.wait()


def check_progress():
    p = gui.parse_progress("progress: [12.3%] predicting spectra: 5 of 40 precursors (1/s), about 35 s left")
    assert p["percent"] == 12.3 and p["text"].startswith("predicting spectra"), p
    p = gui.parse_progress("progress: digesting 400 proteins")
    assert p["percent"] is None and p["text"] == "digesting 400 proteins", p
    assert gui.parse_progress("threads: 4") is None
    job = {"proc": argparse.Namespace(stdout=["threads: 4\n", "progress: [50.0%] halfway\n", "wrote x\n"]),
           "lines": [], "qc": [], "progress": None}
    gui.State._pump(None, job)
    assert job["lines"] == ["threads: 4", "wrote x"] and job["progress"]["percent"] == 50, job
    print("progress: lines go to the bar, not to the messages")


def check_entrapment_plot():
    with tempfile.TemporaryDirectory() as wd:
        p = os.path.join(wd, "r.tsv")
        with open(p, "w") as f:
            f.write("run\tmodified_sequence\tstripped_sequence\tcharge\tprecursor_id\tmz\tdecoy\tproteins\t"
                    "rt_pred_norm\trt_obs\tscore\tqvalue\tquantity\n")
            for i in range(200):
                prot = "ENTRAP_P1" if i % 50 == 0 else "P2"
                f.write(f"r1\tPEPK{i}\tPEPTIDEK\t2\tPEPK{i}2\t500\t0\t{prot}\t0.5\t10\t5\t{i / 20000}\t100\n")
        import gui_plots
        r = gui_plots.plots_for(p)
        ent = [x for x in r["plots"] if x["id"] == "entrapment"]
        assert ent and abs(ent[0]["series"][0]["points"][-1][1] - 0.04) < 1e-6, ent
    print("plots: entrapment curve matches the combined-method estimate")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastdia", default=gui.find_fastdia())
    a = ap.parse_args()
    check_coverage()
    check_entrapment_plot()
    check_progress()
    check_server(os.path.abspath(a.fastdia))
    print("gui tests passed")


if __name__ == "__main__":
    main()
