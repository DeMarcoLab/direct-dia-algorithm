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
                    "run": "runs", "lib": "sim.tsv", "out": "qc.tsv", "raw-files": gui.RAW_CONVERT, "raw-at-once": "2"}})
                assert code == 200, r
                j = wait_job(base, token, r["id"])
                assert j["status"] == "done" and len(j["steps"]) == 2, "\n".join(j["lines"][-20:])
                assert os.path.exists(os.path.join(wd, "runs", "b.mzML"))
                check_raw_choices(base, token, wd, conv, fastdia)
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


def check_raw_choices(base, token, wd, conv, fastdia):
    """Runs given as .raw: read directly when fastdia has its helper, otherwise converted in one batch step."""
    code, spec = call(base, "/api/spec", token)
    names = [f["name"] for f in spec["forms"]["fastdia:search"]["fields"]]
    assert names[names.index("run") + 1:][:2] == ["raw-files", "raw-at-once"], names
    values = {"run": "c.raw\nd.RAW", "lib": "sim.tsv"}
    helper = os.path.join(wd, "fastdia-raw")  # stand-in: only looked for here, not run
    open(helper, "w").close()
    wrapper = os.path.join(wd, "fastdia_with_helper")
    with open(wrapper, "w") as f:
        f.write(f'#!/bin/sh\nFASTDIA_RAW_READER="{helper}" exec "{fastdia}" "$@"\n')
    os.chmod(wrapper, 0o755)
    assert call(base, "/api/settings", token, {"fastdia": wrapper})[0] == 200
    code, r = call(base, "/api/preview", token, {"form": "fastdia:search", "values": values})
    assert code == 200 and len(r["steps"]) == 1 and "c.raw" in r["steps"][0] and "d.RAW" in r["steps"][0], r
    assert not any("raw-files" in x or gui.RAW_DIRECT in x for x in r["steps"][0]), r
    code, r = call(base, "/api/preview", token, {"form": "fastdia:search", "values": dict(
        values, **{"raw-files": gui.RAW_CONVERT, "raw-at-once": "3"})})
    assert code == 200 and len(r["steps"]) == 2, r
    assert r["steps"][0][-6:] == ["--at-once", "3", "--raw", "c.raw", "--raw", "d.RAW"], r
    assert "c.mzML" in r["steps"][1] and "d.mzML" in r["steps"][1], r
    code, r = call(base, "/api/preview", token, {"form": "py:compare_with_diann.py", "values": dict(values, fasta="x.fasta")})
    assert code == 200 and len(r["steps"]) == 2, f"DIA-NN comparison should convert by default: {r}"
    os.remove(helper)
    assert call(base, "/api/settings", token, {"fastdia": fastdia})[0] == 200
    code, about = call(base, "/api/about", token)
    assert code == 200 and "Thermo Fisher" in about["notices"][0] and "RawFileReader" in about["terms"], about


def check_convert_raw():
    """tools/convert_raw.py: several at once, skips finished files, reports failures, leaves no partial files."""
    if os.name == "nt":
        return  # the stand-in converter is a script
    with tempfile.TemporaryDirectory() as wd:
        conv = os.path.join(wd, "fake_trfp.py")
        with open(conv, "w") as f:
            f.write("#!" + sys.executable + "\nimport os, sys, time\n"
                    "a = dict(x.split('=', 1) for x in sys.argv[1:])\n"
                    "stem = os.path.splitext(os.path.basename(a['-i']))[0]\n"
                    "with open(os.path.join(a['-o'], stem + '.mzML'), 'w') as f:\n"
                    "    f.write('half'); f.flush(); time.sleep(30 if stem == 'slow' else 1)\n"
                    "    if stem == 'bad': sys.exit(7)\n"
                    "    f.write(' done')\n")
        os.chmod(conv, 0o755)
        data = os.path.join(wd, "my data")
        os.makedirs(data)
        for n in ("a.raw", "b.RAW", "c.raw", "d.raw"):
            open(os.path.join(data, n), "w").close()
        cmd = [sys.executable, os.path.join(HERE, "convert_raw.py"), "--converter", conv, "--raw", data]
        t0 = time.time()
        p = subprocess.run(cmd + ["--at-once", "4"], capture_output=True, text=True)
        assert p.returncode == 0, p.stdout + p.stderr
        assert time.time() - t0 < 3.5, "four 1-s conversions did not run at once"
        for n in "abcd":
            with open(os.path.join(data, n + ".mzML")) as f:
                assert f.read() == "half done"
        p = subprocess.run(cmd, capture_output=True, text=True)
        assert p.returncode == 0 and "nothing to convert" in p.stdout, p.stdout
        open(os.path.join(data, "bad.raw"), "w").close()
        open(os.path.join(data, "e.raw"), "w").close()
        p = subprocess.run(cmd + ["--at-once", "2"], capture_output=True, text=True)
        assert p.returncode != 0 and "FAILED" in p.stdout and "bad.raw" in p.stderr, p.stdout + p.stderr
        assert os.path.exists(os.path.join(data, "e.mzML")) and not os.path.exists(os.path.join(data, "bad.mzML"))
        os.remove(os.path.join(data, "bad.raw"))
        open(os.path.join(data, "slow.raw"), "w").close()
        q = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        time.sleep(1.5)
        q.terminate()
        assert q.wait(timeout=10) != 0
        left = [n for n in os.listdir(data) if n.startswith(".") or "slow" in n]
        assert left == ["slow.raw"], f"a stopped conversion left {left}"
    print("convert_raw: batch, skip, failure and stop pass")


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


    check_convert_raw()
    check_server(os.path.abspath(a.fastdia))
    print("gui tests passed")


if __name__ == "__main__":
    main()
