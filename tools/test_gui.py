#!/usr/bin/env python3
"""Checks for tools/gui.py: every fastdia option has a field, the Python tools' options are read, and the local
server runs a job end to end.

    python tools/test_gui.py [--fastdia build/fastdia]
"""
import argparse
import json
import os
import re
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
            code, r = call(base, "/api/run", token, {"form": "py:entrapment.py", "sub": "self-test", "values": {}})
            j = wait_job(base, token, r["id"])
            assert j["status"] == "done", "\n".join(j["lines"][-20:])
            code, r = call(base, "/api/text", token, {"path": "cfg.json", "text": "{broken"})
            assert code == 400, "saved broken JSON"
            print(f"server: page, token check, simulate job and entrapment self-test pass ({len(spec['forms'])} forms)")
        finally:
            p.terminate()
            p.wait()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastdia", default=gui.find_fastdia())
    a = ap.parse_args()
    check_coverage()
    check_server(os.path.abspath(a.fastdia))
    print("gui tests passed")


if __name__ == "__main__":
    main()
