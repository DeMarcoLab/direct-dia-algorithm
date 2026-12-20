#!/usr/bin/env python3
"""fastdia in the browser: a form for every command and option, run with one click.

    python tools/gui.py                 # opens http://127.0.0.1:8765/?token=... in your browser
    python tools/gui.py --port 9000 --no-browser --workdir D:/QC

Everything runs on this computer. The page only talks to this program, which listens on 127.0.0.1 and asks
for a secret token (in the link it opens), so other computers and other web pages cannot use it. Python
standard library only (docs/goals.md R3). The forms for the Python tools are read from their own option
lists when the page starts, so new options appear by themselves; the fastdia options are listed in
FASTDIA_COMMANDS below (tools/test_gui.py checks that none is missing). Guide: docs/gui.md.
"""
import argparse
import json
import os
import re
import secrets
import shutil
import string
import subprocess
import sys
import threading
import time
import webbrowser
from concurrent.futures import ThreadPoolExecutor
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOLS = os.path.join(ROOT, "tools")

# ---------------------------------------------------------------------------------------------------------------
# fastdia (C++) options. Kinds: path (file or folder), paths (several, one --flag each), int, float, text,
# choice, flag (on/off), positional.

DIGEST = ["missed-cleavages", "min-length", "max-length", "min-charge", "max-charge", "min-mz", "max-mz", "var-mods"]
SEARCH_SWITCHES = ["second-pass", "no-deconvolve", "no-protein-evidence", "no-stage2", "no-protein-expectation",
                   "no-matched-filter", "no-ladder", "no-ratio-dev", "no-detection-features", "no-ext-features"]

O = {  # name: (kind, default, help[, choices])
    "lib": ("path", None, "Predicted spectral library: a ready .fdlib, or a DIA-NN-style table (.tsv/.csv)"),
    "fasta": ("path", None, "Protein list (FASTA)"),
    "decoy-lib": ("path", None, "Decoys predicted by DIA-NN from a shuffled FASTA (with a --lib table)"),
    "run": ("paths", None, "Run file(s), mzML"),
    "out": ("path", None, "Output file"),
    "out-lib": ("path", None, "Where to write the .fdlib library"),
    "save-lib": ("path", None, "Also save the library built here as an .fdlib, to reuse next time"),
    "label": ("text", None, "A name stored in the library, e.g. HeLa"),
    "predictor": ("text", "imported table", "Which predictor made the table (stored in the .fdlib)"),
    "threads": ("int", "all cores", "Worker threads"),
    "fdr": ("float", "0.01", "Precursor q-value cut-off for the report (0.01 = 1 %)"),
    "scout-top": ("int", "0", "Scout-then-expand: top N peptides per protein first (0 = off)"),
    "scout-q": ("float", "0.05", "Scout gate: q-value that marks a protein as seen"),
    "missed-cleavages": ("int", "1", "Missed cleavages"),
    "min-length": ("int", "7", "Shortest peptide"),
    "max-length": ("int", "30", "Longest peptide"),
    "min-charge": ("int", "2", "Lowest precursor charge"),
    "max-charge": ("int", "3", "Highest precursor charge"),
    "min-mz": ("float", "400", "Lowest precursor m/z"),
    "max-mz": ("float", "1200", "Highest precursor m/z"),
    "var-mods": ("int", "1", "Max oxidised methionines per peptide"),
    "top-fragments": ("int", "12", "Fragments per precursor"),
    "second-pass": ("flag", None, "Refit on all IDs and search again: ~7 % more IDs, ~1.7x the time"),
    "no-deconvolve": ("flag", None, "Skip deconvolution of overlapping precursors: fewer IDs, faster"),
    "no-protein-evidence": ("flag", None, "Skip the protein-evidence score"),
    "no-stage2": ("flag", None, "Skip the final boosted-tree rescoring (~13 % fewer IDs)"),
    "no-protein-expectation": ("flag", None, "Skip the expected-protein-intensity scores"),
    "no-matched-filter": ("flag", None, "Skip the MS1+MS2 matched-filter scores"),
    "no-ladder": ("flag", None, "Skip the b/y ladder-continuity scores"),
    "no-ratio-dev": ("flag", None, "Skip the MS2/MS1 ratio score"),
    "no-detection-features": ("flag", None, "Skip the one-scan-peak scores"),
    "no-ext-features": ("flag", None, "Skip the DIA-NN 1.7.12-style extended scores (~4 % fewer IDs)"),
    "model": ("path", None, "Model file"),
    "instrument": ("text", "Lumos", "Instrument for the AlphaPeptDeep MS2 model (Exploris480, Astral, QE, ...)"),
    "nce": ("float", "30", "Normalised collision energy"),
    "decoys": ("choice", "predicted", "Decoys: predicted from a shuffled FASTA, or mutated targets",
               ["predicted", "mutated"]),
    "in": ("path", None, "Input table to check against peptdeep"),
    "qc-json": ("path", None, "QC report (default: <run name>.qc.json next to the report)"),
    "dump-features": ("path", None, "Write every candidate's features, to make training data"),
    "keep": ("path", None, "Panel table: precursors to keep (Precursor.Id, optional iRT)"),
    "proteins": ("int", None, "Number of simulated proteins"),
    "protein-fraction": ("float", "1", "Share of proteins in the sample"),
    "present": ("float", "0.3", "Share of their precursors that elute"),
    "seed": ("int", "7", "Random seed (another seed = another run of the same proteome)"),
    "out-mzml": ("path", None, "Simulated run to write (mzML)"),
    "out-fasta": ("path", None, "Simulated FASTA to write"),
}

FASTDIA_COMMANDS = {  # command: (title, description, [(option, required, overrides)])
    "search": ("fastdia search", "Search runs against a library (the main analysis).",
               ["lib", "fasta", ("run", True), ("out", False, {"default": "report.tsv", "help": "Report (TSV)"}),
                "threads", "fdr", "save-lib", "label", "decoy-lib", "scout-top", "scout-q", "top-fragments"]
               + DIGEST + SEARCH_SWITCHES),
    "qc": ("fastdia qc", "HeLa QC: search a fixed panel with a pretrained network, in seconds.",
           [("lib", True, {"help": "Panel library (.fdlib) made when the model was trained"}),
            ("model", False, {"help": "QC model (.fdqc). Without it: per-run training (to make training data)"}),
            ("run", True), ("out", False, {"default": "report.tsv", "help": "Report (TSV)"}), "qc-json", "threads",
            "fdr", "dump-features", "top-fragments"] + SEARCH_SWITCHES),
    "predict-lib": ("fastdia predict-lib", "Make a library from a FASTA with AlphaPeptDeep, inside fastdia.",
                    [("fasta", True), ("out-lib", True),
                     ("model", False, {"help": "AlphaPeptDeep weights (default ~/.fastdia/models/alphapeptdeep-v3.fdmodel)"}),
                     "instrument", "nce", "decoys", "label", "threads", "top-fragments"] + DIGEST),
    "import-lib": ("fastdia import-lib", "Turn a DIA-NN-style library table into a fast .fdlib.",
                   [("lib", True, {"help": "Library table (.tsv/.csv)"}), ("out-lib", True), "decoy-lib",
                    ("fasta", False, {"help": "FASTA, for gene names"}), "label", "predictor", "top-fragments"]
                   + DIGEST),
    "digest": ("fastdia digest", "Cut a FASTA into precursors (step 1 only, for an outside predictor).",
               [("fasta", True), ("out", True, {"help": "Precursor table to write"})] + DIGEST),
    "lib-info": ("fastdia lib-info", "Show how a library was made.",
                 [("file", True, {"kind": "positional_path", "help": "Library (.fdlib)"})]),
    "subset-lib": ("fastdia subset-lib", "Keep only a panel of precursors (and their decoys) from a library.",
                   [("lib", True), ("keep", True), ("out-lib", True), "label"]),
    "simulate": ("fastdia simulate", "Make a small simulated run and FASTA, to try things without data.",
                 [("proteins", True, {"default": None}), ("out-mzml", True), ("out-fasta", True),
                  ("out-lib", False, {"help": "Also write the true library (TSV)"}), "protein-fraction", "present",
                  "seed"] + DIGEST),
    "bench": ("fastdia bench", "Speed and accuracy test on simulated data.",
              [("proteins", False, {"default": "2000"}), "protein-fraction", "present", "scout-top", "scout-q",
               "threads", "fdr", "top-fragments"] + DIGEST + SEARCH_SWITCHES),
    "apd-check": ("fastdia apd-check", "Developer check: AlphaPeptDeep in fastdia vs peptdeep.",
                  [("in", True), "model", "instrument", "nce", ("out", True), "threads"]),
}

PY_TOOLS = ["fastdia_run.py", "diann_library.py", "compare_with_diann.py", "entrapment.py", "diann_scout.py",
            "mzml_index.py", "alphapeptdeep_library.py", "apd_weights.py", "apd_check.py", "check_env.py",
            "qc/train_pipeline.py", "qc/build_panel.py", "qc/make_training_set.py", "qc/train_qc_model.py",
            "qc/add_reference.py", "qc/entrapment_ids.py"]

# The guided pages: (id, menu group, title, description, form, options shown first, preset values)
GUIDED = [
    ("analyse", "Everyday", "Analyse runs",
     "Find the peptides and proteins in your runs. The first time, give the FASTA and DIA-NN: the library is made "
     "once and reused. Later, pick the library by its name.",
     "py:fastdia_run.py", ["run", "fasta", "library", "diann", "label", "out", "threads", "generate"], {"yes": True}),
    ("qc", "Everyday", "HeLa QC check",
     "Check the instrument with a HeLa run in seconds. Needs the panel library and model from 'Train the QC model'.",
     "fastdia:qc", ["run", "lib", "model", "out", "qc-json"], {}),
    ("library", "Set up", "Make a library",
     "Predict the library for a FASTA, once. Choose DIA-NN or AlphaPeptDeep. It is saved in the library folder "
     "under the label you give.", "py:diann_library.py",
     ["fasta", "predictor", "diann", "label", "apd-instrument", "apd-nce", "generate", "list"],
     {"generate": True, "yes": True}),
    ("train", "Set up", "Train the QC model",
     "Train the HeLa QC model on many runs (docs/qc-training.md). First 'init' writes a config file; fill in the "
     "paths with the editor below, then run 'all' (or 'slurm' on the cluster).", "py:qc/train_pipeline.py",
     ["step", "config"], {"step": "init"}),
    ("entrapment", "Check", "Check the error rate",
     "Entrapment test: 'make' adds proteins that cannot be in the sample; after a search, 'evaluate' counts them "
     "to measure the real error rate.", "py:entrapment.py", None, {}),
    ("compare", "Check", "Compare with DIA-NN",
     "Run fastdia and DIA-NN on the same runs and compare what they find.", "py:compare_with_diann.py",
     ["fasta", "run", "diann", "out-dir", "threads"], {}),
]

FRIENDLY = {"run": "Runs (mzML)", "fasta": "FASTA", "lib": "Library", "library": "Library", "diann": "DIA-NN program",
            "out": "Output", "threads": "Threads", "label": "Label", "model": "Model", "config": "Config file",
            "step": "Step", "qc-json": "QC report (JSON)", "out-lib": "Library to write", "fdr": "FDR"}

PATH_WORDS = ("fasta", "run", "lib", "out", "file", "dir", "report", "config", "model", "python", "diann",
              "fastdia", "path", "mzml", "panel", "labels", "npz", "ids", "keep", "speclib",
              "features", "weights", "workdir", "reference")


def option_field(name, required=False, over=None):
    kind, default, hlp, *rest = O[name] if name in O else ("text", None, "")
    f = {"name": name, "flag": "--" + name, "kind": kind, "default": default, "help": hlp,
         "choices": rest[0] if rest else None, "required": required}
    f.update(over or {})
    if f["kind"] == "positional_path":
        f.update(kind="path", flag=None)
    return f


def fastdia_forms():
    forms = {}
    for cmd, (title, desc, opts) in FASTDIA_COMMANDS.items():
        fields = []
        for o in opts:
            o = (o,) if isinstance(o, str) else o
            fields.append(option_field(o[0], *o[1:]))
        forms["fastdia:" + cmd] = {"id": "fastdia:" + cmd, "title": title, "desc": desc, "program": "fastdia",
                                   "subcommand": [cmd], "fields": fields}
    return forms


# ---------------------------------------------------------------------------------------------------------------
# Python tools: read their argparse options by running them up to parse_args (in a separate process).

INTROSPECT = r"""
import argparse, json, runpy, sys
class Got(Exception):
    pass
def grab(self, *a, **k):
    raise Got(self)
argparse.ArgumentParser.parse_args = grab
argparse.ArgumentParser.parse_known_args = grab
path = sys.argv[1]
sys.argv = [path]
def plain(v):
    return v if isinstance(v, (str, int, float, bool)) or v is None else str(v)
def fields(p):
    out, subs = [], {}
    for a in p._actions:
        if isinstance(a, argparse._HelpAction) or a.help == argparse.SUPPRESS:
            continue
        if isinstance(a, argparse._SubParsersAction):
            subs = {k: fields(v)[0] for k, v in a.choices.items()}
            continue
        kind = "text"
        if isinstance(a, (argparse._StoreTrueAction, argparse._StoreFalseAction)):
            kind = "flag"
        elif isinstance(a, argparse._AppendAction) or a.nargs in ("+", "*"):
            kind = "list"
        elif a.choices:
            kind = "choice"
        elif a.type is int:
            kind = "int"
        elif a.type is float:
            kind = "float"
        out.append({"name": a.option_strings[-1].lstrip("-") if a.option_strings else a.dest,
                    "flag": a.option_strings[-1] if a.option_strings else None, "kind": kind,
                    "default": None if a.default in (None, [], False, argparse.SUPPRESS) else plain(a.default),
                    "help": a.help or "", "choices": [plain(c) for c in a.choices] if a.choices else None,
                    "required": bool(a.required) or not a.option_strings,
                    "multi": "append" if isinstance(a, argparse._AppendAction) else "nargs"})
    return out, subs
try:
    runpy.run_path(path, run_name="__main__")
except Got as g:
    f, subs = fields(g.args[0])
    print("@@JSON@@" + json.dumps({"fields": f, "subs": subs, "desc": g.args[0].description or ""}))
"""


PATH_YES = {"qc-json", "data", "src", "dst", "precursors", "zip"}
PATH_NO = {"diann-extra", "expand-extra", "run-name", "test-runs", "label", "scores"}


def looks_like_path(f):
    n = f["name"].replace("-", "_") + "_"
    return f["kind"] in ("text", "list") and f["name"] not in PATH_NO and (
        f["name"] in PATH_YES or any(w in n for w in PATH_WORDS))


def introspect(tool):
    try:
        p = subprocess.run([sys.executable, "-c", INTROSPECT, os.path.join(TOOLS, tool)], capture_output=True,
                           text=True, timeout=120, cwd=ROOT)
        line = [x for x in p.stdout.splitlines() if x.startswith("@@JSON@@")]
        if not line:
            return tool, None, (p.stderr.strip().splitlines() or ["no options found"])[-1]
        return tool, json.loads(line[-1][8:]), None
    except Exception as e:  # noqa: BLE001 (shown on the page)
        return tool, None, str(e)


def py_forms():
    forms, errors = {}, {}
    with ThreadPoolExecutor(8) as ex:
        results = list(ex.map(introspect, PY_TOOLS))
    for tool, info, err in results:
        if info is None:
            errors[tool] = err
            continue
        desc = (info["desc"].strip().split("\n\n")[0]).replace("\n", " ")

        def finish(fields):
            for f in fields:
                if looks_like_path(f):
                    f["kind"] = "paths" if f["kind"] == "list" else "path"
            return fields
        base = {"program": "python", "script": tool, "desc": desc}
        if info["subs"]:
            for sub, fields in info["subs"].items():
                fid = f"py:{tool}:{sub}"
                forms[fid] = dict(base, id=fid, title=f"{tool} {sub}", subcommand=[sub],
                                  fields=finish(info["fields"] + fields))
            fid = f"py:{tool}"  # one form with a chooser, for the guided page
            forms[fid] = dict(base, id=fid, title=tool, subcommand=[], subforms=sorted(info["subs"]),
                              fields=finish(info["fields"]))
        else:
            forms[f"py:{tool}"] = dict(base, id=f"py:{tool}", title=tool, subcommand=[],
                                       fields=finish(info["fields"]))
    return forms, errors


# ---------------------------------------------------------------------------------------------------------------

def find_fastdia():
    exe = ".exe" if os.name == "nt" else ""
    for c in ("build/fastdia", "build/Release/fastdia", "build/RelWithDebInfo/fastdia", "build-release/fastdia"):
        p = os.path.join(ROOT, c + exe)
        if os.path.isfile(p):
            return p
    return shutil.which("fastdia") or os.path.join(ROOT, "build", "fastdia" + exe)


class State:
    def __init__(self, workdir, fastdia):
        self.workdir, self.fastdia = workdir, fastdia
        self.forms, self.errors = {}, {}
        self.jobs, self.lock, self.next_id = {}, threading.Lock(), 1

    def load(self):
        f = fastdia_forms()
        p, self.errors = py_forms()
        f.update(p)
        self.forms = f

    def build(self, form_id, values, sub=None):
        form = self.forms.get(form_id)
        if form is None:
            raise ValueError(f"unknown form {form_id}")
        if form.get("subforms"):
            if sub not in form["subforms"]:
                raise ValueError("choose what to do first")
            form = self.forms[f"{form_id}:{sub}"]
        argv = [self.fastdia] if form["program"] == "fastdia" else [sys.executable, "-u",
                                                                     os.path.join(TOOLS, form["script"])]
        argv += form["subcommand"]
        positional = []
        names = {f["name"] for f in form["fields"]}
        for f in form["fields"]:
            v = values.get(f["name"])
            if f["kind"] == "flag":
                if v is True and f["flag"]:
                    argv.append(f["flag"])
                continue
            items = [x.strip() for x in str(v or "").splitlines() if x.strip()] if f["kind"] in ("paths", "list") \
                else ([str(v).strip()] if v not in (None, "") and str(v).strip() else [])
            if not items:
                if f["required"]:
                    raise ValueError(f"'{FRIENDLY.get(f['name'], f['name'])}' is needed")
                continue
            if f["kind"] == "int":
                [int(x) for x in items]
            if f["kind"] == "float":
                [float(x) for x in items]
            if f["choices"] and any(x not in [str(c) for c in f["choices"]] for x in items):
                raise ValueError(f"'{f['name']}' must be one of {', '.join(map(str, f['choices']))}")
            if f["flag"] is None:
                positional += items
            elif f.get("multi") == "nargs":
                argv += [f["flag"]] + items
            else:
                for x in items:
                    argv += [f["flag"], x]
        if form["program"] == "python" and "fastdia" in names and not values.get("fastdia"):
            argv += ["--fastdia", self.fastdia]
        return argv + positional

    def run(self, argv, form_id):
        with self.lock:
            jid = self.next_id
            self.next_id += 1
        job = {"id": jid, "form": form_id, "argv": argv, "lines": [], "status": "running", "code": None,
               "start": time.time(), "end": None, "qc": [], "proc": None}
        env = dict(os.environ, PYTHONUNBUFFERED="1")
        try:
            job["proc"] = subprocess.Popen(argv, cwd=self.workdir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                           stdin=subprocess.PIPE, text=True, bufsize=1, env=env,
                                           encoding="utf-8", errors="replace")
        except OSError as e:
            job.update(status="failed", code=-1, end=time.time(), lines=[f"could not start: {e}"])
        with self.lock:
            self.jobs[jid] = job
        if job["proc"]:
            threading.Thread(target=self._pump, args=(job,), daemon=True).start()
        return jid

    def _pump(self, job):
        qc_re = re.compile(r"flags -> (.+?\.json) \(")
        for line in job["proc"].stdout:
            line = line.rstrip("\n")
            job["lines"].append(line)
            m = qc_re.search(line)
            if m:
                path = m.group(1) if os.path.isabs(m.group(1)) else os.path.join(self.workdir, m.group(1))
                try:
                    with open(path, encoding="utf-8") as f:
                        job["qc"].append(json.load(f))
                except (OSError, ValueError):
                    pass
        code = job["proc"].wait()
        job.update(code=code, end=time.time(),
                   status="stopped" if job["status"] == "stopping" else ("done" if code == 0 else "failed"))


def list_dir(path):
    if not path:
        path = os.path.expanduser("~")
    if os.name == "nt" and path in ("\\", "/", "drives"):
        drives = [f"{d}:\\" for d in string.ascii_uppercase if os.path.exists(f"{d}:\\")]
        return {"path": "", "parent": None, "dirs": drives, "files": []}
    path = os.path.abspath(path)
    if os.path.isfile(path):
        path = os.path.dirname(path)
    dirs, files = [], []
    try:
        for e in sorted(os.scandir(path), key=lambda e: e.name.lower()):
            if e.name.startswith("."):
                continue
            try:
                (dirs if e.is_dir() else files).append(e.name)
            except OSError:
                pass
    except OSError as e:
        return {"path": path, "parent": os.path.dirname(path), "dirs": [], "files": [], "error": str(e)}
    parent = os.path.dirname(path)
    if parent == path:
        parent = "drives" if os.name == "nt" else None
    return {"path": path, "parent": parent, "dirs": dirs, "files": files, "sep": os.sep}


def make_handler(state, token):
    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def send(self, code, body, ctype="application/json"):
            data = body if isinstance(body, bytes) else (json.dumps(body) if ctype == "application/json"
                                                         else body).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", ctype + "; charset=utf-8")
            self.send_header("Content-Length", str(len(data)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.end_headers()
            self.wfile.write(data)

        def allowed(self):
            host = (self.headers.get("Host") or "").split(":")[0]
            return host in ("127.0.0.1", "localhost") and secrets.compare_digest(
                self.headers.get("X-Token", ""), token)

        def body(self):
            n = int(self.headers.get("Content-Length") or 0)
            return json.loads(self.rfile.read(n) or b"{}") if n else {}

        def do_GET(self):
            u = urlparse(self.path)
            q = {k: v[0] for k, v in parse_qs(u.query).items()}
            if u.path == "/":
                return self.send(200, PAGE, "text/html")
            if not self.allowed():
                return self.send(403, {"error": "forbidden"})
            if u.path == "/api/spec":
                return self.send(200, {"forms": state.forms, "errors": state.errors, "guided": [
                    {"id": g[0], "group": g[1], "title": g[2], "desc": g[3], "form": g[4], "basic": g[5],
                     "preset": g[6]} for g in GUIDED], "workdir": state.workdir, "fastdia": state.fastdia,
                    "fastdia_found": os.path.isfile(state.fastdia), "friendly": FRIENDLY, "sep": os.sep})
            if u.path == "/api/ls":
                return self.send(200, list_dir(q.get("path", "")))
            if u.path == "/api/job":
                job = state.jobs.get(int(q.get("id", 0)))
                if not job:
                    return self.send(404, {"error": "no such job"})
                start = int(q.get("from", 0))
                return self.send(200, {k: job[k] for k in ("id", "status", "code", "start", "end", "qc", "argv")}
                                 | {"lines": job["lines"][start:], "n": len(job["lines"]), "now": time.time()})
            if u.path == "/api/jobs":
                return self.send(200, [{"id": j["id"], "form": j["form"], "status": j["status"], "start": j["start"]}
                                       for j in state.jobs.values()])
            if u.path == "/api/text":
                p = os.path.join(state.workdir, q.get("path", ""))
                if not p.lower().endswith(".json"):
                    return self.send(400, {"error": "only .json files can be opened here"})
                try:
                    with open(p, encoding="utf-8") as f:
                        return self.send(200, {"path": os.path.abspath(p), "text": f.read()})
                except OSError as e:
                    return self.send(404, {"error": str(e)})
            return self.send(404, {"error": "not found"})

        def do_POST(self):
            if not self.allowed():
                return self.send(403, {"error": "forbidden"})
            u = urlparse(self.path)
            try:
                b = self.body()
                if u.path in ("/api/preview", "/api/run"):
                    argv = state.build(b.get("form"), b.get("values") or {}, b.get("sub"))
                    if u.path == "/api/preview":
                        return self.send(200, {"argv": argv})
                    return self.send(200, {"id": state.run(argv, b.get("form"))})
                if u.path == "/api/stop":
                    job = state.jobs.get(int(b.get("id", 0)))
                    if job and job["proc"] and job["proc"].poll() is None:
                        job["status"] = "stopping"
                        job["proc"].terminate()
                    return self.send(200, {"ok": True})
                if u.path == "/api/input":
                    job = state.jobs.get(int(b.get("id", 0)))
                    if job and job["proc"] and job["proc"].poll() is None:
                        job["proc"].stdin.write(str(b.get("text", "")) + "\n")
                        job["proc"].stdin.flush()
                        job["lines"].append("> " + str(b.get("text", "")))
                    return self.send(200, {"ok": True})
                if u.path == "/api/settings":
                    wd = os.path.expanduser(str(b.get("workdir") or state.workdir))
                    if not os.path.isdir(wd):
                        raise ValueError(f"folder not found: {wd}")
                    fd = os.path.expanduser(str(b.get("fastdia") or state.fastdia))
                    state.workdir, state.fastdia = os.path.abspath(wd), fd
                    return self.send(200, {"workdir": state.workdir, "fastdia": state.fastdia,
                                           "fastdia_found": os.path.isfile(fd)})
                if u.path == "/api/text":
                    p = os.path.join(state.workdir, str(b.get("path", "")))
                    if not p.lower().endswith(".json"):
                        raise ValueError("only .json files can be saved here")
                    json.loads(b.get("text", ""))  # refuse to save broken JSON
                    with open(p, "w", encoding="utf-8") as f:
                        f.write(b["text"])
                    return self.send(200, {"ok": True, "path": os.path.abspath(p)})
            except ValueError as e:
                return self.send(400, {"error": str(e)})
            return self.send(404, {"error": "not found"})
    return H


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--workdir", default=os.getcwd(), help="folder where commands run and relative paths point "
                                                         "(default: the current folder)")
    ap.add_argument("--fastdia", default=None, help="fastdia program (default: found in build/)")
    ap.add_argument("--no-browser", action="store_true", help="do not open the browser")
    ap.add_argument("--token", default=None, help=argparse.SUPPRESS)  # fixed token, for tests
    a = ap.parse_args()
    state = State(os.path.abspath(a.workdir), a.fastdia or find_fastdia())
    print("reading the options of every tool ...", flush=True)
    state.load()
    for tool, err in state.errors.items():
        print(f"  {tool}: not available ({err})", flush=True)
    token = a.token or secrets.token_urlsafe(16)
    srv = ThreadingHTTPServer(("127.0.0.1", a.port), make_handler(state, token))
    url = f"http://127.0.0.1:{srv.server_address[1]}/?token={token}"
    print(f"fastdia GUI: {url}\n(keep this window open while you use it; Ctrl+C to stop)", flush=True)
    if not a.no_browser:
        threading.Timer(0.5, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    for job in state.jobs.values():
        if job["proc"] and job["proc"].poll() is None:
            job["proc"].terminate()


PAGE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>fastdia</title>
<style>
:root{--bg:#f6f7f9;--card:#fff;--ink:#1c2430;--muted:#5d6b7c;--line:#dde2e8;--acc:#1f6feb;--ok:#1a7f37;--warn:#b35900;--bad:#c62828}
*{box-sizing:border-box}body{margin:0;font:15px/1.45 system-ui,-apple-system,Segoe UI,Roboto,sans-serif;background:var(--bg);color:var(--ink)}
header{display:flex;align-items:center;gap:16px;padding:10px 20px;background:var(--card);border-bottom:1px solid var(--line)}
header h1{font-size:20px;margin:0}header .set{margin-left:auto;display:flex;gap:10px;align-items:center;color:var(--muted);font-size:13px}
header input{width:280px}
.wrap{display:grid;grid-template-columns:250px 1fr;min-height:calc(100vh - 56px)}
nav{border-right:1px solid var(--line);padding:12px 10px;background:var(--card);overflow:auto}
nav h3{font-size:12px;text-transform:uppercase;letter-spacing:.05em;color:var(--muted);margin:14px 8px 6px}
nav a{display:block;padding:7px 10px;border-radius:6px;color:var(--ink);text-decoration:none;cursor:pointer}
nav a:hover{background:#eef2f7}nav a.on{background:#e3edff;color:var(--acc);font-weight:600}
nav details summary{cursor:pointer;color:var(--muted);font-size:12px;text-transform:uppercase;letter-spacing:.05em;margin:14px 8px 6px}
nav details a{font-size:13px;font-family:ui-monospace,Menlo,Consolas,monospace}
main{padding:20px 28px;max-width:980px}
h2{margin:0 0 4px}.desc{color:var(--muted);margin:0 0 16px}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:16px 18px;margin-bottom:16px}
.field{display:grid;grid-template-columns:200px 1fr;gap:4px 14px;padding:8px 0;border-top:1px solid #f0f2f5}
.field:first-child{border-top:0}.field label{font-weight:600;padding-top:6px}.field label .req{color:var(--bad)}
.field .help{grid-column:2;color:var(--muted);font-size:13px}
.row{display:flex;gap:6px}input[type=text],textarea,select{width:100%;padding:7px 9px;border:1px solid #c8d0da;border-radius:6px;font:inherit;background:#fff}
textarea{min-height:64px;font-family:ui-monospace,Menlo,Consolas,monospace;font-size:13px}
button{white-space:nowrap;font:inherit;padding:7px 14px;border-radius:6px;border:1px solid #c8d0da;background:#fff;cursor:pointer}
button:hover{background:#f0f3f7}button.primary{background:var(--acc);border-color:var(--acc);color:#fff;font-weight:600;padding:9px 22px}
button.primary:hover{background:#185ac2}button.danger{color:var(--bad)}
details.more>summary{cursor:pointer;color:var(--acc);margin:6px 0;font-weight:600}
.cmd{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:12.5px;background:#f2f4f7;border-radius:6px;padding:8px 10px;word-break:break-all;color:#333}
.err{color:var(--bad);font-weight:600}
.actions{display:flex;gap:10px;align-items:center;margin:4px 0 12px}
pre.log{background:#0f1720;color:#d7e0ea;padding:12px;border-radius:8px;max-height:420px;overflow:auto;font-size:12.5px;margin:8px 0;white-space:pre-wrap}
.badge{display:inline-block;padding:3px 10px;border-radius:12px;font-size:13px;font-weight:600;color:#fff}
.b-running{background:var(--acc)}.b-done{background:var(--ok)}.b-failed{background:var(--bad)}.b-stopped,.b-stopping{background:#777}
.qc{border-radius:10px;padding:14px 18px;margin:10px 0;border:2px solid}.qc.ok{border-color:var(--ok)}.qc.check{border-color:var(--warn)}.qc.none{border-color:#999}
.qc h3{margin:0 0 6px}.qc table{border-collapse:collapse;font-size:13.5px}.qc td{padding:2px 14px 2px 0}
.modal{position:fixed;inset:0;background:rgba(0,0,0,.35);display:none;align-items:center;justify-content:center}
.modal .box{background:#fff;border-radius:10px;width:min(720px,92vw);max-height:80vh;display:flex;flex-direction:column;padding:14px}
.modal .list{overflow:auto;border:1px solid var(--line);border-radius:6px;margin:8px 0;flex:1;min-height:200px}
.modal .list div{padding:5px 10px;cursor:pointer;font-size:14px}.modal .list div:hover{background:#eef2f7}.modal .list div.sel{background:#dce8ff}
.small{font-size:13px;color:var(--muted)}
</style></head><body>
<header><h1>fastdia</h1><span class="small">every command and option, in the browser</span>
<div class="set">Work folder <input type="text" id="workdir" title="Commands run here; relative paths start here"><button id="wdBrowse">…</button>
fastdia <input type="text" id="fastdia" style="width:220px"><button id="saveSet">Save</button><span id="setMsg"></span></div></header>
<div class="wrap"><nav id="nav"></nav><main id="main"><p>Loading…</p></main></div>
<div class="modal" id="modal"><div class="box"><b id="mTitle">Choose a file</b>
<div class="row" style="margin-top:8px"><button id="mUp">⬆ Up</button><input type="text" id="mPath"><button id="mGo">Go</button></div>
<div class="list" id="mList"></div><div class="row"><input type="text" id="mName" placeholder="file name (for a new file)">
<button id="mCancel">Cancel</button><button class="primary" id="mOk">Choose</button></div></div></div>
<script>
const TOKEN = new URLSearchParams(location.search).get('token') || '';
let SPEC = null, CUR = null, JOB = null, POLL = null;
const $ = s => document.querySelector(s);
const el = (tag, props = {}, ...kids) => { const e = document.createElement(tag); Object.assign(e, props); for (const k of kids) e.append(k); return e; };
async function api(path, body) {
  const r = await fetch(path, body === undefined ? {headers: {'X-Token': TOKEN}} :
    {method: 'POST', headers: {'X-Token': TOKEN, 'Content-Type': 'application/json'}, body: JSON.stringify(body)});
  const j = await r.json(); if (!r.ok) throw new Error(j.error || r.status); return j;
}
const store = {get: k => { try { return JSON.parse(localStorage.getItem('fastdia:' + k)) } catch (e) { return null } },
               set: (k, v) => localStorage.setItem('fastdia:' + k, JSON.stringify(v))};
const nice = n => SPEC.friendly[n] || (n.charAt(0).toUpperCase() + n.slice(1)).replace(/[-_]/g, ' ');

async function init() {
  if (!TOKEN) { $('#main').textContent = 'Open the link printed by tools/gui.py (it includes a token).'; return; }
  SPEC = await api('/api/spec');
  $('#workdir').value = SPEC.workdir; $('#fastdia').value = SPEC.fastdia;
  const nav = $('#nav'); let group = '';
  for (const g of SPEC.guided) {
    if (!SPEC.forms[g.form]) continue;
    if (g.group !== group) { group = g.group; nav.append(el('h3', {textContent: group})); }
    nav.append(el('a', {textContent: g.title, onclick: () => show({guided: g}), id: 'nav-' + g.id}));
  }
  const all = el('details'); all.append(el('summary', {textContent: 'All commands'}));
  for (const id of Object.keys(SPEC.forms).sort()) {
    const f = SPEC.forms[id]; if (f.subforms) continue;
    all.append(el('a', {textContent: f.title, onclick: () => show({form: id}), id: 'nav-' + id.replace(/[^a-z0-9]/gi, '_')}));
  }
  nav.append(all);
  if (Object.keys(SPEC.errors).length) nav.append(el('p', {className: 'small', textContent: 'Not available: ' + Object.keys(SPEC.errors).join(', ')}));
  show({guided: SPEC.guided[0]});
}

function show(sel) {
  document.querySelectorAll('nav a').forEach(a => a.classList.remove('on'));
  const g = sel.guided, formId = g ? g.form : sel.form, form = SPEC.forms[formId];
  const key = g ? 'g:' + g.id : 'f:' + formId;
  const navEl = g ? $('#nav-' + g.id) : $('#nav-' + formId.replace(/[^a-z0-9]/gi, '_')); if (navEl) navEl.classList.add('on');
  CUR = {key, formId, form, values: Object.assign({}, g ? g.preset : {}, store.get('v:' + key) || {}), sub: store.get('s:' + key)};
  const m = $('#main'); m.innerHTML = '';
  m.append(el('h2', {textContent: g ? g.title : form.title}), el('p', {className: 'desc', textContent: g ? g.desc : form.desc}));
  if (!SPEC.fastdia_found && form.program === 'fastdia')
    m.append(el('p', {className: 'err', textContent: 'fastdia program not found. Build it (docs/getting-started.md) or set its path at the top.'}));
  const card = el('div', {className: 'card'}); m.append(card);
  if (form.subforms) {
    if (!CUR.sub) CUR.sub = form.subforms[0];
    const s = el('select'); form.subforms.forEach(x => s.append(el('option', {value: x, textContent: x, selected: x === CUR.sub})));
    s.onchange = () => { CUR.sub = s.value; store.set('s:' + key, CUR.sub); show(sel); };
    card.append(field({name: 'what', kind: 'x', help: 'What to do'}, s, 'What to do'));
  }
  const fields = form.subforms ? SPEC.forms[formId + ':' + CUR.sub].fields : form.fields;
  const basic = g && g.basic ? fields.filter(f => g.basic.includes(f.name)).sort((a, b) => g.basic.indexOf(a.name) - g.basic.indexOf(b.name)) : fields.filter(f => f.required || !g);
  const rest = fields.filter(f => !basic.includes(f));
  basic.forEach(f => card.append(input(f)));
  if (rest.length) {
    const d = el('details', {className: 'more'}); d.append(el('summary', {textContent: `More options (${rest.length})`}));
    rest.forEach(f => d.append(input(f))); card.append(d);
  }
  const prev = el('div', {className: 'cmd', id: 'preview'});
  const run = el('button', {className: 'primary', textContent: '▶ Run', onclick: start});
  const reset = el('button', {textContent: 'Reset form', onclick: () => { store.set('v:' + key, null); show(sel); }});
  m.append(el('div', {className: 'actions'}, run, reset), el('div', {className: 'small', textContent: 'Command that will run (you can copy it into a terminal):'}), prev);
  window.reloadConfig = null;
  if (g && g.id === 'train') m.append(configEditor());
  m.append(el('div', {id: 'job'}));
  preview();
  if (JOB && JOB.form === formId) poll(JOB.id);
}

function field(f, control, label) {
  const lab = el('label', {textContent: label || nice(f.name)});
  if (f.required) lab.append(el('span', {className: 'req', textContent: ' *'}));
  const d = el('div', {className: 'field'}, lab, control);
  let h = f.help || ''; if (f.default !== null && f.default !== undefined && f.kind !== 'flag' && !/default/i.test(h)) h += (h ? ' ' : '') + `(default: ${f.default})`;
  if (h) d.append(el('div', {className: 'help', textContent: h}));
  return d;
}

function input(f) {
  const v = CUR.values[f.name];
  const set = x => { CUR.values[f.name] = x; store.set('v:' + CUR.key, CUR.values); preview(); };
  let c;
  if (f.kind === 'flag') {
    c = el('input', {type: 'checkbox', checked: v === true}); c.onchange = () => set(c.checked);
    c = el('div', {}, c);
  } else if (f.kind === 'choice' && f.choices) {
    const s = el('select'); s.append(el('option', {value: '', textContent: f.default != null ? `(default: ${f.default})` : '(choose)'}));
    f.choices.forEach(x => s.append(el('option', {value: x, textContent: x, selected: String(v) === String(x)})));
    s.onchange = () => set(s.value); c = s;
  } else if (f.kind === 'paths' || f.kind === 'list') {
    const t = el('textarea', {value: v || '', placeholder: 'one per line'}); t.oninput = () => set(t.value);
    c = el('div', {}, t);
    if (f.kind === 'paths') c.append(el('button', {textContent: 'Add files…', onclick: () => browse(true, p => { t.value = (t.value.trim() ? t.value.trim() + '\n' : '') + p.join('\n'); set(t.value); })}));
  } else {
    const t = el('input', {type: 'text', value: v ?? '', placeholder: f.default != null ? String(f.default) : ''});
    t.oninput = () => set(t.value); c = t;
    if (f.kind === 'path') c = el('div', {className: 'row'}, t, el('button', {textContent: 'Browse…', onclick: () => browse(false, p => { t.value = p[0]; set(t.value); })}));
  }
  return field(f, c);
}

let PT = null;
function preview() {
  clearTimeout(PT);
  PT = setTimeout(async () => {
    const p = $('#preview'); if (!p) return;
    try { const r = await api('/api/preview', {form: CUR.formId, values: CUR.values, sub: CUR.sub});
          p.className = 'cmd'; p.textContent = r.argv.map(a => /[\s"']/.test(a) ? JSON.stringify(a) : a).join(' '); }
    catch (e) { p.className = 'cmd err'; p.textContent = e.message; }
  }, 150);
}

async function start() {
  try { const r = await api('/api/run', {form: CUR.formId, values: CUR.values, sub: CUR.sub}); JOB = {id: r.id, form: CUR.formId}; poll(r.id, true); }
  catch (e) { const j = $('#job'); j.innerHTML = ''; j.append(el('p', {className: 'err', textContent: e.message})); }
}

function poll(id, fresh) {
  clearInterval(POLL);
  const box = $('#job'); box.innerHTML = '';
  const badge = el('span', {className: 'badge b-running', textContent: 'running'});
  const time = el('span', {className: 'small'});
  const stop = el('button', {className: 'danger', textContent: 'Stop', onclick: () => api('/api/stop', {id})});
  const inp = el('input', {type: 'text', placeholder: 'answer a question from the program, then Enter', style: 'max-width:420px'});
  inp.onkeydown = e => { if (e.key === 'Enter') { api('/api/input', {id, text: inp.value}); inp.value = ''; } };
  const log = el('pre', {className: 'log'}); const qc = el('div');
  box.append(el('div', {className: 'card'}, el('div', {className: 'actions'}, el('b', {textContent: 'Job ' + id}), badge, time, stop), inp, log, qc));
  let n = 0;
  const tick = async () => {
    let r; try { r = await api(`/api/job?id=${id}&from=${n}`); } catch (e) { return; }
    if (r.lines.length) { const atEnd = log.scrollTop + log.clientHeight >= log.scrollHeight - 20; log.textContent += r.lines.join('\n') + '\n'; n = r.n; if (atEnd) log.scrollTop = log.scrollHeight; }
    badge.textContent = r.status + (r.code !== null && r.status === 'failed' ? ` (exit ${r.code})` : ''); badge.className = 'badge b-' + r.status;
    time.textContent = (((r.end || r.now) - r.start)).toFixed(1) + ' s';
    if (r.status !== 'running' && r.status !== 'stopping') { clearInterval(POLL); stop.remove(); inp.remove(); showQc(qc, r.qc); if (window.reloadConfig && $('#job') === box) window.reloadConfig(); }
  };
  tick(); POLL = setInterval(tick, 700);
}

function showQc(box, list) {
  const keys = [['precursors', 'Precursors'], ['protein_groups', 'Protein groups'], ['ms2_ppm_median', 'MS2 mass error (ppm)'],
                ['fwhm_median_s', 'Peak width (s)'], ['rt_abs_err_median_min', 'RT error (min)'], ['ms2_tic_log10', 'MS2 signal (log10)']];
  for (const q of list || []) {
    const cls = q.status === 'ok' ? 'ok' : q.status === 'check' ? 'check' : 'none';
    const word = q.status === 'ok' ? '✔ Instrument looks normal' : q.status === 'check' ? '⚠ Check the instrument' : 'Measured (no model given, so no comparison with past runs)';
    const d = el('div', {className: 'qc ' + cls}, el('h3', {textContent: `${q.run}: ${word}`}));
    const t = el('table');
    for (const [k, lab] of keys) { const v = q.metrics[k]; if (v === undefined || v === null) continue;
      const z = q.reference && q.reference[k] ? q.reference[k].z : null;
      t.append(el('tr', {}, el('td', {textContent: lab}), el('td', {textContent: Number(v).toLocaleString(undefined, {maximumFractionDigits: 2})}),
        el('td', {className: 'small', textContent: z !== null && z !== undefined ? `usual ${Number(q.reference[k].median).toLocaleString(undefined, {maximumFractionDigits: 2})}` : ''}))); }
    d.append(t);
    if (q.flags && q.flags.length) { const ul = el('ul'); q.flags.forEach(f => ul.append(el('li', {textContent: f}))); d.append(el('b', {textContent: 'Unusual:'}), ul); }
    box.append(d);
  }
}

function configEditor() {
  const c = el('div', {className: 'card'});
  const t = el('textarea', {style: 'min-height:260px'}); const msg = el('span', {className: 'small'});
  const name = () => CUR.values.config || 'qc_train.json';
  const load = async () => { try { const r = await api('/api/text?path=' + encodeURIComponent(name())); t.value = r.text; msg.textContent = 'opened ' + r.path; } catch (e) { msg.textContent = e.message + ' (run the step "init" first)'; } };
  const save = async () => { try { const r = await api('/api/text', {path: name(), text: t.value}); msg.textContent = 'saved ' + r.path; } catch (e) { msg.textContent = e.message; } };
  window.reloadConfig = () => load().catch(() => {}); load();
  c.append(el('b', {textContent: 'Config file editor'}), el('p', {className: 'small', textContent: 'Fill in the run files, label reports, library and output folder. docs/qc-training.md explains each entry.'}),
           el('div', {className: 'actions'}, el('button', {textContent: 'Open', onclick: load}), el('button', {textContent: 'Save', onclick: save}), msg), t);
  return c;
}

// file chooser (lists folders on this computer through the local server)
let M = null;
async function browse(multi, done) {
  M = {multi, done, sel: new Set()}; $('#modal').style.display = 'flex'; $('#mName').value = '';
  $('#mTitle').textContent = multi ? 'Choose files (click several)' : 'Choose a file or folder';
  await lsTo(store.get('lastdir') || SPEC.workdir);
}
async function lsTo(p) {
  const r = await api('/api/ls?path=' + encodeURIComponent(p || '')); M.dir = r; M.sel.clear(); $('#mPath').value = r.path;
  if (r.path) store.set('lastdir', r.path);
  const L = $('#mList'); L.innerHTML = '';
  if (r.error) L.append(el('div', {className: 'err', textContent: r.error}));
  r.dirs.forEach(d => L.append(el('div', {textContent: '📁 ' + d, ondblclick: () => lsTo(r.path ? join(r.path, d) : d), onclick: e => pick(e, d, true)})));
  r.files.forEach(f => L.append(el('div', {textContent: '📄 ' + f, onclick: e => pick(e, f, false), ondblclick: () => { M.sel = new Set([f]); ok(); }})));
}
function join(a, b) { return a.endsWith(M.dir.sep) ? a + b : a + M.dir.sep + b; }
function pick(e, name, isDir) {
  if (!M.multi) M.sel.clear();
  M.sel.has(name) ? M.sel.delete(name) : M.sel.add(name);
  [...$('#mList').children].forEach(c => c.classList.toggle('sel', M.sel.has(c.textContent.slice(3))));
  if (!M.multi) $('#mName').value = name;
}
function ok() {
  const names = M.sel.size ? [...M.sel] : ($('#mName').value ? [$('#mName').value] : []);
  const out = names.length ? names.map(n => join(M.dir.path, n)) : [M.dir.path];
  $('#modal').style.display = 'none'; M.done(out);
}
$('#mUp').onclick = () => M.dir.parent !== null && lsTo(M.dir.parent);
$('#mGo').onclick = () => lsTo($('#mPath').value);
$('#mPath').onkeydown = e => { if (e.key === 'Enter') lsTo($('#mPath').value); };
$('#mCancel').onclick = () => { $('#modal').style.display = 'none'; };
$('#mOk').onclick = ok;
$('#wdBrowse').onclick = () => browse(false, p => { $('#workdir').value = p[0]; });
$('#saveSet').onclick = async () => {
  try { const r = await api('/api/settings', {workdir: $('#workdir').value, fastdia: $('#fastdia').value});
        SPEC.workdir = r.workdir; SPEC.fastdia = r.fastdia; SPEC.fastdia_found = r.fastdia_found; $('#workdir').value = r.workdir;
        $('#setMsg').textContent = r.fastdia_found ? 'saved' : 'saved, but fastdia was not found there'; }
  catch (e) { $('#setMsg').textContent = e.message; }
};
init();
</script></body></html>
"""

if __name__ == "__main__":
    main()
