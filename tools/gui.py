#!/usr/bin/env python3
"""fastdia in the browser: a form for every command and option, run with one click.

    python tools/gui.py                 # opens http://127.0.0.1:8765/?token=... in your browser
    python tools/gui.py --port 9000 --no-browser --workdir D:/QC

Everything runs on this computer. The page only talks to this program, which listens on 127.0.0.1 and asks
for a secret token (in the link it opens), so other computers and other web pages cannot use it. Python
standard library only. The forms for the Python tools are read from their own option
lists when the page starts, so new options appear by themselves; the fastdia options are listed in
FASTDIA_COMMANDS below (tools/test_gui.py checks that none is missing). Guide: docs/gui.md.
"""
import argparse
import glob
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
# The fastdia logo in the page header and as the browser tab icon (packaging/icons, made from docs/logo.png).
# In the source tree they are in packaging/icons; the installed packages (docs/install.md) put them in icons/.
ICONS = next((d for d in (os.path.join(ROOT, "packaging", "icons"), os.path.join(ROOT, "icons"))
              if os.path.isdir(d)), os.path.join(ROOT, "icons"))
TERMS = "THIRD-PARTY-TERMS.txt"
IMAGES = {"/logo.png": os.path.join(ICONS, "logo-header.png"), "/favicon.png": os.path.join(ICONS, "fastdia-256.png")}
sys.path.insert(0, TOOLS)
import gui_plots  # noqa: E402
import mods as modlist  # noqa: E402

# Python for the tool steps: python.exe even when the interface itself runs windowless under pythonw.exe (Windows).
PYTHON = sys.executable
if os.path.basename(PYTHON).lower() == "pythonw.exe" and os.path.isfile(os.path.join(os.path.dirname(PYTHON), "python.exe")):
    PYTHON = os.path.join(os.path.dirname(PYTHON), "python.exe")
# Started without a console (the installed icons): child programs must not open console windows of their own.
NO_WINDOW = {"creationflags": 0x08000000} if os.name == "nt" else {}  # CREATE_NO_WINDOW
# A job runs in its own process group, so Stop ends it together with everything it started (fastdia, DIA-NN,
# peptdeep workers), not just the Python wrapper.
JOB_GROUP = ({"creationflags": 0x08000000 | 0x00000200} if os.name == "nt"  # + CREATE_NEW_PROCESS_GROUP
             else {"start_new_session": True})


def kill_tree(proc, grace=5.0):
    """Stop proc and all its children: SIGTERM to the group, SIGKILL after `grace` s (Windows: taskkill /T)."""
    if proc is None or proc.poll() is not None:
        return
    if os.name == "nt":
        subprocess.run(["taskkill", "/T", "/F", "/PID", str(proc.pid)], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, **NO_WINDOW)
        return
    import signal
    try:
        pgid = os.getpgid(proc.pid)
        os.killpg(pgid, signal.SIGTERM)
    except (ProcessLookupError, PermissionError):
        return

    def finish():
        try:
            proc.wait(timeout=grace)
        except subprocess.TimeoutExpired:
            pass
        try:  # children may outlive the wrapper; the group is killed either way
            os.killpg(pgid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass
    threading.Thread(target=finish, daemon=True).start()
SESSION = os.path.join(os.path.expanduser("~"), ".fastdia", "gui-session.json")

# ---------------------------------------------------------------------------------------------------------------
# fastdia (C++) options. Kinds: path (file or folder), paths (several, one --flag each), int, float, text,
# choice, flag (on/off), positional.

DIGEST = ["missed-cleavages", "min-length", "max-length", "min-charge", "max-charge", "min-mz", "max-mz",
          "fixed-mods", "variable-mods", "var-mods", "no-met-excision"]
MOD_FIELDS = {"fixed-mods", "variable-mods"}  # shown as a tick-box list of modifications
SEARCH_SWITCHES = ["second-pass", "no-deconvolve", "no-protein-evidence", "no-stage2", "no-protein-expectation",
                   "no-matched-filter", "no-ladder", "no-ratio-dev", "no-detection-features", "no-ext-features"]

O = {  # name: (kind, default, help[, choices])
    "lib": ("path", None, "Predicted spectral library: a ready .fdlib, or a DIA-NN-style table (.tsv/.csv)"),
    "fasta": ("path", None, "Protein list (FASTA)"),
    "decoy-lib": ("path", None, "Decoys predicted by DIA-NN from a shuffled FASTA (with a --lib table)"),
    "run": ("paths", None, "Run file(s): mzML or Thermo .raw"),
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
    "max-length": ("int", "52", "Longest peptide"),
    "min-charge": ("int", "2", "Lowest precursor charge"),
    "max-charge": ("int", "3", "Highest precursor charge"),
    "min-mz": ("float", "400", "Lowest precursor m/z"),
    "max-mz": ("float", "1200", "Highest precursor m/z"),
    "var-mods": ("int", "5", "Max variable modifications per peptide"),
    "fixed-mods": ("mods", modlist.DEFAULT_FIXED, "Modifications on every matching residue"),
    "variable-mods": ("mods", modlist.DEFAULT_VARIABLE, "Modifications that may or may not be there"),
    "no-met-excision": ("flag", None, "Do not also digest proteins without their initiator Met"),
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
    "set-reference": ("flag", None, "Store the metrics of these runs in the model as the normal range (at least 3 good runs)"),
    "labels": ("paths", None, "Search reports of the runs: DIA-NN, Spectronaut or fastdia (.tsv, .csv)"),
    "any-label": ("flag", None, "A precursor counts when any report has it (default: every report that covers the run)"),
    "entrapment": ("path", None, "FASTA of proteins in the library that cannot be in the sample, to measure the real error rate"),
    "test-runs": ("list", None, "Run names kept out of the training, wildcards allowed (default: a random 10%)"),
    "reference-runs": ("list", None, "Run names that define the normal range, wildcards allowed (default: all training runs)"),
    "min-frac": ("float", "0.5", "A precursor joins the panel when it is in this share of the training runs"),
    "epochs": ("int", "20", "Passes over the training data"),
    "job": ("text", None, "K/N: prepare only every Nth run, starting at run K, to share the work between computers"),
    "keep": ("path", None, "Panel table: precursors to keep (Precursor.Id, optional iRT)"),
    "proteins": ("int", None, "Number of simulated proteins"),
    "protein-fraction": ("float", "1", "Share of proteins in the sample"),
    "present": ("float", "0.3", "Share of their precursors that elute"),
    "seed": ("int", "7", "Random seed (another seed = another run of the same proteome)"),
    "out-mzml": ("path", None, "Simulated run to write (mzML)"),
    "out-fasta": ("path", None, "Simulated FASTA to write"),
    "raw": ("paths", None, "Thermo .raw files, or folders with them"),
    "out-dir": ("path", None, "Folder for the .mzML files (default: next to each .raw file)"),
    "overwrite": ("flag", None, "Convert again when the .mzML already exists"),
    "all": ("flag", None, "All 2,855 UniMod modifications, not only the common ones"),
}

FASTDIA_COMMANDS = {  # command: (title, description, [(option, required, overrides)])
    "mods": ("fastdia mods", "List the modifications fastdia knows (names to use for fixed and variable "
             "modifications).", ["all"]),
    "search": ("fastdia search", "Search runs against a library (the main analysis).",
               ["lib", "fasta", ("run", True), ("out", False, {"default": "report.tsv", "help": "Report (TSV)"}),
                "threads", "fdr", "save-lib", "label", "decoy-lib", "scout-top", "scout-q", "top-fragments"]
               + DIGEST + SEARCH_SWITCHES),
    "qc": ("fastdia qc", "HeLa QC: search a fixed panel with a pretrained network, in seconds.",
           [("lib", True, {"help": "Panel library (.fdlib) made when the model was trained"}),
            ("model", False, {"help": "QC model (.fdqc). Without it: classifiers are trained on the run"}),
            ("run", True), ("out", False, {"default": "report.tsv", "help": "Report (TSV)"}), "qc-json", "threads",
            "fdr", "set-reference", "top-fragments"] + SEARCH_SWITCHES),
    "qc-train": ("fastdia qc-train", "Train the HeLa QC model on earlier runs and their search results.",
                 [("lib", True, {"help": "Full library (.fdlib), entrapment proteins included"}), ("run", True),
                  ("labels", True), ("out-dir", True, {"help": "Folder for the model, the panel and the test results"}),
                  "entrapment", "any-label", "test-runs", "reference-runs", "label", "min-frac", "epochs", "job",
                  ("seed", False, {"default": "1", "help": "Random seed of the training"}), "threads", "fdr"] + SEARCH_SWITCHES),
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
    "convert": ("fastdia convert", "Convert Thermo .raw files to indexed mzML, for other programs.",
                [("raw", True), "out-dir", "overwrite", "threads"]),
    "bench": ("fastdia bench", "Speed and accuracy test on simulated data.",
              [("proteins", False, {"default": "2000"}), "protein-fraction", "present", "scout-top", "scout-q",
               "threads", "fdr", "top-fragments"] + DIGEST + SEARCH_SWITCHES),
    "apd-check": ("fastdia apd-check", "Developer check: AlphaPeptDeep in fastdia vs peptdeep.",
                  [("in", True), "model", "instrument", "nce", ("out", True), "threads"]),
}

PY_TOOLS = ["fastdia_run.py", "diann_library.py", "compare_with_diann.py", "entrapment.py", "diann_scout.py",
            "mzml_index.py", "alphapeptdeep_library.py", "apd_weights.py", "apd_check.py", "check_env.py",
            "qc/train_qc.py", "fetch_fasta.py"]

# The guided pages: (id, menu group, title, description, form, options shown first, preset values)
GUIDED = [
    ("analyse", "Everyday", "Analyse runs",
     "Find the peptides and proteins in your runs. The first time, give the FASTA and DIA-NN: the library is made "
     "once and reused. Later, pick the library by its name.",
     "py:fastdia_run.py", ["run", "fasta", "library", "diann", "fixed-mods", "variable-mods", "label", "out", "threads",
                           "generate"], {"yes": True}),
    ("qc", "Everyday", "HeLa QC check",
     "Check the instrument with a HeLa run in seconds. Needs the panel library and model from 'Train the QC model'.",
     "fastdia:qc", ["run", "lib", "model", "out", "qc-json"], {}),
    ("library", "Set up", "Make a library",
     "Predict the library for a FASTA, once. Choose DIA-NN or AlphaPeptDeep. It is saved in the library folder "
     "under the label you give.", "py:diann_library.py",
     ["fasta", "predictor", "diann", "label", "apd-instrument", "apd-nce", "fixed-mods", "variable-mods", "generate",
      "list"],
     {"generate": True, "yes": True}),
    ("train", "Set up", "Train the QC model",
     "Train the HeLa QC model from scratch (docs/qc-training.md). Give the proteome and the entrapment proteome "
     "(a FASTA file, or a UniProt ID or name such as human or arabidopsis: downloaded once). First run with "
     "'Until' = fasta and search your runs in Spectronaut/DIA-NN with the FASTA it prints; then give the runs and "
     "those reports and run again with 'Until' = train. Every step resumes where it stopped.", "py:qc/train_qc.py",
     ["proteome", "entrapment", "until", "diann", "runs", "labels", "workdir", "description", "reference-runs",
      "test-runs", "min-length", "max-length", "missed-cleavages", "fixed-mods", "variable-mods"],
     {"until": "fasta"}),
    ("convert", "Set up", "Convert .raw to mzML",
     "Optional: fastdia reads Thermo .raw files directly. Use this to make mzML files for other programs, many files "
     "at once. Files that already have their .mzML are skipped.",
     "fastdia:convert", ["raw", "out-dir", "overwrite"], {}),
    ("entrapment", "Check", "Check the error rate",
     "Entrapment test: 'make' adds proteins that cannot be in the sample; after a search, 'evaluate' counts them "
     "to measure the real error rate.", "py:entrapment.py", None, {}),
    ("compare", "Check", "Compare with DIA-NN",
     "Run fastdia and DIA-NN on the same runs and compare what they find.", "py:compare_with_diann.py",
     ["fasta", "run", "diann", "out-dir", "threads"], {}),
]



def packaged_guided():
    """The installed packages (started from the fastdia icon) have no DIA-NN and no conda: make new libraries with
    the AlphaPeptDeep model that ships with them, so 'Analyse runs' needs only runs and a FASTA."""
    out = []
    for g in GUIDED:
        g = list(g)
        if g[0] == "analyse":
            g[3] = ("Find the peptides and proteins in your runs. The first time, give the FASTA: the library is "
                    "predicted with AlphaPeptDeep (set your instrument and collision energy), saved and reused. "
                    "Later, pick the library by its name.")
            g[5] = ["run", "fasta", "library", "apd-instrument", "apd-nce", "fixed-mods", "variable-mods", "label",
                    "generate", "out", "threads", "predictor", "diann"]
            # Ticked: the first run of a FASTA predicts its library (shown on the form, so it can be unticked;
            # an existing library for the same FASTA and settings is reused either way).
            g[6] = dict(g[6], predictor="alphapeptdeep", generate=True)
        elif g[0] == "library":
            g[6] = dict(g[6], predictor="alphapeptdeep")
        out.append(tuple(g))
    return out


FRIENDLY = {"fixed-mods": "Fixed modifications", "variable-mods": "Variable modifications",
            "var-mods": "Max variable modifications", "no-met-excision": "No initiator-Met removal",
            "apd-instrument": "Instrument", "apd-nce": "Collision energy (NCE)", "run": "Runs", "raw": "Raw files", "out-dir": "Output folder",
            "raw-files": "Thermo .raw files", "fasta": "FASTA", "lib": "Library", "library": "Library", "diann": "DIA-NN program",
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


PATH_YES = {"raw", "qc-json", "data", "src", "dst", "precursors", "zip", "proteome", "entrapment"}
PATH_NO = {"diann-extra", "expand-extra", "run-name", "test-runs", "reference-runs", "label", "scores",
           "description", "model-name"}


def looks_like_path(f):
    n = f["name"].replace("-", "_") + "_"
    return f["kind"] in ("text", "list") and f["name"] not in PATH_NO and (
        f["name"] in PATH_YES or any(w in n for w in PATH_WORDS))


def introspect(tool):
    try:
        p = subprocess.run([PYTHON, "-c", INTROSPECT, os.path.join(TOOLS, tool)], capture_output=True,
                           text=True, timeout=120, cwd=ROOT, **NO_WINDOW)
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
                if f["name"] in MOD_FIELDS:
                    f["kind"] = "mods"
                elif looks_like_path(f):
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
# The modification list for the tick boxes: every UniMod entry fastdia knows (common ones first).
try:
    MOD_CHOICES = [[r["label"], 1 if r["common"] else 0] for r in modlist.rows()]
except SystemExit:  # table missing: the fields stay plain text
    MOD_CHOICES = []


def find_fastdia():
    exe = ".exe" if os.name == "nt" else ""
    for c in ("build/fastdia", "build/Release/fastdia", "build/RelWithDebInfo/fastdia", "build-release/fastdia"):
        p = os.path.join(ROOT, c + exe)
        if os.path.isfile(p):
            return p
    return shutil.which("fastdia") or os.path.join(ROOT, "build", "fastdia" + exe)


RUN_FIELDS = {"run", "diann-run", "runs"}  # fields that take runs: files, folders, wildcards
RUN_EXT = (".mzml", ".raw")

# How a form treats Thermo .raw files in its runs. Forms whose runs only fastdia reads can use them directly (the
# fastdia-raw helper, docs/usage.md section 3); the forms that run DIA-NN convert by default, so both programs get the
# same file.
RAW_DIRECT, RAW_CONVERT = "read directly", "convert to mzML first"
RAW_BY_DEFAULT_DIRECT = {"fastdia:search", "fastdia:qc", "fastdia:qc-train", "py:fastdia_run.py", "py:qc/train_qc.py"}


def add_raw_fields(form):
    """A choice of this page (not an option of the command) after the runs: read .raw files or convert them."""
    at = [i for i, f in enumerate(form["fields"]) if f["name"] in RUN_FIELDS]
    if not at:
        return
    direct = form["id"] in RAW_BY_DEFAULT_DIRECT
    field = {"flag": None, "required": False, "gui": True, "name": "raw-files", "kind": "choice",
             "choices": [RAW_DIRECT, RAW_CONVERT], "default": RAW_DIRECT if direct else RAW_CONVERT,
             "help": "Reading directly needs no mzML file." if direct else
                     "The .mzML files are kept next to the .raw files and reused, so DIA-NN and fastdia read the same "
                     "file."}
    form["fields"].insert(at[-1] + 1, field)


def ask_raw_reader(fastdia):
    """The .raw helper this fastdia uses ("" if none), as `fastdia version` reports it."""
    try:
        p = subprocess.run([fastdia, "version"], capture_output=True, text=True, encoding="utf-8", errors="replace",
                           timeout=20, stdin=subprocess.DEVNULL, **NO_WINDOW)
    except (OSError, subprocess.SubprocessError):
        return ""
    m = re.search(r"^Thermo \.raw reader: (.+)$", p.stdout, re.M)
    return "" if not m or m.group(1).strip() == "not installed" else m.group(1).strip()


def mzml_of(raw):
    """Where `fastdia convert` puts the mzML of a .raw file."""
    return os.path.splitext(raw)[0] + ".mzML"


def expand_runs(items, workdir):
    """Files, folders (every .mzML/.raw inside, not in subfolders) and wildcards -> run files, in a stable order.
    A .raw file whose .mzML already sits next to it uses that .mzML."""
    out = []
    for it in items:
        p = it if os.path.isabs(os.path.expanduser(it)) else os.path.join(workdir, it)
        p = os.path.expanduser(p)
        if os.path.isdir(p):
            found = sorted(os.path.join(p, n) for n in os.listdir(p) if n.lower().endswith(RUN_EXT))
            if not found:
                raise ValueError(f"no .mzML or .raw files in the folder {it}")
            stems = {os.path.splitext(x)[0] for x in found if x.lower().endswith(".mzml")}
            out += [x for x in found if x.lower().endswith(".mzml") or os.path.splitext(x)[0] not in stems]
        elif any(c in it for c in "*?["):
            found = sorted(glob.glob(p))
            if not found:
                raise ValueError(f"no files match {it}")
            stems = {os.path.splitext(x)[0] for x in found if x.lower().endswith(".mzml")}
            out += [x for x in found if not x.lower().endswith(".raw") or os.path.splitext(x)[0] not in stems]
        else:
            out.append(it)
    seen, res = set(), []
    for x in out:
        if x not in seen:
            seen.add(x)
            res.append(x)
    return res


def parse_progress(line):
    """fastdia's "progress: [12.3%] predicting spectra ..." lines -> {percent (None if unknown), text, at}, else None."""
    m = re.match(r"progress: (?:\[([\d.]+)%\] )?(.+)", line)
    return {"percent": float(m.group(1)) if m.group(1) else None, "text": m.group(2), "at": time.time()} if m else None


class State:
    def __init__(self, workdir, fastdia):
        self.last_seen = time.time()  # last request from an open page (it checks in every few seconds)
        self.workdir, self.fastdia = workdir, fastdia
        self.raw_reader = ask_raw_reader(fastdia)
        self.forms, self.errors = {}, {}
        self.jobs, self.lock, self.next_id = {}, threading.Lock(), 1

    def load(self):
        f = fastdia_forms()
        p, self.errors = py_forms()
        f.update(p)
        for form in f.values():
            add_raw_fields(form)
        self.forms = f

    def form(self, form_id, sub=None):
        form = self.forms.get(form_id)
        if form is None:
            raise ValueError(f"unknown form {form_id}")
        if form.get("subforms"):
            if sub not in form["subforms"]:
                raise ValueError("choose what to do first")
            form = self.forms[f"{form_id}:{sub}"]
        return form

    def build(self, form_id, values, sub=None):
        """-> list of steps (each an argv): the .raw conversion, if any, then the command itself."""
        form = self.form(form_id, sub)
        argv = [self.fastdia] if form["program"] == "fastdia" else [PYTHON, "-u",
                                                                     os.path.join(TOOLS, form["script"])]
        argv += form["subcommand"]
        positional, convert = [], []
        raw_choice = values.get("raw-files") or next((f["default"] for f in form["fields"] if f["name"] == "raw-files"),
                                                     RAW_CONVERT)
        direct = raw_choice == RAW_DIRECT
        names = {f["name"] for f in form["fields"]}
        for f in form["fields"]:
            if f.get("gui"):
                continue
            v = values.get(f["name"])
            if f["kind"] == "flag":
                if v is True and f["flag"]:
                    argv.append(f["flag"])
                continue
            items = [x.strip() for x in str(v or "").splitlines() if x.strip()] if f["kind"] in ("paths", "list") \
                else ([str(v).strip()] if v not in (None, "") and str(v).strip() else [])
            if f["name"] == "raw":  # fastdia takes files and folders; wildcards are resolved here
                items = [y for x in items for y in (sorted(glob.glob(os.path.join(self.workdir, os.path.expanduser(x))))
                                                    if any(c in x for c in "*?[") else [x])]
            if items and f["name"] in RUN_FIELDS:
                items = expand_runs(items, self.workdir)
            if any(x.lower().endswith(".raw") for x in items) and not self.raw_reader:
                raise ValueError("this fastdia has no helper to read Thermo .raw files: use an installed package, or "
                                 "build the helper (docs/install.md, Thermo .raw reader)")
            if items and f["name"] in RUN_FIELDS:
                for i, x in enumerate(items):
                    if x.lower().endswith(".raw") and not direct:
                        if x not in convert:
                            convert.append(x)
                        items[i] = mzml_of(x)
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
        steps = [argv + positional]
        if convert:
            step = [self.fastdia, "convert"]
            for x in convert:
                step += ["--raw", x]
            steps.insert(0, step)
        return steps

    def expected_outputs(self, form_id, values, sub=None):
        """Files to plot when the job ends, besides those its log names (DIA-NN comparison folder)."""
        if form_id.startswith("py:compare_with_diann.py"):
            return [os.path.join(self.workdir, values.get("out-dir") or "comparison", "precursors.tsv")]
        return []

    def run(self, steps, form_id, extra_outputs=()):
        with self.lock:
            jid = self.next_id
            self.next_id += 1
            job = {"id": jid, "form": form_id, "steps": steps, "argv": steps[-1], "lines": [], "status": "running",
                   "code": None, "start": time.time(), "end": None, "qc": [], "proc": None, "outputs": [],
                   "extra": list(extra_outputs), "progress": None}
            self.jobs[jid] = job
        threading.Thread(target=self._work, args=(job,), daemon=True).start()
        return jid

    def busy(self):
        return any(j["status"] in ("running", "stopping") for j in self.jobs.values())

    def stop_all(self):
        for job in self.jobs.values():
            if job["proc"] and job["proc"].poll() is None:
                job["status"] = "stopping"
                kill_tree(job["proc"])

    def _work(self, job):
        env = dict(os.environ, PYTHONUNBUFFERED="1", FASTDIA_PROGRESS="2",
                   FASTDIA_CLOCK_START=f"{job['start']:.0f}")  # one clock for all steps
        code = 0
        for i, argv in enumerate(job["steps"]):
            if job["status"] == "stopping":
                break
            if len(job["steps"]) > 1:
                job["lines"].append(f"=== step {i + 1} of {len(job['steps'])}: {os.path.basename(argv[0])} "
                                    + " ".join(argv[1:3]) + (" ..." if len(argv) > 3 else ""))
            job["progress"] = None
            try:
                job["proc"] = subprocess.Popen(argv, cwd=self.workdir, stdout=subprocess.PIPE,
                                               stderr=subprocess.STDOUT, stdin=subprocess.PIPE, text=True, bufsize=1,
                                               env=env, encoding="utf-8", errors="replace", **JOB_GROUP)
            except OSError as e:
                job["lines"].append(f"could not start {argv[0]}: {e}")
                code = -1
                break
            self._pump(job)
            code = job["proc"].wait()
            if code != 0:
                break
        outs = gui_plots.outputs_in_log(job["lines"], self.workdir)
        outs += [p for p in job["extra"] if os.path.exists(p) and p not in outs]
        job.update(code=code, end=time.time(), outputs=[p for p in outs if not p.lower().endswith(".json")] +
                   [p for p in outs if p.lower().endswith(".json")],
                   status="stopped" if job["status"] == "stopping" else ("done" if code == 0 else "failed"))

    def _pump(self, job):
        qc_re = re.compile(r"flags -> (.+?\.json) \(")
        for line in job["proc"].stdout:
            line = line.rstrip("\n")
            p = parse_progress(line)
            if p:  # shown as the bar above the messages, not as one more message
                job["progress"] = p
                continue
            job["lines"].append(line)
            m = qc_re.search(line)
            if m:
                path = m.group(1) if os.path.isabs(m.group(1)) else os.path.join(self.workdir, m.group(1))
                try:
                    with open(path, encoding="utf-8") as f:
                        job["qc"].append(json.load(f))
                except (OSError, ValueError):
                    pass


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


def about(state):
    """The About page: version, and the attribution and terms Thermo's license asks for."""
    try:
        p = subprocess.run([state.fastdia, "version"], capture_output=True, text=True, encoding="utf-8",
                           errors="replace", timeout=20, stdin=subprocess.DEVNULL, **NO_WINDOW)
        version = (p.stdout.splitlines() or [""])[0]
    except (OSError, subprocess.SubprocessError):
        version = "fastdia"
    terms = ""
    for p in (os.path.join(ROOT, "packaging", TERMS), os.path.join(ROOT, "..", "doc", "fastdia", TERMS)):
        if os.path.isfile(p):
            with open(p, encoding="utf-8") as f:
                terms = f.read()
            break
    return {"version": version, "raw_reader": state.raw_reader, "terms": terms,
            "notices": ["RawFileReader. Copyright © 2016-2026 by Thermo Fisher Scientific, Inc. All rights reserved.",
                        "RawFileReader reading tool. Copyright © 2016 by Thermo Fisher Scientific, Inc. All rights "
                        "reserved."]}


def make_handler(state, token):
    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def send(self, code, body, ctype="application/json"):
            data = body if isinstance(body, bytes) else (json.dumps(body) if ctype == "application/json"
                                                         else body).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", ctype if ctype.startswith("image/") else ctype + "; charset=utf-8")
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
            if u.path in IMAGES:
                try:
                    with open(IMAGES[u.path], "rb") as f:
                        return self.send(200, f.read(), "image/png")
                except OSError:
                    return self.send(404, {"error": "no logo"})
            if not self.allowed():
                return self.send(403, {"error": "forbidden"})
            state.last_seen = time.time()
            if u.path == "/api/about":
                return self.send(200, about(state))
            if u.path == "/api/ping":
                return self.send(200, {"ok": True})
            if u.path == "/api/spec":
                return self.send(200, {"forms": state.forms, "errors": state.errors, "guided": [
                    {"id": g[0], "group": g[1], "title": g[2], "desc": g[3], "form": g[4], "basic": g[5],
                     "preset": g[6]} for g in GUIDED], "workdir": state.workdir, "fastdia": state.fastdia,
                    "fastdia_found": os.path.isfile(state.fastdia), "friendly": FRIENDLY, "sep": os.sep,
                    "raw_reader": state.raw_reader, "mods": MOD_CHOICES})
            if u.path == "/api/ls":
                return self.send(200, list_dir(q.get("path", "")))
            if u.path == "/api/job":
                job = state.jobs.get(int(q.get("id", 0)))
                if not job:
                    return self.send(404, {"error": "no such job"})
                start = int(q.get("from", 0))
                return self.send(200, {k: job[k] for k in ("id", "status", "code", "start", "end", "qc", "argv",
                                                          "outputs", "steps", "progress")}
                                 | {"lines": job["lines"][start:], "n": len(job["lines"]), "now": time.time()})
            if u.path == "/api/plots":
                try:
                    p = os.path.join(state.workdir, os.path.expanduser(q.get("path", "")))
                    return self.send(200, gui_plots.plots_for(p, float(q.get("fdr") or 0.01),
                                                              float(q.get("ratio") or 1), q.get("run") or None))
                except (OSError, ValueError, KeyError) as e:
                    return self.send(400, {"error": str(e)})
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
                state.last_seen = time.time()
                if u.path == "/api/quit":
                    state.stop_all()
                    threading.Thread(target=self.server.shutdown, daemon=True).start()
                    return self.send(200, {"ok": True})
                if u.path in ("/api/preview", "/api/run"):
                    steps = state.build(b.get("form"), b.get("values") or {}, b.get("sub"))
                    if u.path == "/api/preview":
                        return self.send(200, {"steps": steps})
                    extra = state.expected_outputs(b.get("form"), b.get("values") or {}, b.get("sub"))
                    return self.send(200, {"id": state.run(steps, b.get("form"), extra)})
                if u.path == "/api/stop":
                    job = state.jobs.get(int(b.get("id", 0)))
                    if job and job["status"] == "running":
                        job["status"] = "stopping"
                        if job["proc"] and job["proc"].poll() is None:
                            kill_tree(job["proc"])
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
                    if fd != state.fastdia:
                        state.raw_reader = ask_raw_reader(fd)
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
    ap.add_argument("--packaged", action="store_true",
                    help="started from an installed package: new libraries use the bundled AlphaPeptDeep model")
    ap.add_argument("--quiet", action="store_true",
                    help="started from an icon without a terminal: write messages to ~/.fastdia/gui.log, open the "
                         "page that is already running instead of a second copy, and stop a few minutes after the "
                         "last browser tab is closed (unless a run is still going)")
    a = ap.parse_args()
    if a.quiet or sys.stdout is None:  # pythonw.exe has no console at all
        os.makedirs(os.path.dirname(SESSION), exist_ok=True)
        sys.stdout = sys.stderr = open(os.path.join(os.path.dirname(SESSION), "gui.log"), "a", encoding="utf-8",
                                       buffering=1)
        print(f"--- {time.strftime('%Y-%m-%d %H:%M:%S')} starting", flush=True)
        if reopen_running(a.no_browser):
            return
    if a.packaged:
        GUIDED[:] = packaged_guided()
        PY_TOOLS.remove("apd_check.py")  # developer check against peptdeep: needs numpy and peptdeep
    state = State(os.path.abspath(a.workdir), a.fastdia or find_fastdia())
    print("reading the options of every tool ...", flush=True)
    state.load()
    for tool, err in state.errors.items():
        print(f"  {tool}: not available ({err})", flush=True)
    token = a.token or secrets.token_urlsafe(16)
    try:
        srv = ThreadingHTTPServer(("127.0.0.1", a.port), make_handler(state, token))
    except OSError:  # port taken (e.g. the interface is already open in another window): any free port
        srv = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(state, token))
    url = f"http://127.0.0.1:{srv.server_address[1]}/?token={token}"
    print(f"fastdia GUI: {url}\n(keep this window open while you use it; Ctrl+C to stop, or Quit on the page)",
          flush=True)
    if a.quiet:
        try:
            with open(SESSION, "w", encoding="utf-8") as f:
                json.dump({"url": url, "pid": os.getpid()}, f)
        except OSError:
            pass
        threading.Thread(target=idle_exit, args=(state, srv), daemon=True).start()
    if not a.no_browser:
        threading.Timer(0.5, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    state.stop_all()
    if a.quiet:
        try:
            with open(SESSION, encoding="utf-8") as f:
                mine = json.load(f).get("url") == url
            if mine:
                os.remove(SESSION)
        except (OSError, ValueError):
            pass
    print("stopped", flush=True)


IDLE_MINUTES = 5  # browsers slow background tabs' timers to about once a minute, so allow several missed check-ins


def idle_exit(state, srv):
    """--quiet: there is no window to close, so stop once no page has checked in for a while and nothing runs."""
    while True:
        time.sleep(30)
        if not state.busy() and time.time() - state.last_seen > IDLE_MINUTES * 60:
            print("no open page for a while: stopping", flush=True)
            srv.shutdown()
            return


def reopen_running(no_browser):
    """--quiet: if this interface is already running (an earlier click), open its page again and say so."""
    try:
        with open(SESSION, encoding="utf-8") as f:
            url = json.load(f)["url"]
        from urllib.request import Request, urlopen
        u = urlparse(url)
        tok = parse_qs(u.query)["token"][0]
        with urlopen(Request(f"{u.scheme}://{u.netloc}/api/ping", headers={"X-Token": tok}), timeout=3) as r:
            if r.status != 200:
                return False
    except Exception:  # noqa: BLE001 (no earlier copy, or it has stopped: start a new one)
        return False
    print(f"already running: {url}", flush=True)
    if not no_browser:
        webbrowser.open(url)
    return True


PAGE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>fastdia</title>
<link rel="icon" type="image/png" href="/favicon.png">
<style>
:root{--bg:#f5f2ea;--card:#fff;--ink:#16233a;--muted:#5b6778;--line:#e3ded2;--acc:#0f9b83;--acc2:#0b7d6a;--sun:#f5c431;--sun2:#e3ad12;
--navy:#16233a;--navy2:#1f3150;--ok:#1a7f37;--warn:#b35900;--bad:#c62828}
*{box-sizing:border-box}body{margin:0;font:15px/1.45 system-ui,-apple-system,Segoe UI,Roboto,sans-serif;background:var(--bg);color:var(--ink)}
header{position:relative;display:flex;align-items:center;gap:18px;padding:8px 22px;background:var(--card);border-bottom:3px solid var(--navy);overflow:hidden}
header .trace{position:absolute;left:0;right:0;bottom:0;height:46px;width:100%;pointer-events:none;opacity:.55}
header>*{position:relative}
header h1{font-size:20px;margin:0;line-height:0}header h1 img{height:68px;width:auto}
header .tag{display:flex;flex-direction:column;line-height:1.2}header .tag b{font-size:17px;letter-spacing:-.01em}
header .tag span{font-size:12.5px;color:var(--muted)}
header .set{margin-left:auto;display:flex;gap:8px;align-items:center;color:var(--muted);font-size:12.5px;background:rgba(255,255,255,.85);padding:6px 8px;border-radius:10px}
header input{width:260px}
.wrap{display:grid;grid-template-columns:240px 1fr;min-height:calc(100vh - 87px)}
nav{padding:14px 12px;background:var(--navy);color:#c9d4e3;overflow:auto}
nav h3{font-size:11px;text-transform:uppercase;letter-spacing:.12em;color:var(--sun);margin:18px 10px 6px;font-weight:700}
nav h3:first-child{margin-top:4px}
nav a{display:block;padding:7px 12px;border-radius:8px;color:#e4ebf4;text-decoration:none;cursor:pointer;border-left:3px solid transparent;transition:background .12s}
nav a:hover{background:var(--navy2)}nav a.on{background:var(--acc);color:#fff;font-weight:600;border-left-color:var(--sun)}
nav details summary{cursor:pointer;color:#8fa0b8;font-size:11px;text-transform:uppercase;letter-spacing:.12em;margin:18px 10px 6px}
nav details a{font-size:13px;font-family:ui-monospace,Menlo,Consolas,monospace;color:#c9d4e3}
nav .small{color:#8fa0b8;padding:0 10px}
nav .foot{margin:26px 10px 4px;font-size:11.5px;color:#7d8ea7}
nav button.quit{margin:6px 10px;background:transparent;color:#e4ebf4;border-color:#3a4f70;font-size:13px;padding:5px 12px}
nav button.quit:hover{background:var(--navy2)}
main{padding:24px 32px;max-width:1120px}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(500px,1fr));gap:14px}
.chart{background:#fff;border:1px solid var(--line);border-radius:14px;padding:12px 12px 8px}
.chart svg{width:100%;height:auto;display:block}.ctitle{font-weight:600}
.cbtn{display:flex;gap:6px;justify-content:flex-end}.cbtn button{padding:3px 9px;font-size:12px}
.legend{display:flex;flex-wrap:wrap;gap:4px 14px;font-size:12px;color:#666;margin:4px 0}.legend i{display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:5px;vertical-align:-1px}
h3.pgroup{margin:22px 0 8px;font-size:16px}
table.data{border-collapse:collapse;font-size:12.5px;margin:6px 0}table.data td,table.data th{border-bottom:1px solid #eef0f3;padding:3px 10px 3px 0;text-align:left;white-space:nowrap}
#tip{position:fixed;display:none;pointer-events:none;background:#fff;border:1px solid #d0d6de;border-radius:6px;padding:6px 9px;font-size:12px;box-shadow:0 2px 8px rgba(0,0,0,.12);z-index:20}
.cmd{white-space:pre-wrap}
.linkbtn{background:none;border:none;box-shadow:none;color:inherit;opacity:.75;text-decoration:underline;cursor:pointer;padding:4px 6px;font-size:13px}
.linkbtn:hover{opacity:1}
h2{margin:0 0 6px;font-size:26px;letter-spacing:-.02em;display:inline-block;background:linear-gradient(transparent 68%,rgba(245,196,49,.55) 68%,rgba(245,196,49,.55) 92%,transparent 92%)}.desc{color:var(--muted);margin:0 0 16px}
.card{background:var(--card);border:1px solid var(--line);border-top:4px solid var(--acc);border-radius:14px;padding:16px 20px;margin-bottom:16px;box-shadow:0 1px 0 rgba(22,35,58,.04),0 6px 18px -12px rgba(22,35,58,.25)}
.field{display:grid;grid-template-columns:200px 1fr;gap:4px 14px;padding:9px 0;border-top:1px dashed #ebe6da}
.field:first-child{border-top:0}.field label{font-weight:600;padding-top:6px}.field label .req{color:var(--bad)}
.field .help{grid-column:2;color:var(--muted);font-size:13px}
.row{display:flex;gap:6px}input[type=text],textarea,select{width:100%;padding:7px 9px;border:1px solid #d6d0c2;border-radius:8px;font:inherit;background:#fffdf8}
input[type=text]:focus,textarea:focus,select:focus{outline:none;border-color:var(--acc);box-shadow:0 0 0 3px rgba(15,155,131,.18)}
textarea{min-height:64px;font-family:ui-monospace,Menlo,Consolas,monospace;font-size:13px}
button{white-space:nowrap;font:inherit;padding:7px 14px;border-radius:8px;border:1px solid #d6d0c2;background:#fff;cursor:pointer;color:var(--ink)}
button:hover{background:#f3efe4}button.primary{background:var(--sun);border-color:var(--sun2);color:var(--navy);font-weight:700;padding:10px 26px;border-radius:999px;box-shadow:0 3px 0 var(--sun2)}
button.primary:hover{background:#ffd34d}button.primary:active{transform:translateY(2px);box-shadow:0 1px 0 var(--sun2)}button.danger{color:var(--bad)}
details.more>summary{cursor:pointer;color:var(--acc2);margin:6px 0;font-weight:600}
.cmd{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:12.5px;background:#f3efe4;border-radius:8px;padding:8px 10px;word-break:break-all;color:#333}
.err{color:var(--bad);font-weight:600}
.actions{display:flex;gap:10px;align-items:center;margin:4px 0 12px}
pre.log{background:var(--navy);color:#dbe6f2;border-left:4px solid var(--acc);padding:12px;border-radius:8px;max-height:420px;overflow:auto;font-size:12.5px;margin:8px 0;white-space:pre-wrap}
.prog{margin:10px 0}.prog[hidden]{display:none}.prog .bar{height:12px;border-radius:6px;background:#d9e2ec;overflow:hidden;margin-bottom:5px}.prog .bar i{display:block;height:100%;width:0;background:var(--acc);transition:width .6s}
.prog.unknown .bar i{width:30%;animation:slide 1.6s ease-in-out infinite alternate}@keyframes slide{from{margin-left:0}to{margin-left:70%}}
.badge{display:inline-block;padding:3px 10px;border-radius:12px;font-size:13px;font-weight:600;color:#fff}
.b-running{background:var(--acc)}.badge.b-running{animation:pulse 1.4s ease-in-out infinite}@keyframes pulse{50%{opacity:.6}}.b-done{background:var(--ok)}.b-failed{background:var(--bad)}.b-stopped,.b-stopping{background:#777}
.qc{border-radius:10px;padding:14px 18px;margin:10px 0;border:2px solid}.qc.ok{border-color:var(--ok)}.qc.check{border-color:var(--warn)}.qc.none{border-color:#999}
.qc h3{margin:0 0 6px}.qc table{border-collapse:collapse;font-size:13.5px}.qc td{padding:2px 14px 2px 0}
.modal{position:fixed;inset:0;background:rgba(0,0,0,.35);display:none;align-items:center;justify-content:center}
.modal .box{background:#fff;border-radius:14px;width:min(720px,92vw);max-height:80vh;display:flex;flex-direction:column;padding:14px}
.modal .list{overflow:auto;border:1px solid var(--line);border-radius:6px;margin:8px 0;flex:1;min-height:200px}
.modal .list div{padding:5px 10px;cursor:pointer;font-size:14px}.modal .list div:hover{background:#f3efe4}.modal .list div.sel{background:#d7f0ea}
.small{font-size:13px;color:var(--muted)}
.mods{position:relative}.mods-head{display:flex;flex-wrap:wrap;gap:6px;align-items:center;width:100%;text-align:left;min-height:40px;background:#fffdf8;padding:6px 34px 6px 8px;position:relative}
.mods-head .caret{position:absolute;right:12px;top:50%;transform:translateY(-50%);color:var(--muted)}
.chip{background:#d7f0ea;color:var(--acc2);border-radius:999px;padding:2px 10px;font-size:13px;font-weight:600}
.mods-panel{display:none;position:absolute;z-index:15;left:0;right:0;top:calc(100% + 4px);background:#fff;border:1px solid var(--line);border-radius:12px;padding:10px;box-shadow:0 12px 30px -12px rgba(22,35,58,.35)}
.mods-panel.open{display:block}.mods-panel .row{justify-content:flex-end;margin-top:8px}
.mods-list{max-height:280px;overflow:auto;border:1px solid #eee6d6;border-radius:8px;margin-top:8px;padding:4px 0}
.mods-row{display:flex;gap:8px;align-items:center;padding:4px 10px;cursor:pointer;font-size:14px}.mods-row:hover{background:#f3efe4}
.mods-row.rare{color:#3b4a60}.mods-all{display:flex;gap:4px;align-items:center;margin-top:8px}
</style></head><body>
<header><svg class="trace" viewBox="0 0 1400 46" preserveAspectRatio="none" aria-hidden="true"><path d="M380,46 L380,46.0 L384,46.0 L388,46.0 L392,46.0 L396,46.0 L400,46.0 L404,46.0 L408,46.0 L412,46.0 L416,46.0 L420,46.0 L424,46.0 L428,46.0 L432,46.0 L436,46.0 L440,45.9 L444,44.9 L448,40.8 L452,30.2 L456,15.2 L460,7.7 L464,15.5 L468,30.5 L472,41.0 L476,45.0 L480,45.8 L484,45.9 L488,45.6 L492,44.7 L496,42.9 L500,40.3 L504,37.7 L508,36.5 L512,37.4 L516,40.0 L520,42.7 L524,44.6 L528,45.5 L532,45.8 L536,45.8 L540,45.2 L544,43.5 L548,40.3 L552,36.6 L556,35.0 L560,36.8 L564,40.5 L568,43.6 L572,45.3 L576,45.8 L580,45.6 L584,42.8 L588,32.6 L592,15.7 L596,9.3 L600,22.1 L604,37.6 L608,44.4 L612,45.8 L616,46.0 L620,46.0 L624,45.8 L628,44.8 L632,42.2 L636,38.1 L640,35.3 L644,36.7 L648,40.7 L652,44.0 L656,45.5 L660,45.9 L664,46.0 L668,45.8 L672,44.9 L676,42.4 L680,37.7 L684,32.4 L688,30.3 L692,33.3 L696,38.7 L700,42.7 L704,43.9 L708,42.3 L712,39.0 L716,36.4 L720,36.6 L724,39.5 L728,42.8 L732,44.9 L736,45.7 L740,45.9 L744,46.0 L748,45.8 L752,45.0 L756,42.1 L760,35.0 L764,23.2 L768,11.5 L772,7.9 L776,15.2 L780,27.8 L784,38.1 L788,43.5 L792,45.3 L796,44.1 L800,35.7 L804,22.0 L808,22.2 L812,36.0 L816,44.2 L820,45.9 L824,46.0 L828,46.0 L832,46.0 L836,46.0 L840,45.8 L844,43.5 L848,33.4 L852,20.3 L856,24.5 L860,38.5 L864,44.9 L868,45.9 L872,46.0 L876,46.0 L880,46.0 L884,46.0 L888,45.9 L892,45.6 L896,44.4 L900,41.3 L904,36.3 L908,31.8 L912,31.3 L916,35.3 L920,40.4 L924,43.7 L928,44.3 L932,41.9 L936,37.4 L940,33.9 L944,35.0 L948,39.5 L952,43.5 L956,45.4 L960,45.9 L964,46.0 L968,46.0 L972,46.0 L976,45.8 L980,44.9 L984,41.9 L988,35.5 L992,26.8 L996,20.8 L1000,21.9 L1004,27.3 L1008,30.0 L1012,26.7 L1016,21.4 L1020,20.3 L1024,25.6 L1028,33.9 L1032,40.6 L1036,44.2 L1040,45.6 L1044,45.9 L1048,46.0 L1052,45.9 L1056,45.5 L1060,44.3 L1064,41.6 L1068,37.7 L1072,34.9 L1076,35.5 L1080,38.9 L1084,42.6 L1088,44.8 L1092,45.7 L1096,46.0 L1100,46.0 L1104,46.0 L1108,45.9 L1112,44.8 L1116,40.2 L1120,33.2 L1124,33.4 L1128,40.4 L1132,44.9 L1136,45.9 L1140,46.0 L1144,45.8 L1148,44.9 L1152,41.8 L1156,34.7 L1160,24.1 L1164,16.1 L1168,17.0 L1172,26.0 L1176,36.1 L1180,41.8 L1184,41.6 L1188,35.6 L1192,25.7 L1196,18.6 L1200,20.7 L1204,30.1 L1208,39.1 L1212,43.9 L1216,45.4 L1220,45.1 L1224,43.1 L1228,38.7 L1232,31.8 L1236,24.6 L1240,21.0 L1244,23.5 L1248,30.3 L1252,37.5 L1256,42.4 L1260,44.7 L1264,45.0 L1268,43.9 L1272,40.9 L1276,35.7 L1280,29.4 L1284,24.4 L1288,23.3 L1292,26.8 L1296,32.9 L1300,38.8 L1304,42.8 L1308,44.9 L1312,45.7 L1316,45.9 L1320,45.9 L1324,45.1 L1328,41.7 L1332,33.9 L1336,26.8 L1340,28.9 L1344,36.9 L1348,41.3 L1352,40.1 L1356,36.3 L1360,33.0 L1364,32.4 L1368,35.1 L1372,39.2 L1376,42.7 L1380,44.8 L1384,45.6 L1388,45.9 L1392,46.0 L1396,46.0 L1400,46.0 L1400,46 Z" fill="rgba(15,155,131,.22)" stroke="#e3ad12" stroke-width="1.5" vector-effect="non-scaling-stroke"/></svg><h1><img src="/logo.png" alt="fastdia" onerror="this.replaceWith('fastdia')"></h1><div class="tag"><b>Fast library-free DIA proteomics search</b><span>everything runs on this computer</span></div>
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
  nav.append(el('h3', {textContent: 'Results'}), el('a', {textContent: 'Plots and statistics', onclick: plotsPage, id: 'nav-plots'}));
  const all = el('details'); all.append(el('summary', {textContent: 'All commands'}));
  for (const id of Object.keys(SPEC.forms).sort()) {
    const f = SPEC.forms[id]; if (f.subforms) continue;
    all.append(el('a', {textContent: f.title, onclick: () => show({form: id}), id: 'nav-' + id.replace(/[^a-z0-9]/gi, '_')}));
  }
  nav.append(all);
  if (Object.keys(SPEC.errors).length) nav.append(el('p', {className: 'small', textContent: 'Not available: ' + Object.keys(SPEC.errors).join(', ')}));
  nav.append(el('a', {textContent: 'About and licenses', onclick: aboutPage, id: 'nav-about', style: 'margin-top:18px'}));
  nav.append(el('div', {className: 'foot', textContent: 'Free software under the MIT license, provided "as is": use it at your own risk.'}),
             el('div', {className: 'foot', textContent: 'fastdia keeps running while this page is open, and stops by itself a few minutes after you close it.'}),
             el('button', {className: 'quit', textContent: '⏻ Quit fastdia', onclick: quit}));
  setInterval(() => api('/api/ping').catch(() => {}), 20000);
  show({guided: SPEC.guided[0]});
}

async function aboutPage() {
  document.querySelectorAll('nav a').forEach(a => a.classList.remove('on')); $('#nav-about').classList.add('on');
  const r = await api('/api/about'), m = $('#main'); m.innerHTML = '';
  const card = el('div', {className: 'card'});
  m.append(el('h2', {textContent: 'About fastdia'}), el('p', {className: 'desc', textContent: 'Fast library-free DIA proteomics search. Free and open source, by DeMarcoLab.'}), card);
  const mit = 'fastdia is used under the MIT license. It is provided "as is", without warranty of any kind, and you use it at your own risk: the authors are not responsible for how it is used or for any damage or loss that results from using it.';
  card.append(el('p', {}, el('b', {textContent: r.version})), el('p', {textContent: mit}),
    el('p', {textContent: 'Thermo .raw files: ' + (r.raw_reader ? 'read directly.' : 'this copy has no reader (fastdia-raw).')}),
    ...r.notices.map(t => el('p', {className: 'small', textContent: t})),
    el('p', {className: 'small', textContent: 'fastdia is not provided or endorsed by Thermo Fisher Scientific.'}));
  if (r.terms) { const d = el('details', {className: 'more'}); d.append(el('summary', {textContent: 'License and third-party terms'}), el('pre', {className: 'log', textContent: r.terms})); m.append(d); }
}

async function quit() {
  if (!confirm('Stop fastdia? Any run that is still going is stopped too.')) return;
  try { await api('/api/quit', {}); } catch (e) {}
  document.body.innerHTML = '<div style="max-width:520px;margin:15vh auto;text-align:center;font:16px system-ui">' +
    '<img src="/logo.png" style="height:110px" onerror="this.remove()"><h2>fastdia has stopped</h2>' +
    '<p>You can close this tab. Click the fastdia icon to start it again.</p></div>';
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
  // The .raw choices (f.gui) follow the runs they belong to.
  const runAt = g && g.basic ? Math.max(...['run', 'runs', 'diann-run'].map(n => g.basic.indexOf(n))) : -1;
  const place = f => f.gui ? runAt + .5 : g.basic.indexOf(f.name);
  const basic = g && g.basic ? fields.filter(f => f.gui ? runAt >= 0 : g.basic.includes(f.name)).sort((a, b) => place(a) - place(b)) : fields.filter(f => f.required || !g);
  const rest = fields.filter(f => !basic.includes(f));
  basic.forEach(f => card.append(input(f)));
  if (rest.length) {
    const d = el('details', {className: 'more'}); d.append(el('summary', {textContent: `More options (${rest.length})`}));
    rest.forEach(f => d.append(input(f))); card.append(d);
  }
  const prev = el('div', {className: 'cmd', id: 'preview'});
  const run = el('button', {className: 'primary', textContent: '▶ Run', onclick: start});
  const reset = el('button', {textContent: 'Reset form', onclick: () => { store.set('v:' + key, null); show(sel); }});
  // The command is hidden by default; the choice is remembered. Errors in the form are shown either way.
  const cmdLabel = () => (store.get('showcmd') ? '▾ Hide the command' : '▸ Show the command that will run');
  const tog = el('button', {className: 'linkbtn', id: 'cmdtoggle', textContent: cmdLabel(),
                            title: 'The command line you can copy into a terminal',
                            onclick: () => { store.set('showcmd', !store.get('showcmd')); tog.textContent = cmdLabel(); cmdVisibility(); }});
  m.append(el('div', {className: 'actions'}, run, reset, tog), prev);
  window.reloadConfig = null;
  if (g && g.id === 'train') m.append(configEditor());
  m.append(el('div', {id: 'job'}));
  preview();
  if (JOB && JOB.form === formId) poll(JOB.id);
}

function field(f, control, label) {
  const lab = el('label', {textContent: label || nice(f.name)});
  if (f.required) lab.append(el('span', {className: 'req', textContent: ' *'}));
  const d = el('div', {className: 'field', id: 'field-' + f.name}, lab, control);
  let h = f.help || '';
  if (['run', 'diann-run', 'runs'].includes(f.name)) h = 'Files, folders (every .mzML and .raw inside) or wildcards such as data/*.mzML, one per line.'; if (f.default !== null && f.default !== undefined && f.kind !== 'flag' && !/default/i.test(h)) h += (h ? ' ' : '') + `(default: ${f.default})`;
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
    s.value = v === undefined || v === null ? '' : String(v); s.dataset.default = f.default ?? '';
    s.onchange = () => set(s.value); c = s;
  } else if (f.kind === 'mods' && SPEC.mods && SPEC.mods.length) {
    c = modPicker(f, v, set);
  } else if (f.kind === 'paths' || f.kind === 'list') {
    const t = el('textarea', {value: v || '', placeholder: 'one per line'}); t.oninput = () => set(t.value);
    c = el('div', {}, t);
    const add = p => { t.value = (t.value.trim() ? t.value.trim() + '\n' : '') + p.join('\n'); set(t.value); };
    if (f.kind === 'paths') c.append(el('div', {className: 'row'}, el('button', {textContent: 'Add files…', onclick: () => browse(true, add)}), el('button', {textContent: 'Add folder…', onclick: () => browse('folder', add)})));
  } else {
    const t = el('input', {type: 'text', value: v ?? '', placeholder: f.default != null ? String(f.default) : ''});
    t.oninput = () => set(t.value); c = t;
    if (f.kind === 'path') c = el('div', {className: 'row'}, t, el('button', {textContent: 'Browse…', onclick: () => browse(false, p => { t.value = p[0]; set(t.value); })}));
  }
  return field(f, c);
}

// Modifications: a drop-down list with tick boxes (common ones first, all of UniMod on request, a search box).
// The value is the ticked names, comma-separated, as fastdia takes them; "none" when nothing is ticked.
function splitMods(text) {
  const out = []; let cur = '', depth = 0;
  for (const ch of text || '') {
    if (ch === '(') depth++; if (ch === ')') depth--;
    if ((ch === ',' || ch === ';') && depth === 0) { out.push(cur.trim()); cur = ''; } else cur += ch;
  }
  out.push(cur.trim());
  return out.filter(x => x && x.toLowerCase() !== 'none');
}
function modPicker(f, v, set) {
  const chosen = new Set(splitMods(v === undefined || v === null || v === '' ? f.default : v));
  const box = el('div', {className: 'mods'});
  const head = el('button', {type: 'button', className: 'mods-head'});
  const panel = el('div', {className: 'mods-panel'});
  const search = el('input', {type: 'text', placeholder: 'Search modifications (name, residue, N-term, ...)'});
  const all = el('input', {type: 'checkbox'});
  const list = el('div', {className: 'mods-list'});
  const showHead = () => {
    head.textContent = '';
    if (!chosen.size) head.append(el('span', {className: 'small', textContent: 'none'}));
    for (const m of chosen) head.append(el('span', {className: 'chip', textContent: m}));
    head.append(el('span', {className: 'caret', textContent: '▾'}));
  };
  const commit = () => { showHead(); set(chosen.size ? [...chosen].join(', ') : 'none'); };
  const render = () => {
    list.textContent = '';
    const q = search.value.trim().toLowerCase();
    let rows = SPEC.mods.filter(([lab, common]) => (all.checked || common || chosen.has(lab) || q) && (!q || lab.toLowerCase().includes(q)));
    const more = rows.length > 400; if (more) rows = rows.slice(0, 400);
    for (const [lab, common] of rows) {
      const cb = el('input', {type: 'checkbox', checked: chosen.has(lab)});
      cb.onchange = () => { if (cb.checked) chosen.add(lab); else chosen.delete(lab); commit(); };
      list.append(el('label', {className: 'mods-row' + (common ? '' : ' rare')}, cb, el('span', {textContent: lab})));
    }
    if (more) list.append(el('div', {className: 'small', textContent: 'More matches: type to narrow the list.'}));
    if (!rows.length) list.append(el('div', {className: 'small', textContent: 'No modification matches.'}));
  };
  search.oninput = render; all.onchange = render;
  head.onclick = () => { panel.classList.toggle('open'); if (panel.classList.contains('open')) { render(); search.focus(); } };
  panel.append(search, el('label', {className: 'small mods-all'}, all, el('span', {textContent: ` Show all ${SPEC.mods.length.toLocaleString()} UniMod modifications`})), list,
               el('div', {className: 'row'}, el('button', {type: 'button', textContent: 'Clear', onclick: () => { chosen.clear(); commit(); render(); }}),
                  el('button', {type: 'button', textContent: 'Default', onclick: () => { chosen.clear(); splitMods(f.default).forEach(m => chosen.add(m)); commit(); render(); }}),
                  el('button', {type: 'button', className: 'primary', textContent: 'Done', onclick: () => panel.classList.remove('open')})));
  box.append(head, panel);
  showHead();
  return box;
}

let PT = null;
function cmdVisibility() {
  const p = $('#preview'); if (!p) return;
  p.style.display = (store.get('showcmd') || p.classList.contains('err')) ? '' : 'none';
}
function preview() {
  clearTimeout(PT);
  PT = setTimeout(async () => {
    const p = $('#preview'); if (!p) return;
    try { const r = await api('/api/preview', {form: CUR.formId, values: CUR.values, sub: CUR.sub});
          p.className = 'cmd'; p.textContent = r.steps.map(st => st.map(a => /[\s"']/.test(a) ? JSON.stringify(a) : a).join(' ')).join('\n'); }
    catch (e) { p.className = 'cmd err'; p.textContent = e.message; }
    cmdVisibility();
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
  const fill = el('i'), what = el('span', {className: 'small'}), prog = el('div', {className: 'prog', hidden: true}, el('div', {className: 'bar'}, fill), what);
  const log = el('pre', {className: 'log'}); const qc = el('div'); const res = el('div');
  box.append(el('div', {className: 'card'}, el('div', {className: 'actions'}, el('b', {textContent: 'Job ' + id}), badge, time, stop), prog, inp, log, qc), res);
  let n = 0;
  const tick = async () => {
    let r; try { r = await api(`/api/job?id=${id}&from=${n}`); } catch (e) { return; }
    if (r.lines.length) { const atEnd = log.scrollTop + log.clientHeight >= log.scrollHeight - 20; log.textContent += r.lines.join('\n') + '\n'; n = r.n; if (atEnd) log.scrollTop = log.scrollHeight; }
    badge.textContent = r.status + (r.code !== null && r.status === 'failed' ? ` (exit ${r.code})` : ''); badge.className = 'badge b-' + r.status;
    time.textContent = (((r.end || r.now) - r.start)).toFixed(1) + ' s';
    const p = r.status === 'running' ? r.progress : null; prog.hidden = !p;
    if (p) { const age = r.now - p.at; prog.classList.toggle('unknown', p.percent === null); fill.style.width = p.percent === null ? '' : p.percent + '%';
      what.textContent = (p.percent === null ? '' : p.percent.toFixed(1) + '% · ') + p.text + (age > 60 ? ` (this step's last update was ${Math.round(age / 60)} min ago)` : ''); }
    if (r.status !== 'running' && r.status !== 'stopping') { clearInterval(POLL); stop.remove(); inp.remove(); showQc(qc, r.qc); showOutputs(res, r.outputs || []); if (window.reloadConfig && $('#job') === box) window.reloadConfig(); }
  };
  tick(); POLL = setInterval(tick, 700);
}

function showOutputs(box, outs) {
  const files = outs.filter(p => !/\.json$/i.test(p)); const show = files.length ? files : outs.slice(0, 1);
  if (!show.length) return;
  const pick = el('div', {className: 'actions'}, el('b', {textContent: 'Plots of'}));
  const area = el('div'); box.append(pick, area);
  show.forEach((p, i) => pick.append(el('button', {textContent: p.split(/[\\/]/).pop(), onclick: () => renderPlots(area, p)})));
  renderPlots(area, show[0]);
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
  const name = () => CUR.values.config || ((CUR.values.workdir || 'qc_model').replace(/[\\/]+$/, '') + '/qc_train.json');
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
  $('#mTitle').textContent = multi === 'folder' ? 'Open the folder, then press Choose' : multi ? 'Choose files (click several)' : 'Choose a file or folder';
  $('#mOk').textContent = multi === 'folder' ? 'Choose this folder' : 'Choose';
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
  if (M.multi === 'folder') { $('#modal').style.display = 'none'; M.done([M.sel.size ? join(M.dir.path, [...M.sel][0]) : M.dir.path]); return; }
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
// ---------- charts (SVG, drawn here from the data the server sends) ----------
const COLORS = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647'];
const WARN = '#fbb315', INK = '#191919', INK2 = '#666666', GRID = '#e7e7e7', AXIS = '#c2c2c2';
const SEQ = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e'];
const NS = 'http://www.w3.org/2000/svg';
const S = (tag, a = {}, text) => { const e = document.createElementNS(NS, tag); for (const k in a) e.setAttribute(k, a[k]); if (text !== undefined) e.textContent = text; return e; };
const fmt = v => v === null || v === undefined || Number.isNaN(v) ? '' : Math.abs(v) >= 1000 ? Math.round(v).toLocaleString() : Math.abs(v) >= 100 ? v.toFixed(0) : Math.abs(v) >= 1 ? (+v.toFixed(2)).toString() : (+v.toPrecision(2)).toString();
function ticks(lo, hi, n = 5) {
  if (!(hi > lo)) hi = lo + 1;
  const raw = (hi - lo) / n, mag = 10 ** Math.floor(Math.log10(raw)), e = raw / mag;
  const step = (e >= 7.5 ? 10 : e >= 3.5 ? 5 : e >= 1.5 ? 2 : 1) * mag, out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(+v.toFixed(10));
  return out;
}
const TIP = el('div', {id: 'tip'}); document.body.append(TIP);
function tip(evt, html) { if (!html) { TIP.style.display = 'none'; return; } TIP.innerHTML = ''; html.split('\n').forEach((l, i) => TIP.append(i ? el('div', {textContent: l}) : el('b', {textContent: l}))); TIP.style.display = 'block'; TIP.style.left = (evt.clientX + 14) + 'px'; TIP.style.top = (evt.clientY + 12) + 'px'; }
const short = (s, n = 16) => { s = String(s); return s.length > n ? s.slice(0, n - 1) + '…' : s; };

function frame(p, xs, ys, opt = {}) {
  const W = 480, H = 300, cats = opt.cats, rot = cats && (cats.length > 6 || cats.some(c => String(c).length > 6));
  const M = {l: 62, r: 16, t: 14, b: rot ? 92 : 46};
  const svg = S('svg', {viewBox: `0 0 ${W} ${H}`, width: W, height: H, 'font-family': 'system-ui, -apple-system, Segoe UI, Roboto, sans-serif', 'font-size': 11});
  svg.append(S('rect', {x: 0, y: 0, width: W, height: H, fill: '#ffffff'}));
  const iw = W - M.l - M.r, ih = H - M.t - M.b;
  let [y0, y1] = ys; const yt = ticks(y0, y1); y0 = Math.min(y0, yt[0]); y1 = Math.max(y1, yt[yt.length - 1]);
  const sy = v => M.t + ih - (v - y0) / (y1 - y0 || 1) * ih;
  for (const t of yt) { svg.append(S('line', {x1: M.l, x2: M.l + iw, y1: sy(t), y2: sy(t), stroke: GRID})); svg.append(S('text', {x: M.l - 6, y: sy(t) + 4, 'text-anchor': 'end', fill: INK2}, fmt(t))); }
  let sx, band = 0;
  if (cats) {
    band = iw / cats.length; sx = i => M.l + band * (i + 0.5);
    const every = Math.ceil(cats.length / 30);
    cats.forEach((c, i) => { if (i % every) return; const t = S('text', rot ? {transform: `translate(${sx(i)},${M.t + ih + 10}) rotate(-40)`, 'text-anchor': 'end', fill: INK2} : {x: sx(i), y: M.t + ih + 16, 'text-anchor': 'middle', fill: INK2}, short(c)); svg.append(t); });
  } else {
    let [x0, x1] = xs; const xt = ticks(x0, x1); x0 = Math.min(x0, xt[0]); x1 = Math.max(x1, xt[xt.length - 1]);
    sx = v => M.l + (v - x0) / (x1 - x0 || 1) * iw; sx.lo = x0; sx.hi = x1;
    for (const t of xt) svg.append(S('text', {x: sx(t), y: M.t + ih + 16, 'text-anchor': 'middle', fill: INK2}, fmt(t)));
  }
  svg.append(S('line', {x1: M.l, x2: M.l + iw, y1: sy(Math.max(y0, Math.min(0, y1))), y2: sy(Math.max(y0, Math.min(0, y1))), stroke: AXIS}));
  svg.append(S('text', {x: M.l + iw / 2, y: H - 6, 'text-anchor': 'middle', fill: INK2}, p.x || ''));
  svg.append(S('text', {transform: `translate(14,${M.t + ih / 2}) rotate(-90)`, 'text-anchor': 'middle', fill: INK2}, p.y || ''));
  return {svg, sx, sy, band, M, iw, ih, y0, y1};
}
function barPath(x, w, yTop, yBase, r = 4) {
  const up = yTop < yBase, h = Math.abs(yBase - yTop); r = Math.min(r, w / 2, h);
  if (h < 0.5) return '';
  if (up) return `M${x},${yBase}V${yTop + r}Q${x},${yTop} ${x + r},${yTop}H${x + w - r}Q${x + w},${yTop} ${x + w},${yTop + r}V${yBase}Z`;
  return `M${x},${yBase}V${yTop - r}Q${x},${yTop} ${x + r},${yTop}H${x + w - r}Q${x + w},${yTop} ${x + w},${yTop - r}V${yBase}Z`;
}
function legend(names, colors) {
  const d = el('div', {className: 'legend'});
  names.forEach((n, i) => d.append(el('span', {}, el('i', {style: `background:${colors[i]}`}), document.createTextNode(n))));
  return d;
}
function hoverLayer(f, onMove) {
  const r = S('rect', {x: f.M.l, y: f.M.t, width: f.iw, height: f.ih, fill: 'transparent'});
  r.addEventListener('mousemove', e => { const b = f.svg.getBoundingClientRect(), k = 480 / b.width; onMove(e, (e.clientX - b.left) * k, (e.clientY - b.top) * k); });
  r.addEventListener('mouseleave', e => { tip(e, null); onMove(null); });
  f.svg.append(r); return r;
}

function drawChart(p) {
  let f, leg = null;
  if (p.kind === 'bars' || p.kind === 'zbars') {
    const cats = p.data.map(d => d[0]), vals = p.data.map(d => d[1]);
    const lim = p.limit || 0;
    f = frame(p, null, [Math.min(0, ...vals, -lim), Math.max(0, ...vals, lim, 1e-9)], {cats});
    const w = Math.max(2, Math.min(40, f.band * 0.72));
    if (lim) for (const z of [-lim, lim]) f.svg.append(S('line', {x1: f.M.l, x2: f.M.l + f.iw, y1: f.sy(z), y2: f.sy(z), stroke: INK2, 'stroke-dasharray': '4 3'}));
    p.data.forEach(([c, v], i) => {
      const out = lim && Math.abs(v) > lim;
      const path = S('path', {d: barPath(f.sx(i) - w / 2, w, f.sy(v), f.sy(0)), fill: out ? WARN : COLORS[0]});
      const hit = S('rect', {x: f.sx(i) - f.band / 2, y: f.M.t, width: f.band, height: f.ih, fill: 'transparent'});
      hit.addEventListener('mousemove', e => tip(e, `${c}\n${p.y}: ${fmt(v)}${out ? '  ⚠ unusual' : ''}`)); hit.addEventListener('mouseleave', e => tip(e, null));
      f.svg.append(path); if (out) f.svg.append(S('text', {x: f.sx(i), y: f.sy(v) + (v > 0 ? -4 : 12), 'text-anchor': 'middle', fill: INK, 'font-size': 11}, '⚠'));
      f.svg.append(hit);
    });
    if (p.data.length <= 12 && !lim) p.data.forEach(([c, v], i) => f.svg.insertBefore(S('text', {x: f.sx(i), y: f.sy(v) - 4, 'text-anchor': 'middle', fill: INK, 'font-size': 10}, fmt(v)), f.svg.lastChild));
  } else if (p.kind === 'stacked') {
    const cats = p.data.map(d => d[0]), tot = p.data.map(d => d.slice(1).reduce((a, b) => a + b, 0));
    f = frame(p, null, [0, Math.max(...tot, 1)], {cats});
    const w = Math.max(2, Math.min(44, f.band * 0.72));
    p.data.forEach((d, i) => {
      let acc = 0; d.slice(1).forEach((v, k) => {
        const top = f.sy(acc + v), base = f.sy(acc) - (acc ? 2 : 0); acc += v;
        if (base - top > 0.5) f.svg.append(S(k === d.length - 2 ? 'path' : 'rect', k === d.length - 2 ? {d: barPath(f.sx(i) - w / 2, w, top, base), fill: COLORS[k]} : {x: f.sx(i) - w / 2, y: top, width: w, height: base - top, fill: COLORS[k]}));
      });
      const hit = S('rect', {x: f.sx(i) - f.band / 2, y: f.M.t, width: f.band, height: f.ih, fill: 'transparent'});
      hit.addEventListener('mousemove', e => tip(e, `${d[0]}\n` + p.categories.map((c, k) => `${c}: ${fmt(d[k + 1])}`).join('\n'))); hit.addEventListener('mouseleave', e => tip(e, null));
      f.svg.append(hit);
    });
    leg = legend(p.categories, COLORS);
  } else if (p.kind === 'lines' || p.kind === 'trend') {
    const all = p.series.flatMap(s => s.points);
    const xs = all.map(q => q[0]), ys = all.map(q => q[1]);
    let ylo = p.kind === 'trend' ? Math.min(...ys) : 0, yhi = Math.max(...ys, 1e-9);
    if (p.band) { ylo = Math.min(ylo, p.band[0]); yhi = Math.max(yhi, p.band[2]); }
    if (p.kind === 'trend') { const pad = (yhi - ylo) * 0.08 || Math.abs(yhi) * 0.05 || 1; ylo -= pad; yhi += pad; }
    if (p.diagonal) { yhi = Math.max(yhi, Math.max(...xs)); }
    f = frame(p, [Math.min(...xs), Math.max(...xs, Math.min(...xs) + 1e-9)], [ylo, yhi]);
    if (p.band) {
      f.svg.append(S('rect', {x: f.M.l, width: f.iw, y: f.sy(p.band[2]), height: Math.max(0, f.sy(p.band[0]) - f.sy(p.band[2])), fill: '#cce3fd', 'fill-opacity': 0.45}));
      f.svg.append(S('line', {x1: f.M.l, x2: f.M.l + f.iw, y1: f.sy(p.band[1]), y2: f.sy(p.band[1]), stroke: '#84b9f3', 'stroke-dasharray': '4 3'}));
    }
    if (p.diagonal) f.svg.append(S('line', {x1: f.sx(f.sx.lo), y1: f.sy(f.sx.lo), x2: f.sx(f.sx.hi), y2: f.sy(Math.min(f.sx.hi, f.y1)), stroke: INK2, 'stroke-dasharray': '4 3'}));
    p.series.forEach((s, k) => {
      if (!s.points.length) return;
      f.svg.append(S('path', {d: 'M' + s.points.map(q => `${f.sx(q[0]).toFixed(1)},${f.sy(q[1]).toFixed(1)}`).join('L'), fill: 'none', stroke: COLORS[k], 'stroke-width': 2, 'stroke-linejoin': 'round'}));
      if (p.kind === 'trend') s.points.forEach(q => { const out = p.band && (q[1] < p.band[0] || q[1] > p.band[2]); f.svg.append(S('circle', {cx: f.sx(q[0]), cy: f.sy(q[1]), r: 4, fill: out ? WARN : COLORS[k], stroke: '#fff', 'stroke-width': 2})); });
    });
    const cross = S('line', {y1: f.M.t, y2: f.M.t + f.ih, stroke: AXIS, visibility: 'hidden'}); f.svg.append(cross);
    hoverLayer(f, (e, mx) => {
      if (!e) { cross.setAttribute('visibility', 'hidden'); return; }
      let best = null;
      for (const q of p.series[0].points) if (!best || Math.abs(f.sx(q[0]) - mx) < Math.abs(f.sx(best[0]) - mx)) best = q;
      if (!best) return;
      cross.setAttribute('x1', f.sx(best[0])); cross.setAttribute('x2', f.sx(best[0])); cross.setAttribute('visibility', 'visible');
      const head = p.kind === 'trend' && p.labels ? p.labels[best[0]] : `${p.x}: ${fmt(best[0])}`;
      tip(e, head + '\n' + p.series.map(s => { const q = s.points.find(q => q[0] === best[0]); return `${p.series.length > 1 ? s.name : p.y}: ${q ? fmt(q[1]) : '–'}`; }).join('\n') + (p.band && p.kind === 'trend' ? `\nusual: ${fmt(p.band[0])} – ${fmt(p.band[2])}` : ''));
    });
    if (p.series.length > 1) leg = legend(p.series.map(s => s.name), COLORS);
  } else if (p.kind === 'scatter') {
    const all = p.series.flatMap(s => s.points); const xs = all.map(q => q[0]), ys = all.map(q => q[1]);
    let x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
    if (p.diagonal) { x0 = y0 = Math.min(x0, y0); x1 = y1 = Math.max(x1, y1); }
    f = frame(p, [x0, x1], [y0, y1]);
    if (p.diagonal) f.svg.append(S('line', {x1: f.sx(x0), y1: f.sy(x0), x2: f.sx(x1), y2: f.sy(x1), stroke: INK2, 'stroke-dasharray': '4 3'}));
    p.series.forEach((s, k) => s.points.forEach(q => f.svg.append(S('circle', {cx: f.sx(q[0]).toFixed(1), cy: f.sy(q[1]).toFixed(1), r: 2.2, fill: COLORS[k], 'fill-opacity': 0.45}))));
    const ring = S('circle', {r: 5, fill: 'none', stroke: INK, 'stroke-width': 1.5, visibility: 'hidden'}); f.svg.append(ring);
    hoverLayer(f, (e, mx, my) => {
      if (!e) { ring.setAttribute('visibility', 'hidden'); return; }
      let best = null, bd = 1e9, bs = '';
      p.series.forEach(s => s.points.forEach(q => { const d = (f.sx(q[0]) - mx) ** 2 + (f.sy(q[1]) - my) ** 2; if (d < bd) { bd = d; best = q; bs = s.name; } }));
      if (!best || bd > 400) { ring.setAttribute('visibility', 'hidden'); tip(e, null); return; }
      ring.setAttribute('cx', f.sx(best[0])); ring.setAttribute('cy', f.sy(best[1])); ring.setAttribute('visibility', 'visible');
      tip(e, `${bs}\n${p.x}: ${fmt(best[0])}\n${p.y}: ${fmt(best[1])}`);
    });
    if (p.series.length > 1) leg = legend(p.series.map(s => s.name), COLORS);
  } else if (p.kind === 'heatmap') {
    const n = p.labels.length, W = 480, H = 300, M = {l: 110, t: 22, r: 10, b: 6}, cell = Math.min((W - M.l - M.r) / n, (H - M.t - M.b) / n);
    const svg = S('svg', {viewBox: `0 0 ${W} ${H}`, width: W, height: H, 'font-family': 'system-ui, sans-serif', 'font-size': 10});
    svg.append(S('rect', {x: 0, y: 0, width: W, height: H, fill: '#ffffff'}));
    const vals = p.matrix.flat().filter(v => v !== null), lo = Math.min(...vals), hi = 1;
    p.labels.forEach((l, j) => svg.append(S('text', {x: M.l + cell * (j + 0.5), y: M.t - 6, 'text-anchor': 'middle', fill: INK2}, short(l, Math.max(4, Math.floor(cell / 6))))));
    p.matrix.forEach((row, i) => { svg.append(S('text', {x: M.l - 6, y: M.t + cell * (i + 0.5) + 3, 'text-anchor': 'end', fill: INK2}, short(p.labels[i], 18)));
      row.forEach((v, j) => { const k = v === null ? -1 : Math.round((v - lo) / ((hi - lo) || 1) * (SEQ.length - 1));
        const r = S('rect', {x: M.l + cell * j + 1, y: M.t + cell * i + 1, width: cell - 2, height: cell - 2, rx: 2, fill: k < 0 ? '#efefef' : SEQ[k]});
        r.addEventListener('mousemove', e => tip(e, `${p.labels[i]} vs ${p.labels[j]}\nr = ${v === null ? '–' : v.toFixed(3)}`)); r.addEventListener('mouseleave', e => tip(e, null));
        svg.append(r); if (n <= 10 && v !== null) svg.append(S('text', {x: M.l + cell * (j + 0.5), y: M.t + cell * (i + 0.5) + 3, 'text-anchor': 'middle', fill: k >= 3 ? '#fff' : INK, 'pointer-events': 'none'}, v.toFixed(2))); }); });
    f = {svg}; leg = el('div', {className: 'small', textContent: `light = r ${lo.toFixed(2)}, dark = r 1.00`});
  }
  return {svg: f.svg, legend: leg};
}
function tableOf(p) {
  if (p.kind === 'bars' || p.kind === 'zbars') return [[p.x, p.y], ...p.data];
  if (p.kind === 'stacked') return [[p.x, ...p.categories], ...p.data];
  if (p.kind === 'heatmap') return [['', ...p.labels], ...p.matrix.map((r, i) => [p.labels[i], ...r])];
  const rows = [['series', p.x, p.y]];
  p.series.forEach(s => s.points.forEach(q => rows.push([s.name, p.kind === 'trend' && p.labels ? p.labels[q[0]] : q[0], q[1]])));
  return rows;
}
function download(name, blob) { const a = el('a', {href: URL.createObjectURL(blob), download: name}); document.body.append(a); a.click(); a.remove(); }
const tsv = rows => rows.map(r => r.map(v => v === null || v === undefined ? '' : String(v)).join('\t')).join('\n') + '\n';
function chartCard(p) {
  const card = el('div', {className: 'chart'});
  card.append(el('div', {className: 'ctitle', textContent: p.title}));
  if (p.note) card.append(el('div', {className: 'small', textContent: p.note}));
  let c; try { c = drawChart(p); } catch (e) { card.append(el('p', {className: 'err', textContent: 'cannot draw: ' + e.message})); return card; }
  if (c.legend) card.append(c.legend);
  card.append(c.svg);
  const rows = tableOf(p), tbl = el('div', {className: 'tview'});
  const fname = (p.id || 'plot').replace(/[^a-z0-9_-]/gi, '_');
  const bar = el('div', {className: 'cbtn'},
    el('button', {textContent: 'Data', onclick: () => { if (tbl.firstChild) { tbl.innerHTML = ''; return; } tbl.append(htmlTable(rows.slice(0, 301))); if (rows.length > 301) tbl.append(el('div', {className: 'small', textContent: `first 300 of ${rows.length - 1} rows; TSV has all`})); }}),
    el('button', {textContent: 'TSV', onclick: () => download(fname + '.tsv', new Blob([tsv(rows)], {type: 'text/tab-separated-values'}))}),
    el('button', {textContent: 'SVG', onclick: () => download(fname + '.svg', new Blob([new XMLSerializer().serializeToString(c.svg)], {type: 'image/svg+xml'}))}),
    el('button', {textContent: 'PNG', onclick: () => { const img = new Image(), s = new XMLSerializer().serializeToString(c.svg); img.onload = () => { const cv = el('canvas', {width: 960, height: 600}); const g = cv.getContext('2d'); g.drawImage(img, 0, 0, 960, 600); cv.toBlob(b => download(fname + '.png', b)); }; img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(s); }}));
  card.append(bar, tbl);
  return card;
}
function htmlTable(rows) {
  const t = el('table', {className: 'data'}); rows.forEach((r, i) => { const tr = el('tr'); r.forEach(v => tr.append(el(i ? 'td' : 'th', {textContent: typeof v === 'number' ? fmt(v) : (v ?? '')}))); t.append(tr); });
  return t;
}
async function renderPlots(box, path, opts = {}) {
  box.innerHTML = ''; box.append(el('p', {className: 'small', textContent: 'Reading ' + path + ' …'}));
  let r;
  try { r = await api('/api/plots?' + new URLSearchParams({path, run: opts.run || '', fdr: opts.fdr || '', ratio: opts.ratio || ''})); }
  catch (e) { box.innerHTML = ''; box.append(el('p', {className: 'err', textContent: e.message})); return; }
  box.innerHTML = '';
  const head = el('div', {className: 'actions'}, el('b', {textContent: {report: 'Results', comparison: 'fastdia vs DIA-NN', qc: 'QC report', 'qc history': 'QC history'}[r.kind] || r.kind}), el('span', {className: 'small', textContent: r.path}));
  box.append(head);
  const info = r.info || {};
  if (Array.isArray(info.runs) && info.runs.length > 1) {
    const s = el('select', {style: 'width:auto'}); s.append(el('option', {value: '', textContent: `All ${info.runs.length} runs`}));
    info.runs.forEach(x => s.append(el('option', {value: x, textContent: 'Run: ' + x, selected: x === info.run})));
    s.value = info.run || '';
    s.onchange = () => renderPlots(box, path, Object.assign({}, opts, {run: s.value}));
    head.append(el('span', {className: 'small', textContent: 'Show'}), s);
  }
  if (r.kind === 'qc history') head.append(el('span', {className: 'small', textContent: `${info.files} QC reports` + (info.status ? ': ' + Object.entries(info.status).map(([k, v]) => `${v} ${k}`).join(', ') : '')}));
  if (info.table) {
    const c = el('div', {className: 'card'}); const rows = [info.table.columns, ...info.table.rows];
    c.append(el('div', {className: 'actions'}, el('b', {textContent: 'Statistics per run'}), el('button', {textContent: 'TSV', onclick: () => download('run_statistics.tsv', new Blob([tsv(rows)], {type: 'text/tab-separated-values'}))})));
    const w = el('div', {style: 'overflow:auto'}); w.append(htmlTable(rows)); c.append(w); box.append(c);
  }
  if (!r.plots.length) box.append(el('p', {className: 'small', textContent: 'Nothing to plot here.'}));
  let group = null, grid = null;
  for (const p of r.plots) {
    if (p.group !== group) { group = p.group; box.append(el('h3', {className: 'pgroup', textContent: group || ''})); grid = el('div', {className: 'grid'}); box.append(grid); }
    grid.append(chartCard(p));
  }
}
function plotsPage() {
  document.querySelectorAll('nav a').forEach(a => a.classList.remove('on')); $('#nav-plots').classList.add('on');
  const m = $('#main'); m.innerHTML = '';
  m.append(el('h2', {textContent: 'Plots and statistics'}), el('p', {className: 'desc', textContent: 'Open a fastdia report (.tsv), a DIA-NN comparison folder, a QC report (.qc.json) or a folder of QC reports (QC history over time). Every plot can be saved as PNG, SVG or a data table.'}));
  const v = store.get('plots') || {};
  const path = el('input', {type: 'text', value: v.path || '', placeholder: 'report.tsv'}), fdr = el('input', {type: 'text', value: v.fdr || '', placeholder: '0.01'}), ratio = el('input', {type: 'text', value: v.ratio || '', placeholder: '1'});
  const card = el('div', {className: 'card'});
  card.append(field({name: 'file', required: true, help: 'Report file, comparison folder, QC report or folder of QC reports'}, el('div', {className: 'row'}, path, el('button', {textContent: 'Browse…', onclick: () => browse(false, p => { path.value = p[0]; })})), 'File or folder'),
              field({name: 'fdr', help: 'Precursor q-value cut-off for the counts'}, fdr, 'FDR (default 0.01)'),
              field({name: 'ratio', help: 'Only for an entrapment search: entrapment copies per real protein (r)'}, ratio, 'Entrapment ratio'));
  const out = el('div');
  const go = () => { store.set('plots', {path: path.value, fdr: fdr.value, ratio: ratio.value}); renderPlots(out, path.value, {fdr: fdr.value, ratio: ratio.value}); };
  m.append(card, el('div', {className: 'actions'}, el('button', {className: 'primary', textContent: 'Show plots', onclick: go})), out);
  if (v.path) go();
}
init();
</script></body></html>
"""

if __name__ == "__main__":
    main()
