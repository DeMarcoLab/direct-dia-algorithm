#!/usr/bin/env python3
"""Report what is installed for fastdia and what is missing.

    python tools/check_env.py [--fastdia build/fastdia] [--diann PATH]
    python tools/check_env.py --imports     # CI: every import is declared in environment.yml

Checks the Python libraries from environment.yml, the build tools, the
fastdia binary, DIA-NN and a Thermo .raw converter. Exit code 1 if anything
needed for the core workflow (Python libraries, fastdia) is missing.
"""
import argparse
import ast
import glob
import importlib
import importlib.util
import os
import shutil
import sys


LIBS = [("pandas", "parquet libraries and reports"), ("pyarrow", "parquet libraries and reports"),
        ("numpy", "feasibility/scout_recall.py"), ("sklearn", "feasibility/scout_recall.py")]


# import name -> conda package name in environment.yml
CONDA_NAME = {"sklearn": "scikit-learn"}
LOCAL = {"_deps", "mods", "gui", "gui_plots", "diann_library", "compare_with_diann", "entrapment", "fastdia_run", "check_env", "test_workflow",
         "alphapeptdeep_library", "diann_scout", "mzml_index", "apd_weights", "apd_check", "qc_common", "train_pipeline", "fetch_fasta", "train_qc", "convert_raw"}
# helpers that run in an optional environment of their own instead of environment.yml
OWN_ENV = {"alphapeptdeep_library.py": "environment-alphapeptdeep.yml",
           "score_predictors.py": "environment-alphapeptdeep.yml",
           "apd_check.py": "environment-alphapeptdeep.yml"}


def declared_in(path):
    """Package names listed in a conda environment file, pip entries included."""
    names = set()
    with open(path, encoding="utf-8") as f:
        for ln in f:
            ln = ln.split("#")[0].strip()
            if ln.startswith("- ") and not ln.endswith(":"):
                spec = ln[2:].strip()
                for sep in ("==", ">=", "<=", "=", "<", ">", " "):
                    spec = spec.split(sep)[0]
                names.add(spec.strip())
    return names


def check_imports(root):
    """Every third-party module imported in tools/ and feasibility/ must be listed in environment.yml."""
    main_env = declared_in(os.path.join(root, "environment.yml"))
    std = set(sys.stdlib_module_names)
    missing = []
    for path in sorted(glob.glob(os.path.join(root, "tools", "*.py")) + glob.glob(os.path.join(root, "tools", "qc", "*.py")) + glob.glob(os.path.join(root, "feasibility", "*.py"))):
        env_file = OWN_ENV.get(os.path.basename(path), "environment.yml")
        declared = main_env if env_file == "environment.yml" else declared_in(os.path.join(root, env_file))
        with open(path, encoding="utf-8") as f:
            tree = ast.parse(f.read(), path)
        for node in ast.walk(tree):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                names = [node.module]
            for n in names:
                top = n.split(".")[0]
                if top in std or top in LOCAL:
                    continue
                if CONDA_NAME.get(top, top) not in declared:
                    missing.append(f"{os.path.relpath(path, root)}:{node.lineno}: '{top}' is not in {env_file}")
    for m in missing:
        print(m)
    if not missing:
        print("all third-party imports are declared in environment.yml "
              f"(and {', '.join(sorted(set(OWN_ENV.values())))} for the helpers that use it)")
    return 1 if missing else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastdia", default=None, help="fastdia binary (default: build/fastdia, then PATH)")
    ap.add_argument("--diann", default=None, help="DIA-NN binary (default: $DIANN or PATH)")
    ap.add_argument("--imports", action="store_true", help="only check that imports are declared in environment.yml")
    a = ap.parse_args()
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if a.imports:
        return check_imports(root)
    bad = False
    env = os.environ.get("CONDA_DEFAULT_ENV")
    print(f"python      {sys.version.split()[0]}  ({sys.executable})" + (f"  conda env: {env}" if env else ""))
    for mod, why in LIBS:
        try:
            m = importlib.import_module(mod)
            print(f"ok   {mod:<10} {getattr(m, '__version__', '?')}")
        except ImportError:
            bad = True
            print(f"MISSING {mod:<7} needed for {why}")
    for tool in ("cmake", "ninja", "c++"):
        p = shutil.which(tool)
        print(f"{'ok  ' if p else 'missing'} {tool:<10} {p or '(needed only to build fastdia)'}")
    cands = [a.fastdia] if a.fastdia else [os.path.join(root, "build", "fastdia"),
                                          os.path.join(root, "build", "Release", "fastdia.exe"),
                                          shutil.which("fastdia")]
    fd = next((c for c in cands if c and os.path.isfile(c)), None)
    if not fd:
        bad = True
    print(f"{'ok  ' if fd else 'MISSING'} fastdia    {fd or 'not built yet: see docs/usage.md section 2'}")
    dn = a.diann or os.environ.get("DIANN") or shutil.which("diann") or shutil.which("diann-linux")
    print(f"{'ok  ' if dn else 'missing'} DIA-NN     {dn or '(needed once per FASTA to make the library; set $DIANN)'}")
    apd = os.environ.get("FASTDIA_APD_PYTHON")
    if not apd and importlib.util.find_spec("peptdeep") is not None:
        apd = sys.executable
    print(f"{'ok  ' if apd else 'missing'} AlphaPeptDeep {apd or '(optional step 2 predictor: environment-alphapeptdeep.yml, docs/usage.md section 4)'}")
    raw = shutil.which("ThermoRawFileParser") or shutil.which("thermorawfileparser") or shutil.which("msconvert")
    print(f"{'ok  ' if raw else 'missing'} raw->mzML  {raw or '(optional: environment-raw.yml, see docs/usage.md section 3)'}")
    print("library folder: " + (os.environ.get("FASTDIA_LIB_DIR") or os.path.join(os.path.expanduser("~"), ".fastdia", "libraries")))
    if bad:
        print("\nSomething needed is missing. From the repository root:\n"
              "  conda env create -f environment.yml && conda activate fastdia\n"
              "then build fastdia (docs/usage.md section 2).")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
