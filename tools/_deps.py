"""Clear error messages for optional third-party libraries.

The helper scripts only use the standard library, except where noted. When a
library is missing, say which one, why it is needed and how to get it (the
conda environment in environment.yml), instead of a bare ImportError.
"""
import importlib
import sys

HINT = ("Install the project environment:\n"
        "  conda env create -f environment.yml   (once, from the repository root)\n"
        "  conda activate fastdia\n"
        "or, without conda: pip install {pip}\n"
        "See docs/usage.md section 1.")

PIP_NAME = {"sklearn": "scikit-learn", "pyarrow.parquet": "pyarrow"}


APD_HINT = ("AlphaPeptDeep has its own environment (it needs numpy < 2 and pandas < 3):\n"
            "  conda env create -f environment-alphapeptdeep.yml   (once, from the repository root)\n"
            "then run this script with that environment's python, or give tools/fastdia_run.py\n"
            "--apd-python PATH. See docs/usage.md section 4.")


def require(module, purpose):
    """Import and return `module`, or exit with a message naming `purpose`."""
    try:
        return importlib.import_module(module)
    except ImportError as e:
        top = module.split(".")[0]
        if top in ("peptdeep", "alphabase", "torch"):
            sys.exit(f"error: {purpose} needs the Python library '{top}', which is not installed ({e}).\n" + APD_HINT)
        needed = {"pandas": "pandas pyarrow", "pyarrow": "pandas pyarrow"}.get(top, PIP_NAME.get(module, top))
        sys.exit(f"error: {purpose} needs the Python library '{PIP_NAME.get(module, top)}', "
                 f"which is not installed ({e}).\n" + HINT.format(pip=needed))
