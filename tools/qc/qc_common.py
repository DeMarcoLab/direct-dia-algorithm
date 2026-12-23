"""Shared helpers for the HeLa QC model tools (docs/usage.md "HeLa QC mode").

Reads search reports from DIA-NN, Spectronaut and fastdia into one table:
    run, precursor_id (DIA-NN Precursor.Id style), q, rt (minutes), irt (NaN if absent)
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from _deps import require  # noqa: E402

# Features a QC model must not use: calibration-only signed errors, and scores fastdia derives from a first
# classification, which the QC mode does not run (src/qc_model.cpp, qc_feature_allowed).
EXCLUDED_FEATURES = {"mass_err_signed", "ms1_ppm_signed", "prot_evidence", "prot_abund_dev", "prot_graded",
                     "ratio_dev", "ratio_abs_dev", "width_dev"}

# Columns of a fastdia --dump-features file before the features start.
DUMP_META = ["row", "prec", "mz", "decoy", "entrap", "apex_rt", "lib_rt", "pred_rt", "score", "is_best", "qvalue"]

_SN_MODS = {"C[Carbamidomethyl (C)]": "C(UniMod:4)", "M[Oxidation (M)]": "M(UniMod:35)"}
# Spectronaut writes N-terminal modifications before the first residue; fastdia (like DIA-NN) writes
# "(UniMod:n)" there too (unimod_sequence in src/mods.cpp).
_SN_NTERM = {"[Acetyl (Protein N-term)]": "(UniMod:1)"}


def spectronaut_to_diann(pid):
    """'_[Acetyl (Protein N-term)]PEPC[Carbamidomethyl (C)]M[Oxidation (M)]K_.2'
    -> '(UniMod:1)PEPC(UniMod:4)M(UniMod:35)K2'; None if other mods."""
    m = re.match(r"^_?(.*?)_?\.(\d+)$", pid)
    if not m:
        return None
    seq, z = m.group(1), m.group(2)
    for k, v in _SN_MODS.items():
        seq = seq.replace(k, v)
    for k, v in _SN_NTERM.items():
        if seq.startswith(k):
            seq = v + seq[len(k):]
    # Any other modification: skip the precursor rather than label the unmodified peptide with it.
    if "[" in seq:
        return None
    # Spectronaut reports carbamidomethyl only where it was set; fastdia/DIA-NN always write it
    seq = re.sub(r"C(?!\(UniMod:4\))", "C(UniMod:4)", seq)
    return seq + z


def run_name(path):
    """File name without directories and extensions: 'a/b/HeLa_01.mzML' -> 'HeLa_01'."""
    base = os.path.basename(str(path).replace("\\", "/"))
    return base.split(".")[0]


# Every column read_report() looks at, for all report types.
REPORT_COLUMNS = {"run", "precursor_id", "q", "rt", "irt", "Run", "Precursor.Id", "Q.Value", "RT", "iRT", "Decoy", "qvalue",
                  "rt_obs", "decoy", "EG.PrecursorId", "EG.Qvalue", "EG.ApexRT", "EG.RTEmpirical", "EG.MeanApexRT",
                  "EG.iRTEmpirical", "EG.iRTPredicted", "R.FileName", "R.Label", "EG.IsDecoy",
                  "Precursor.Quantity", "FG.Quantity", "quantity"}


def read_table(path, columns=None):
    pd = require("pandas", "reading search reports")
    if str(path).endswith(".parquet"):
        require("pyarrow", "reading parquet reports")
        return pd.read_parquet(path)
    sep = "\t" if str(path).endswith((".tsv", ".txt", ".xls")) else ","
    # Spectronaut exports of many runs are several GB: read only the columns read_report() uses
    return pd.read_csv(path, sep=sep, low_memory=False, usecols=(lambda c: c in columns) if columns else None)


def read_report(path, q=0.01, quantity=False):
    """Target precursors at q <= `q` from a DIA-NN, Spectronaut or fastdia report, as a standard table; with `quantity`, also
    the precursor's intensity in that report (NaN if absent)."""
    pd = require("pandas", "reading search reports")
    np = require("numpy", "reading search reports")
    df = read_table(path, REPORT_COLUMNS)
    cols = set(df.columns)
    if {"run", "precursor_id", "q", "rt"} <= cols:  # already standard (labels split per run by train_pipeline.py)
        out = df[["run", "precursor_id", "q", "rt"] + (["irt"] if "irt" in cols else [])].copy()
        if "irt" not in cols:
            out["irt"] = np.nan
        out["run"] = out["run"].astype(str)
    elif "Precursor.Id" in cols:  # DIA-NN
        out = pd.DataFrame({
            "run": df["Run"].map(run_name) if "Run" in cols else run_name(path),
            "precursor_id": df["Precursor.Id"],
            "q": df["Q.Value"] if "Q.Value" in cols else 0.0,
            "rt": df["RT"] if "RT" in cols else np.nan,
            "irt": df["iRT"] if "iRT" in cols else np.nan,
        })
        if "Decoy" in cols:
            out = out[df["Decoy"].values == 0]
    elif "precursor_id" in cols and "qvalue" in cols:  # fastdia report
        out = pd.DataFrame({
            "run": df["run"].map(run_name) if "run" in cols else run_name(path),
            "precursor_id": df["precursor_id"],
            "q": df["qvalue"],
            "rt": df["rt_obs"] if "rt_obs" in cols else np.nan,
            "irt": np.nan,
        })
        if "decoy" in cols:
            out = out[df["decoy"].values == 0]
    elif "EG.PrecursorId" in cols:  # Spectronaut
        qcol = "EG.Qvalue" if "EG.Qvalue" in cols else None
        rtcol = next((c for c in ("EG.ApexRT", "EG.RTEmpirical", "EG.MeanApexRT") if c in cols), None)
        irtcol = next((c for c in ("EG.iRTEmpirical", "EG.iRTPredicted") if c in cols), None)
        runcol = next((c for c in ("R.FileName", "R.Label") if c in cols), None)
        out = pd.DataFrame({
            "run": df[runcol].map(run_name) if runcol else run_name(path),
            "precursor_id": df["EG.PrecursorId"].map(spectronaut_to_diann),
            "q": df[qcol] if qcol else 0.0,
            "rt": df[rtcol] if rtcol else np.nan,
            "irt": df[irtcol] if irtcol else np.nan,
        })
        if "EG.IsDecoy" in cols:
            out = out[~df["EG.IsDecoy"].astype(str).str.lower().isin(["true", "1"]).values]
        out = out[out["precursor_id"].notna()]
    else:
        sys.exit(f"error: {path}: not a DIA-NN, Spectronaut or fastdia report (no Precursor.Id or EG.PrecursorId)")
    if quantity:
        col = next((c for c in ("Precursor.Quantity", "FG.Quantity", "quantity") if c in cols), None)
        out["quantity"] = pd.to_numeric(df[col], errors="coerce").reindex(out.index) if col else np.nan
    out = out[out["q"] <= q]
    return out.drop_duplicates(["run", "precursor_id"])


def read_ids(path):
    """One precursor id per line (e.g. entrapment precursors from entrapment_ids.py)."""
    with open(path) as f:
        return {ln.strip() for ln in f if ln.strip()}


def entrapment_fdp(report, entrap_ids, r, q=0.01):
    """Foreign-proteome entrapment on a fastdia report (Wen et al., Nat Methods 2025, combined estimator):
    FDP = N_entrapment * (1 + 1/r) / N, over target precursors at q <= q; r = entrapment / sample precursors searched.
    Returns (n_reported, n_entrapment, fdp)."""
    d = read_table(report)
    d = d[(d["decoy"] == 0) & (d["qvalue"] <= q)]
    n = len(d)
    ne = int(d["precursor_id"].isin(entrap_ids).sum())
    return n, ne, (ne * (1 + 1 / r) / n if n and r > 0 else float("nan"))
