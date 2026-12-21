"""fastdia's modification list for the Python tools: the same table as the fastdia binary (`fastdia mods --all`),
read from AlphaBase's UniMod-derived file (third_party/alphabase/modification.tsv; the installed packages keep a
copy next to the tools). Names are written as fastdia and Spectronaut write them: "Oxidation (M)",
"Acetyl (Protein N-term)", "Phospho (STY)" for several residues; AlphaBase keys "Oxidation@M" also work.

DEFAULT_FIXED / DEFAULT_VARIABLE are fastdia's defaults (Spectronaut's).
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = next((p for p in (os.path.join(HERE, "..", "third_party", "alphabase", "modification.tsv"),
                          os.path.join(HERE, "modification.tsv")) if os.path.exists(p)), None)
DEFAULT_FIXED = "Carbamidomethyl (C)"
DEFAULT_VARIABLE = "Acetyl (Protein N-term), Oxidation (M)"
LEGACY_VARIABLE = "Oxidation (M)"  # fastdia before 0.0.6
# Listed first in the interface and in `fastdia mods` (the usual Spectronaut and DIA-NN choices), as AlphaBase keys.
COMMON = [
    "Carbamidomethyl@C", "Oxidation@M", "Acetyl@Protein_N-term", "Acetyl@Any_N-term", "Acetyl@K",
    "Deamidated@N", "Deamidated@Q", "Phospho@S", "Phospho@T", "Phospho@Y", "GG@K",
    "Gln->pyro-Glu@Q^Any_N-term", "Glu->pyro-Glu@E^Any_N-term", "Pyro-carbamidomethyl@C^Any_N-term",
    "Carbamyl@K", "Carbamyl@Any_N-term", "Carbamidomethyl@Any_N-term", "Methyl@K", "Methyl@R", "Dimethyl@K",
    "Dimethyl@R", "Trimethyl@K", "Succinyl@K", "Crotonyl@K", "Malonyl@K", "Propionyl@K", "Formyl@Protein_N-term",
    "Oxidation@P", "Dioxidation@M", "Nitro@Y", "Amidated@Any_C-term", "Amidated@Protein_C-term",
    "Cation:Na@D", "Cation:Na@E", "TMT6plex@K", "TMT6plex@Any_N-term", "TMTpro@K", "TMTpro@Any_N-term",
    "iTRAQ4plex@K", "iTRAQ4plex@Any_N-term", "Label:13C(6)15N(2)@K", "Label:13C(6)15N(4)@R",
    "Label:13C(6)@K", "Label:13C(6)@R", "HexNAc@S", "HexNAc@T", "Biotin@K", "Oxidation@K",
]


_rows = None


def _site_parts(site):
    aa, where = (site[0], site.split("^", 1)[1]) if "^" in site else ("", site)
    return aa, where


def label(name, site):
    aa, where = _site_parts(site)
    term = {"Any_N-term": "Peptide N-term", "Protein_N-term": "Protein N-term",
            "Any_C-term": "Peptide C-term", "Protein_C-term": "Protein C-term"}.get(where)
    if term is None:
        return f"{name} ({where})"
    return f"{name} ({term}{' ' + aa if aa else ''})"


def rows():
    """[{key, name, site, unimod, mass, label, aa, where}] in the table's order."""
    global _rows
    if _rows is None:
        if TABLE is None:
            raise SystemExit("modification table not found (third_party/alphabase/modification.tsv)")
        _rows = []
        with open(TABLE, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                name, _, site = r["mod_name"].rpartition("@")
                if not name or site == "Anywhere":
                    continue
                aa, where = _site_parts(site)
                try:
                    uid = int(float(r["unimod_id"]))
                except ValueError:
                    uid = -1
                _rows.append(dict(key=r["mod_name"], name=name, site=site, unimod=uid, mass=float(r["unimod_mass"]),
                                  label=label(name, site), aa=aa, where=where, common=r["mod_name"] in COMMON))
        order = {k: i for i, k in enumerate(COMMON)}
        _rows.sort(key=lambda x: (order.get(x["key"], len(COMMON)), x["name"].lower(), x["site"]))
    return _rows


def _compact(s):
    return "".join(c for c in s.lower() if c not in " -_")


def find(text):
    text = text.strip()
    by_key = {r["key"]: r for r in rows()}
    if text in by_key:
        return by_key[text]
    c = _compact(text)
    for r in rows():
        if _compact(r["label"]) == c:
            return r
    for short, full in (("(nterm", "(peptidenterm"), ("(cterm", "(peptidecterm")):
        if short in c:
            alt = c.replace(short, full)
            for r in rows():
                if _compact(r["label"]) == alt:
                    return r
    return None


def split_list(text):
    out, cur, depth = [], "", 0
    for ch in text or "":
        depth += ch == "("
        depth -= ch == ")"
        if ch in ",;" and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    return [x.strip() for x in out if x.strip() and x.strip().lower() != "none"]


def parse(text):
    """'Carbamidomethyl (C), Phospho (STY)' -> table rows; raises SystemExit naming an unknown one."""
    out = []
    for item in split_list(text):
        r = find(item)
        found = [r] if r else []
        if not r and item.endswith(")") and " (" in item:
            name, res = item[:-1].rsplit(" (", 1)
            if res.isalpha() and res.isupper():
                found = [find(f"{name}@{aa}") for aa in res]
                if not all(found):
                    found = []
        if not found:
            raise SystemExit(f'unknown modification "{item}" (see: fastdia mods --all)')
        out += [x for x in found if x not in out]
    return out


def normalise(text):
    """Canonical text for a list (labels in the given order), used in library names and settings."""
    return ", ".join(r["label"] for r in parse(text)) or "none"


def diann_flags(fixed, variable):
    """DIA-NN --fixed-mod / --var-mod options for the same modifications. DIA-NN writes sites as residues,
    n / c (peptide terminus) and *n / *c (protein terminus); a terminal modification limited to one residue
    (e.g. pyro-Glu on an N-terminal Q) cannot be said that way and is left out with a warning."""
    import sys
    flags = []
    for opt, text in (("--fixed-mod", fixed), ("--var-mod", variable)):
        for r in parse(text):
            where = {"Any_N-term": "n", "Protein_N-term": "*n", "Any_C-term": "c", "Protein_C-term": "*c"}
            if r["where"] in where:
                if r["aa"]:
                    print(f"warning: DIA-NN cannot limit {r['label']} to one residue; left out", file=sys.stderr)
                    continue
                site = where[r["where"]]
            else:
                site = r["where"]
            name = f"UniMod:{r['unimod']}" if r["unimod"] > 0 else r["name"]
            flags += [opt, f"{name},{r['mass']:.6f},{site}"]
    return flags
