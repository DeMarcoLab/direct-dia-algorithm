#!/usr/bin/env python3
"""Download a proteome FASTA from UniProt by its proteome ID (or a common name), once, into a local folder.

    python tools/fetch_fasta.py human                       # = UP000005640, reviewed (Swiss-Prot) entries
    python tools/fetch_fasta.py UP000006548 --all            # Arabidopsis, reviewed and unreviewed
    python tools/fetch_fasta.py human --out human.fasta

The file is kept in ~/.fastdia/fasta (or $FASTDIA_FASTA_DIR) as <ID>_<reviewed|all>[_isoforms].fasta and reused
the next time; --refresh downloads it again. Prints the path of the FASTA. Python standard library only.
"""
import argparse
import gzip
import os
import re
import shutil
import sys
import time
import urllib.parse
import urllib.request

UNIPROT = os.environ.get("FASTDIA_UNIPROT_URL", "https://rest.uniprot.org")
NAMES = {  # common reference proteomes
    "human": "UP000005640", "mouse": "UP000000589", "rat": "UP000002494", "yeast": "UP000002311",
    "ecoli": "UP000000625", "arabidopsis": "UP000006548", "zebrafish": "UP000000437",
    "drosophila": "UP000000803", "celegans": "UP000001940",
}


def proteome_id(name):
    """'human' / 'UP000005640' / a FASTA path -> ('UP...', None) or (None, path)."""
    n = name.strip()
    if n.lower() in NAMES:
        return NAMES[n.lower()], None
    if re.fullmatch(r"UP\d{9}", n, re.I):
        return n.upper(), None
    return None, n


def fasta_dir():
    d = os.environ.get("FASTDIA_FASTA_DIR") or os.path.join(os.path.expanduser("~"), ".fastdia", "fasta")
    os.makedirs(d, exist_ok=True)
    return d


def fetch(upid, reviewed=True, isoforms=False, out=None, refresh=False, log=print):
    name = f"{upid}_{'reviewed' if reviewed else 'all'}{'_isoforms' if isoforms else ''}.fasta"
    path = out or os.path.join(fasta_dir(), name)
    if os.path.isfile(path) and os.path.getsize(path) > 0 and not refresh:
        log(f"{upid}: using {path}")
        return path
    query = f"(proteome:{upid})" + (" AND (reviewed:true)" if reviewed else "")
    url = f"{UNIPROT}/uniprotkb/stream?" + urllib.parse.urlencode(
        {"format": "fasta", "compressed": "true", "query": query, "includeIsoform": str(isoforms).lower()})
    log(f"{upid}: downloading from UniProt ({'reviewed' if reviewed else 'all'} entries) ...")
    tmp = path + ".part"
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "fastdia"})
            with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(gzip.GzipFile(fileobj=r), f)
            break
        except OSError as e:
            if attempt == 3:
                raise SystemExit(f"error: could not download {upid} from UniProt: {e}")
            time.sleep(2 ** attempt)
    n = sum(1 for line in open(tmp, encoding="utf-8", errors="replace") if line.startswith(">"))
    if n == 0:
        os.remove(tmp)
        raise SystemExit(f"error: UniProt returned no proteins for {upid}; check the proteome ID")
    os.replace(tmp, path)
    log(f"{upid}: {n} proteins -> {path}")
    return path


def resolve(name, reviewed=True, isoforms=False, refresh=False, log=print):
    """A proteome ID or common name -> downloaded FASTA; a path -> itself (checked)."""
    upid, path = proteome_id(name)
    if upid:
        return fetch(upid, reviewed, isoforms, refresh=refresh, log=log)
    if not os.path.isfile(path):
        raise SystemExit(f"error: {path} is neither a FASTA file nor a UniProt proteome ID (UP000005640) "
                         f"or name ({', '.join(sorted(NAMES))})")
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("proteome", help="UniProt proteome ID (e.g. UP000005640) or a name: " + ", ".join(sorted(NAMES)))
    ap.add_argument("--all", action="store_true", help="reviewed and unreviewed (TrEMBL) entries; default reviewed only")
    ap.add_argument("--isoforms", action="store_true", help="include isoforms")
    ap.add_argument("--out", help="where to write it (default ~/.fastdia/fasta/<ID>_reviewed.fasta)")
    ap.add_argument("--refresh", action="store_true", help="download again even if the file is there")
    a = ap.parse_args()
    upid, path = proteome_id(a.proteome)
    if not upid:
        sys.exit(f"error: {a.proteome} is not a UniProt proteome ID or a known name ({', '.join(sorted(NAMES))})")
    print(fetch(upid, not a.all, a.isoforms, a.out, a.refresh, log=lambda m: print(m, file=sys.stderr)))


if __name__ == "__main__":
    main()
