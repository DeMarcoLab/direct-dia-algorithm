#!/usr/bin/env python3
"""Convert Thermo .raw files to mzML, several at once, with ThermoRawFileParser.

fastdia reads .raw files directly (docs/usage.md, section 3), so this is only needed for other programs, to keep an
open copy of the data, or where fastdia's .raw helper is not installed.

  python tools/convert_raw.py --raw D:/data/2026-12-20 --at-once 4
  python tools/convert_raw.py --raw a.raw --raw "batch2/*.raw" --out-dir mzml

A .raw file that already has its .mzML is skipped (--overwrite converts it again). Each .mzML appears under its final
name only when it is complete, so a stopped conversion never leaves a half-written file behind. Python standard
library only.
"""
import argparse
import glob
import os
import platform
import shutil
import signal
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def find_raw_converter():
    """ThermoRawFileParser: the copy in the release packages (docs/install.md; next to tools/), else on the PATH."""
    arch = {"aarch64": "arm64", "amd64": "x86_64"}.get(platform.machine().lower(), platform.machine().lower())
    for folder in ("thermorawfileparser", "thermorawfileparser-" + arch):  # macOS: one folder per processor
        for name in ("ThermoRawFileParser.exe" if os.name == "nt" else "ThermoRawFileParser", "ThermoRawFileParser.exe"):
            p = os.path.join(ROOT, folder, name)
            if os.path.isfile(p) and (os.name == "nt" or not p.endswith(".exe") or shutil.which("mono")):
                return p
    for name in ("ThermoRawFileParser", "ThermoRawFileParser.exe", "thermorawfileparser", "ThermoRawFileParser.sh"):
        p = shutil.which(name)
        if p:
            return p
    return ""


def raw_files(items):
    """Files, folders (every .raw inside, not in subfolders) and wildcards -> .raw files, in a stable order."""
    out = []
    for it in items:
        p = os.path.expanduser(it)
        if os.path.isdir(p):
            found = sorted(os.path.join(p, n) for n in os.listdir(p) if n.lower().endswith(".raw"))
            if not found:
                raise ValueError(f"no .raw files in the folder {it}")
        elif any(c in p for c in "*?[") and not os.path.exists(p):
            found = sorted(x for x in glob.glob(p) if x.lower().endswith(".raw"))
            if not found:
                raise ValueError(f"no .raw files match {it}")
        elif not p.lower().endswith(".raw"):
            raise ValueError(f"not a Thermo .raw file: {it}")
        elif not os.path.isfile(p):
            raise ValueError(f"file not found: {it}")
        else:
            found = [p]
        out += found
    return list(dict.fromkeys(out))


def mzml_of(raw, out_dir=None):
    stem = os.path.splitext(os.path.basename(raw))[0]
    return os.path.join(out_dir or os.path.dirname(raw), stem + ".mzML")


class Converter:
    def __init__(self, program):
        self.prog = [program]
        if os.name != "nt" and program.lower().endswith(".exe"):
            self.prog = ["mono", program]  # .NET Framework build outside Windows
        self.lock, self.running, self.stopped = threading.Lock(), set(), False

    def stop(self):
        with self.lock:
            self.stopped = True
            for p in self.running:
                p.kill()

    def convert(self, raw, dest):
        """Returns the seconds it took; raises RuntimeError with the converter's last messages."""
        t0 = time.time()
        # Written in a folder of its own next to the result, then moved: same disk, so the move is instant.
        part = os.path.join(os.path.dirname(os.path.abspath(dest)), "." + os.path.basename(dest) + ".part")
        shutil.rmtree(part, ignore_errors=True)  # left by a conversion that was killed
        os.makedirs(part)
        try:
            with self.lock:
                if self.stopped:
                    raise RuntimeError("stopped")
                p = subprocess.Popen(self.prog + ["-i=" + raw, "-o=" + part, "-f=2"], stdin=subprocess.DEVNULL,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                                     errors="replace")
                self.running.add(p)
            log = p.communicate()[0]
            with self.lock:
                self.running.discard(p)
            made = os.path.join(part, os.path.basename(dest))
            if self.stopped:
                raise RuntimeError("stopped")
            if p.returncode != 0 or not os.path.isfile(made):
                raise RuntimeError("\n    ".join([f"ThermoRawFileParser stopped with code {p.returncode}"]
                                                 + log.strip().splitlines()[-5:]))
            os.replace(made, dest)
        finally:
            shutil.rmtree(part, ignore_errors=True)
        return time.time() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", action="append", default=[], required=True,
                    help="Thermo .raw files: files, folders or wildcards; repeat for more")
    ap.add_argument("--out-dir", default=None, help="folder for the .mzML files (default: next to each .raw file)")
    ap.add_argument("--at-once", type=int, default=None,
                    help="how many files to convert at the same time (default: half the processor cores, at most 4; "
                         "more helps only if the disk keeps up)")
    ap.add_argument("--overwrite", action="store_true", help="convert again when the .mzML already exists")
    ap.add_argument("--converter", default=None, help="ThermoRawFileParser program (default: found by itself)")
    a = ap.parse_args()
    if a.at_once is not None and a.at_once < 1:
        ap.error("--at-once must be 1 or more")
    at_once = a.at_once or max(1, min(4, (os.cpu_count() or 2) // 2))
    program = a.converter or find_raw_converter()
    if not program:
        sys.exit("error: ThermoRawFileParser not found: install it (conda install -c bioconda thermorawfileparser, or "
                 "the release zip from github.com/compomics/ThermoRawFileParser) and put it on the PATH, or give "
                 "--converter")
    try:
        raws = raw_files(a.raw)
    except ValueError as e:
        sys.exit(f"error: {e}")
    if a.out_dir:
        os.makedirs(a.out_dir, exist_ok=True)
    todo, seen = [], {}
    for r in raws:
        dest = mzml_of(r, a.out_dir)
        key = os.path.normcase(os.path.abspath(dest))
        if key in seen:
            sys.exit(f"error: {seen[key]} and {r} would both become {dest}")
        seen[key] = r
        if os.path.exists(dest) and not a.overwrite:
            print(f"{dest} exists: skipped", flush=True)
        else:
            todo.append((r, dest))
    if not todo:
        print("nothing to convert", flush=True)
        return

    conv = Converter(program)

    def on_signal(*_):  # Stop in the interface, or Ctrl+C
        conv.stop()
    signal.signal(signal.SIGTERM, on_signal)
    signal.signal(signal.SIGINT, on_signal)
    at_once = min(at_once, len(todo))
    print(f"converting {len(todo)} file{'s' if len(todo) > 1 else ''} to mzML, {at_once} at a time", flush=True)
    t0, failed = time.time(), []
    with ThreadPoolExecutor(at_once) as ex:
        jobs = {ex.submit(conv.convert, r, d): (r, d) for r, d in todo}
        for k, job in enumerate(as_completed(jobs), 1):
            r, d = jobs[job]
            try:
                print(f"[{k}/{len(todo)}] {d} ({job.result():.0f} s)", flush=True)
            except (RuntimeError, OSError) as e:
                failed.append(r)
                if not conv.stopped:
                    print(f"[{k}/{len(todo)}] FAILED {r}: {e}", flush=True)
    if conv.stopped:
        sys.exit("stopped; finished files are kept")
    print(f"{len(todo) - len(failed)} converted in {time.time() - t0:.0f} s", flush=True)
    if failed:
        sys.exit("error: not converted: " + ", ".join(failed))


if __name__ == "__main__":
    main()
