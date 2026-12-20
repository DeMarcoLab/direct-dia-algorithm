#!/usr/bin/env python3
"""Add the index that DIA-NN needs to a plain (non-indexed) mzML file.

DIA-NN reads only indexed mzML (<indexedmzML> with spectrum offsets). A plain one is skipped with
"No index list offset found. File will not be read." / "No MS2 spectra: aborting". This happens with
ThermoRawFileParser when indexing is switched off, or with files edited by other tools.

  python3 tools/mzml_index.py plain.mzML indexed.mzML       # write an indexed copy
  python3 tools/mzml_index.py --check run.mzML              # exit 0 if indexed, 1 if not

Streams the file (constant memory). Standard library only.
"""
import argparse
import hashlib
import re
import sys

CHUNK = 1 << 24
TAG = re.compile(rb"<(spectrum|chromatogram)\s[^>]*?\bid=\"([^\"]*)\"")
OPEN = (b'<indexedmzML xmlns="http://psi.hupo.org/ms/mzml" '
        b'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" '
        b'xsi:schemaLocation="http://psi.hupo.org/ms/mzml http://psidev.info/files/ms/mzML/xsd/mzML1.1.2_idx.xsd">\n')


def is_indexed(path):
    with open(path, "rb") as f:
        return b"<indexedmzML" in f.read(4096)


def _mzml_span(path):
    """Byte range [start, end) of the <mzML ...> ... </mzML> element."""
    with open(path, "rb") as f:
        head = f.read(1 << 16)
        start = head.find(b"<mzML")
        if start < 0:
            sys.exit(f"{path}: no <mzML> element in the first 64 KB")
        f.seek(0, 2)
        size = f.tell()
        f.seek(max(0, size - (1 << 16)))
        tail = f.read()
        k = tail.rfind(b"</mzML>")
        if k < 0:
            sys.exit(f"{path}: no closing </mzML>; the file looks truncated")
        return start, size - len(tail) + k + len(b"</mzML>")


def index_mzml(src, dst):
    """Write `src` wrapped in <indexedmzML> to `dst`. Returns (spectra, chromatograms)."""
    start, end = _mzml_span(src)
    prefix = b'<?xml version="1.0" encoding="utf-8"?>\n' + OPEN + b"  "
    offsets = {b"spectrum": [], b"chromatogram": []}
    h = hashlib.sha1()
    with open(src, "rb") as f, open(dst, "wb") as g:
        def put(b):
            g.write(b)
            h.update(b)
        put(prefix)
        f.seek(start)
        pos, carry = start, b""  # pos = file offset of carry[0]
        while pos + len(carry) < end:
            block = f.read(min(CHUNK, end - pos - len(carry)))
            buf = carry + block
            # tags starting in the last 4 KB are looked at again with the next block
            safe = len(buf) if pos + len(buf) >= end else max(0, len(buf) - 4096)
            for m in TAG.finditer(buf):
                if m.start() >= safe:
                    break
                offsets[m.group(1)].append((m.group(2), len(prefix) + pos - start + m.start()))
            put(buf[:safe])
            pos, carry = pos + safe, buf[safe:]
        put(carry)
        put(b"\n  ")
        index_offset = len(prefix) + (end - start) + 3
        il = [b'<indexList count="2">\n']
        for name in (b"spectrum", b"chromatogram"):
            il.append(b'    <index name="' + name + b'">\n')
            il += [b'      <offset idRef="' + i + b'">' + str(o).encode() + b"</offset>\n" for i, o in offsets[name]]
            il.append(b"    </index>\n")
        il.append(b"  </indexList>\n")
        put(b"".join(il) + b"  <indexListOffset>" + str(index_offset).encode() + b"</indexListOffset>\n  <fileChecksum>")
        g.write(h.hexdigest().encode() + b"</fileChecksum>\n</indexedmzML>\n")
    return len(offsets[b"spectrum"]), len(offsets[b"chromatogram"])


def self_test():
    import os
    import tempfile
    d = tempfile.mkdtemp()
    src, dst = os.path.join(d, "a.mzML"), os.path.join(d, "b.mzML")
    spec = "".join(f'<spectrum id="scan={i}" index="{i}"><x>{"A" * 3000}</x></spectrum>\n' for i in range(50))
    with open(src, "w") as f:
        f.write('<?xml version="1.0"?>\n<mzML><run><spectrumList count="50">\n' + spec
                + '</spectrumList><chromatogramList><chromatogram id="TIC" index="0"/></chromatogramList></run></mzML>\n')
    global CHUNK
    CHUNK = 10000  # many blocks, tags across block borders
    assert not is_indexed(src)
    assert index_mzml(src, dst) == (50, 1)
    data = open(dst, "rb").read()
    assert is_indexed(dst)
    for i in range(50):
        o = int(re.search(rb'idRef="scan=' + str(i).encode() + rb'">(\d+)<', data).group(1))
        assert data[o:o + 20] == f'<spectrum id="scan={i}'.encode()[:20], (i, data[o:o + 20])
    o = int(re.search(rb"<indexListOffset>(\d+)<", data).group(1))
    assert data[o:o + 10] == b"<indexList"
    k = data.index(b"<fileChecksum>") + len(b"<fileChecksum>")
    assert hashlib.sha1(data[:k]).hexdigest().encode() == data[k:k + 40]
    print("self-test passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("src", nargs="?")
    ap.add_argument("dst", nargs="?")
    ap.add_argument("--check", action="store_true", help="only report whether src is indexed")
    ap.add_argument("--self-test", action="store_true", help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not a.src:
        ap.error("give the mzML file")
    if a.check:
        ok = is_indexed(a.src)
        print(f"{a.src}: {'indexed' if ok else 'NOT indexed (DIA-NN will skip it)'}")
        return 0 if ok else 1
    if not a.dst:
        ap.error("give the output file")
    n, c = index_mzml(a.src, a.dst)
    print(f"{a.dst}: {n} spectra, {c} chromatograms indexed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
