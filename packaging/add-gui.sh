#!/bin/bash
# Adds the browser interface (tools/gui.py) and a private Python to a `cmake --install` prefix, so the release
# packages can start fastdia from an icon (docs/install.md). The interface and the helpers it runs for the
# AlphaPeptDeep route need only Python's standard library; the DIA-NN route's .parquet reading (pandas, pyarrow)
# is not included.
#   packaging/add-gui.sh STAGE_DIR PYTHON_DIR [ARCH]
# PYTHON_DIR: a relocatable CPython (python-build-standalone, as installed by `uv python install`), copied to
# share/fastdia/python, or with ARCH to share/fastdia/python-ARCH (macOS universal package: run once for arm64 and
# once for x86_64; the launcher picks by `uname -m`).
set -euo pipefail
stage=$1; pydir=$(cd "$2" && pwd -P); arch=${3:-}
here="$(cd "$(dirname "$0")/.." && pwd)"
share="$stage/share/fastdia"
mkdir -p "$share/tools/qc" "$share/icons" "$stage/bin"

# Interface and helper scripts (no diagnostics), icons.
cp "$here"/tools/*.py "$share/tools/"
cp "$here"/tools/qc/*.py "$share/tools/qc/" 2>/dev/null || true
# modification list for the interface and the Python helpers (tools/mods.py looks for it next to itself)
cp "$here"/third_party/alphabase/modification.tsv "$share/tools/modification.tsv"
cp "$here"/packaging/icons/* "$share/icons/"

trim() {  # drop what the interface never uses: headers, tests, Tk, IDLE, pip bootstrap, static libraries
  local d=$1
  rm -rf "$d/include" "$d/share" "$d"/lib/*.a "$d"/libs "$d"/Scripts "$d"/tcl "$d"/include
  local lib
  for lib in "$d"/lib/python3.* "$d"/Lib; do
    [ -d "$lib" ] || continue
    rm -rf "$lib/test" "$lib/idlelib" "$lib/tkinter" "$lib/turtledemo" "$lib/ensurepip" "$lib/lib2to3" \
           "$lib/site-packages"/* "$lib"/config-* "$lib/unittest/test"
    find "$lib" -name "__pycache__" -type d -prune -exec rm -rf {} +
  done
  rm -rf "$d"/bin/pip* "$d"/bin/idle* "$d"/bin/2to3* "$d"/bin/pydoc* "$d"/bin/*-config "$d"/lib/pkgconfig \
         "$d"/lib/itcl* "$d"/lib/thread[0-9]*
  # Linux builds link libpython into the python binary: the shared copy is unused there.
  if [ "$(uname -s)" = Linux ] && [ -x "$d/bin/python3" ] && ! ldd "$d/bin/python3" | grep -q libpython; then
    rm -f "$d"/lib/libpython3*.so*
  fi
  rm -rf "$d"/lib/libtcl* "$d"/lib/libtk* "$d"/lib/tcl* "$d"/lib/tk* "$d"/DLLs/_tkinter.pyd "$d"/DLLs/tcl*.dll "$d"/DLLs/tk*.dll
}

dest="$share/python${arch:+-$arch}"
rm -rf "$dest"; cp -R "$pydir" "$dest"; trim "$dest"

# Unix launcher: bin/fastdia-gui (Windows uses the Start menu and desktop shortcuts of the installer).
cat > "$stage/bin/fastdia-gui" <<'SH'
#!/bin/sh
# Starts the fastdia browser interface with the Python and the fastdia binary of this package.
here="$(cd "$(dirname "$0")" && pwd -P)"
share="$here/../share/fastdia"
py="$share/python/bin/python3"
[ -x "$py" ] || py="$share/python-$(uname -m)/bin/python3"
[ -x "$py" ] || py="$(command -v python3)"
cd "${FASTDIA_WORKDIR:-$HOME}"
exec "$py" -I -B "$share/tools/gui.py" --packaged --fastdia "$here/fastdia" "$@"
SH
chmod 755 "$stage/bin/fastdia-gui"
du -sh "$share"/python* 2>/dev/null || true
