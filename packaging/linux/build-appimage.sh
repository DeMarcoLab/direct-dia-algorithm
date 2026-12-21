#!/bin/bash
# Builds the Linux downloads from a `cmake --install` prefix of a FASTDIA_STATIC build:
# a .tar.gz and a single-file AppImage (both run on any x86-64 Linux; the binary is fully static).
#   packaging/linux/build-appimage.sh VERSION STAGE_DIR OUT_DIR
# Needs appimagetool on the PATH (the release workflow downloads it).
set -euo pipefail
version=$1; stage=$2; out=$3
here="$(cd "$(dirname "$0")/../.." && pwd)"
work=$(mktemp -d)
mkdir -p "$out"

name="fastdia-$version-linux-x86_64"
cp -R "$stage" "$work/$name"
tar -C "$work" -czf "$out/$name.tar.gz" "$name"

appdir="$work/AppDir"
mkdir -p "$appdir"
cp -R "$stage" "$appdir/usr"
cp "$here/packaging/linux/AppRun" "$here/packaging/linux/fastdia.desktop" "$appdir/"
chmod +x "$appdir/AppRun"
cp "$here/packaging/icons/fastdia-256.png" "$appdir/fastdia.png"
ARCH=x86_64 appimagetool --appimage-extract-and-run "$appdir" "$out/$name.AppImage"
chmod +x "$out/$name.AppImage"
ls -la "$out"
