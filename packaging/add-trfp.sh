#!/bin/bash
# Adds ThermoRawFileParser (compomics, Apache-2.0; includes Thermo's RawFileReader under its own license, kept in
# the folder) to a package, so the browser interface converts Thermo .raw files to mzML by itself.
#   packaging/add-trfp.sh STAGE_DIR linux|macos|windows
# Pinned versions:
#   Windows: 1.4.5, the latest stable release (.NET Framework 4.8 build; Windows 10/11 include .NET Framework 4.8).
#   Linux, macOS: v.2.0.0-dev, compomics' pre-release with self-contained builds (no Mono or .NET needed); the
#   stable 1.4.x needs Mono there. macOS gets both the Apple silicon and the Intel build
#   (thermorawfileparser-arm64/ and thermorawfileparser-x86_64/); the interface picks by processor.
set -euo pipefail
stage=$1; os=$2
base=https://github.com/CompOmics/ThermoRawFileParser/releases/download
share="$stage/share/fastdia"

fetch() {  # fetch URL DEST_DIR
  local url=$1 dest=$2 tmp
  tmp=$(mktemp -d)
  echo "ThermoRawFileParser: $url -> $dest"
  curl -sSfL -o "$tmp/trfp.zip" "$url"
  rm -rf "$dest"; mkdir -p "$dest"
  unzip -q "$tmp/trfp.zip" -d "$dest"
  # A single top folder inside the archive: lift its contents up.
  if [ "$(ls -A "$dest" | wc -l)" -eq 1 ] && [ -d "$dest/$(ls -A "$dest")" ]; then
    local inner="$dest/$(ls -A "$dest")"
    mv "$inner"/* "$dest/"; rmdir "$inner"
  fi
  # Test framework files and other platforms' native libraries are not needed.
  rm -rf "$dest"/nunit* "$dest"/NUnit* "$dest"/runtimes/android-* "$dest"/runtimes/ios-* "$dest"/runtimes/tvos-*
  local exe
  exe=$(ls "$dest"/ThermoRawFileParser "$dest"/ThermoRawFileParser.exe 2>/dev/null | head -1 || true)
  [ -n "$exe" ] || { echo "::error::no ThermoRawFileParser program in $url"; ls "$dest"; exit 1; }
  chmod +x "$exe"
  basename "$url" > "$dest/VERSION.txt"
  du -sh "$dest"
}

case $os in
  windows) fetch "$base/v1.4.5/ThermoRawFileParser1.4.5.zip" "$share/thermorawfileparser" ;;
  linux)   fetch "$base/v.2.0.0-dev/ThermoRawFileParser-v.2.0.0-dev-linux.zip" "$share/thermorawfileparser" ;;
  macos)   fetch "$base/v.2.0.0-dev/ThermoRawFileParser-v.2.0.0-dev-osx-arm64.zip" "$share/thermorawfileparser-arm64"
           fetch "$base/v.2.0.0-dev/ThermoRawFileParser-v.2.0.0-dev-osx.zip" "$share/thermorawfileparser-x86_64" ;;
  *) echo "usage: $0 STAGE_DIR linux|macos|windows" >&2; exit 2 ;;
esac
