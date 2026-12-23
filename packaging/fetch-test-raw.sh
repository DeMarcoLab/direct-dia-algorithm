#!/bin/bash
# Downloads a small real Thermo .raw file (1.5 MB, from ThermoRawFileParser's tests, Apache-2.0) for the package tests.
#   packaging/fetch-test-raw.sh DEST_FILE
set -euo pipefail
curl -sSfL --retry 3 -o "$1" \
  https://raw.githubusercontent.com/compomics/ThermoRawFileParser/cf548e4a3fadcc796291a01fdbd088af986a5d72/ThermoRawFileParserTest/Data/small.RAW
sum=$(if command -v sha256sum >/dev/null; then sha256sum "$1"; else shasum -a 256 "$1"; fi | cut -d' ' -f1)
[ "$sum" = 071f845dec57b5fe3a6023326acba6b179d03eae4a8e86dba416b8b50ec42e63 ] || { echo "$1: checksum differs" >&2; exit 1; }
