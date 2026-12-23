#!/bin/bash
# Builds fastdia-raw (rawreader/), the helper that lets fastdia read Thermo .raw files directly, as one
# self-contained program (its own .NET inside), and puts it in a folder with the licenses it needs.
#   packaging/build-rawreader.sh DEST_DIR RID          RID: linux-x64, win-x64, osx-arm64, osx-x64
# e.g. for a source checkout: packaging/build-rawreader.sh build/rawreader linux-x64
# Needs the .NET 8 SDK or newer, curl and network access (Thermo's packages from Thermo's GitHub, the rest from
# nuget.org).
set -euo pipefail
dest=$1; rid=$2
here="$(cd "$(dirname "$0")/.." && pwd)"
# Thermo's RawFileReader 8.0.42, pinned. Never commit these files to this repository: the license lets us pass them
# on only together with our program (packaging/THIRD-PARTY-TERMS.txt).
commit=f6b1cda88862cf8f35cc88c5565f20b09dfb73e6
base=https://raw.githubusercontent.com/thermofisherlsms/RawFileReader/$commit/Libs/NetCore/Net8
work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
mkdir -p "$work/thermo" "$dest"

sha256() { if command -v sha256sum >/dev/null; then sha256sum "$1"; else shasum -a 256 "$1"; fi | cut -d' ' -f1; }
fetch() {  # fetch NAME SHA256
  curl -sSfL --retry 3 -o "$work/thermo/$1" "$base/$1"
  [ "$(sha256 "$work/thermo/$1")" = "$2" ] || { echo "::error::$1: checksum differs" >&2; exit 1; }
}
fetch thermofisher.commoncore.data.8.0.42.nupkg 0b1d2fff2f81532e0c56471b22bc0e2c0c6685f37aa43b0b134ad82ae75ae444
fetch thermofisher.commoncore.rawfilereader.8.0.42.nupkg af259d466e24227ba6706872330a0736d6fc2f552ad9d46a78a4697f0f62e1a6

native() { if command -v cygpath >/dev/null; then cygpath -w "$1"; else printf '%s' "$1"; fi; }
cp "$here"/rawreader/*.cs "$here"/rawreader/*.csproj "$work/"
dotnet publish "$(native "$work/fastdia-raw.csproj")" -c Release -r "$rid" -o "$(native "$work/out")" --nologo -v quiet \
  "-p:RestoreAdditionalProjectSources=$(native "$work/thermo")"
find "$work/out" -name "*.pdb" -delete
cp "$work"/out/* "$dest/"
cp "$here/packaging/THIRD-PARTY-TERMS.txt" "$dest/"
du -sh "$dest"
