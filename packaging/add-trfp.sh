#!/bin/bash
# Adds ThermoRawFileParser (compomics, Apache-2.0; includes Thermo's RawFileReader under its own license, kept in
# the folder) to a package, so the browser interface converts Thermo .raw files to mzML by itself.
#   packaging/add-trfp.sh STAGE_DIR linux|macos|windows
# Needs the GitHub CLI (gh) with a token, as in the release workflow. A self-contained build (no .NET or Mono
# needed) is used when the newest ThermoRawFileParser releases have one for the system; on Windows the .NET
# Framework build (pinned 1.4.5) also works, because Windows 10/11 ship .NET Framework 4.8. Without either, the
# package goes without it and the interface asks for ThermoRawFileParser as before.
set -euo pipefail
stage=$1; os=$2
dest="$stage/share/fastdia/thermorawfileparser"
repo=compomics/ThermoRawFileParser
assets=$(gh api "repos/$repo/releases?per_page=5" \
  --jq '.[] | select(.draft | not) | .tag_name as $t | .assets[] | "\($t) \(.name) \(.browser_download_url)"')
echo "ThermoRawFileParser release files:"; echo "$assets"
case $os in
  linux) pick=$(echo "$assets" | grep -iE "linux" | grep -viE "arm|aarch" | grep -iE "\.(zip|tar\.gz)$" | head -1 || true) ;;
  macos) pick=$(echo "$assets" | grep -iE "osx|mac" | grep -iE "\.(zip|tar\.gz)$" | head -1 || true) ;;
  windows) pick=$(echo "$assets" | grep -iE "win" | grep -viE "arm" | grep -iE "\.zip$" | head -1 || true)
           [ -n "$pick" ] || pick="v1.4.5 ThermoRawFileParser1.4.5.zip https://github.com/$repo/releases/download/v1.4.5/ThermoRawFileParser1.4.5.zip" ;;
esac
if [ -z "$pick" ]; then
  echo "::warning::no self-contained ThermoRawFileParser for $os: package goes without it"
  exit 0
fi
read -r tag name url <<< "$pick"
echo "using ThermoRawFileParser $tag: $name"
tmp=$(mktemp -d)
curl -sSL -o "$tmp/$name" "$url"
rm -rf "$dest"; mkdir -p "$dest"
case $name in
  *.zip) unzip -q "$tmp/$name" -d "$dest" ;;
  *) tar -xzf "$tmp/$name" -C "$dest" ;;
esac
# A single top folder inside the archive: lift its contents up.
if [ "$(ls -A "$dest" | wc -l)" -eq 1 ] && [ -d "$dest/$(ls -A "$dest")" ]; then
  inner="$dest/$(ls -A "$dest")"; mv "$inner"/* "$dest/"; rmdir "$inner"
fi
# Test files and other platforms' native libraries are not needed.
rm -rf "$dest"/nunit* "$dest"/NUnit* "$dest"/runtimes/android-* "$dest"/runtimes/ios-* "$dest"/runtimes/tvos-*
exe=$(ls "$dest"/ThermoRawFileParser "$dest"/ThermoRawFileParser.exe 2>/dev/null | head -1 || true)
[ -n "$exe" ] || { echo "::error::no ThermoRawFileParser program in $name"; ls "$dest"; exit 1; }
chmod +x "$exe"
echo "$tag ($name)" > "$dest/VERSION.txt"
du -sh "$dest"
