#!/bin/bash
# Builds the macOS downloads from two thin fastdia binaries (arm64 and x86_64, built with FASTDIA_STATIC):
# one universal binary, a .tar.gz and an unsigned installer package (.pkg: fastdia in /usr/local and a fastdia
# app in /Applications that opens the browser interface).
#   packaging/macos/build-pkg.sh VERSION ARM64_BINARY X86_64_BINARY MODEL_FILE OUT_DIR ARM64_PYTHON X86_64_PYTHON
# *_PYTHON: relocatable CPython folders (`uv python install` on each architecture) for the interface.
# Unsigned: macOS says it "cannot verify the developer"; right-click the .pkg and choose Open, or
# System Settings > Privacy & Security > Open Anyway (docs/install.md).
set -euo pipefail
version=$1; arm=$2; x86=$3; model=$4; out=$5; py_arm=$6; py_x86=$7
here="$(cd "$(dirname "$0")/../.." && pwd)"
work=$(mktemp -d)
mkdir -p "$out"

stage="$work/fastdia-$version-macos-universal"
mkdir -p "$stage/bin" "$stage/share/fastdia/models" "$stage/share/doc/fastdia"
lipo -create "$arm" "$x86" -output "$stage/bin/fastdia"
chmod 755 "$stage/bin/fastdia"
codesign --force --sign - "$stage/bin/fastdia"   # ad-hoc signature (Apple silicon refuses unsigned code)
lipo -info "$stage/bin/fastdia"
cp "$model" "$stage/share/fastdia/models/alphapeptdeep-v3.fdmodel"
cp "$here/LICENSE" "$here/NOTICE" "$here/README.md" "$stage/share/doc/fastdia/"
cp "$here/third_party/alphapeptdeep/LICENSE" "$stage/share/doc/fastdia/LICENSE-alphapeptdeep"

"$here/packaging/add-gui.sh" "$stage" "$py_arm" arm64
"$here/packaging/add-gui.sh" "$stage" "$py_x86" x86_64
[ -z "${ADD_TRFP:-}" ] || "$here/packaging/add-trfp.sh" "$stage" macos

tar -C "$work" -czf "$out/fastdia-$version-macos-universal.tar.gz" "fastdia-$version-macos-universal"

# Installer package: /usr/local/bin/fastdia (on the PATH by default), model, interface and docs under
# /usr/local/share, and /Applications/fastdia.app, which opens the interface in a Terminal window (the window keeps
# it running; closing it stops it).
root="$work/pkgroot"
mkdir -p "$root/usr/local" "$root/Applications"
cp -R "$stage/bin" "$stage/share" "$root/usr/local/"
cat > "$root/usr/local/share/fastdia/fastdia-gui.command" <<'CMD'
#!/bin/sh
clear
echo "fastdia is open in your browser. Keep this window open while you use it; close it to stop fastdia."
exec /usr/local/bin/fastdia-gui
CMD
chmod 755 "$root/usr/local/share/fastdia/fastdia-gui.command"
app="$root/Applications/fastdia.app"
mkdir -p "$app/Contents/MacOS" "$app/Contents/Resources"
cat > "$app/Contents/MacOS/fastdia" <<'SH'
#!/bin/sh
exec open -a Terminal /usr/local/share/fastdia/fastdia-gui.command
SH
chmod 755 "$app/Contents/MacOS/fastdia"
cat > "$app/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
  <key>CFBundleName</key><string>fastdia</string>
  <key>CFBundleDisplayName</key><string>fastdia</string>
  <key>CFBundleIdentifier</key><string>org.demarcolab.fastdia.app</string>
  <key>CFBundleVersion</key><string>$version</string>
  <key>CFBundleShortVersionString</key><string>$version</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>CFBundleExecutable</key><string>fastdia</string>
  <key>CFBundleIconFile</key><string>fastdia</string>
  <key>LSMinimumSystemVersion</key><string>11.0</string>
</dict></plist>
PLIST
iconset="$work/fastdia.iconset"
mkdir -p "$iconset"
for size in 16 32 128 256 512; do
  sips -z $size $size "$here/packaging/icons/fastdia-256.png" --out "$iconset/icon_${size}x${size}.png" >/dev/null
  sips -z $((size * 2)) $((size * 2)) "$here/packaging/icons/fastdia-256.png" --out "$iconset/icon_${size}x${size}@2x.png" >/dev/null
done
iconutil -c icns "$iconset" -o "$app/Contents/Resources/fastdia.icns"
codesign --force --deep --sign - "$app" || true
# Install the app where it is put, never "relocated" to another copy of fastdia.app found on the Mac.
pkgbuild --analyze --root "$root" "$work/components.plist"
/usr/bin/python3 - "$work/components.plist" <<'PY'
import plistlib, sys
with open(sys.argv[1], "rb") as f:
    comps = plistlib.load(f)
for c in comps:
    c["BundleIsRelocatable"] = False
with open(sys.argv[1], "wb") as f:
    plistlib.dump(comps, f)
PY
pkgbuild --root "$root" --component-plist "$work/components.plist" --identifier org.demarcolab.fastdia \
  --version "$version" --install-location / "$work/fastdia-component.pkg"
cat > "$work/distribution.xml" <<XML
<?xml version="1.0" encoding="utf-8"?>
<installer-gui-script minSpecVersion="2">
  <title>fastdia $version</title>
  <license file="LICENSE"/>
  <conclusion mime-type="text/plain">fastdia is installed. Open it from Applications (or Launchpad): it opens in your browser.
Command line: open Terminal and type fastdia help</conclusion>
  <options customize="never" require-scripts="false" hostArchitectures="arm64,x86_64"/>
  <choices-outline><line choice="default"><line choice="org.demarcolab.fastdia"/></line></choices-outline>
  <choice id="default"/>
  <choice id="org.demarcolab.fastdia" visible="false"><pkg-ref id="org.demarcolab.fastdia"/></choice>
  <pkg-ref id="org.demarcolab.fastdia" version="$version" onConclusion="none">fastdia-component.pkg</pkg-ref>
</installer-gui-script>
XML
mkdir -p "$work/resources"
cp "$here/LICENSE" "$work/resources/LICENSE"
productbuild --distribution "$work/distribution.xml" --resources "$work/resources" --package-path "$work" \
  "$out/fastdia-$version-macos-universal.pkg"
ls -la "$out"
