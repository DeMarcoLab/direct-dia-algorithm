#!/bin/bash
# Builds the macOS downloads from two thin fastdia binaries (arm64 and x86_64, built with FASTDIA_STATIC):
# one universal binary, a .tar.gz and an unsigned installer package (.pkg, installs into /usr/local).
#   packaging/macos/build-pkg.sh VERSION ARM64_BINARY X86_64_BINARY MODEL_FILE OUT_DIR
# Unsigned: macOS says it "cannot verify the developer"; right-click the .pkg and choose Open, or
# System Settings > Privacy & Security > Open Anyway (docs/install.md).
set -euo pipefail
version=$1; arm=$2; x86=$3; model=$4; out=$5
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

tar -C "$work" -czf "$out/fastdia-$version-macos-universal.tar.gz" "fastdia-$version-macos-universal"

# Installer package: /usr/local/bin/fastdia (on the PATH by default), model and docs under /usr/local/share.
root="$work/pkgroot"
mkdir -p "$root"
cp -R "$stage/bin" "$stage/share" "$root/"
pkgbuild --root "$root" --identifier org.demarcolab.fastdia --version "$version" \
  --install-location /usr/local "$work/fastdia-component.pkg"
cat > "$work/distribution.xml" <<XML
<?xml version="1.0" encoding="utf-8"?>
<installer-gui-script minSpecVersion="2">
  <title>fastdia $version</title>
  <license file="LICENSE"/>
  <conclusion mime-type="text/plain">fastdia is installed in /usr/local/bin.
Open Terminal and type: fastdia help</conclusion>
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
