#!/bin/bash
# Checks a packaged fastdia: right version, predicts a library with the model bundled in the package
# (empty HOME, no FASTDIA_MODEL_DIR), and a small synthetic search.
#   bash packaging/smoke-test.sh "FASTDIA_COMMAND" VERSION
# FASTDIA_COMMAND may carry arguments, e.g. "fastdia.AppImage --appimage-extract-and-run".
set -euo pipefail
cmd=$1; version=$2
# The library and bench steps run in a temporary folder: make a relative program path absolute.
read -r exe rest <<< "$cmd"
case "$exe" in /*) ;; *) [ -e "$exe" ] && cmd="$PWD/$exe${rest:+ $rest}" ;; esac
tmp=$(mktemp -d)
unset FASTDIA_MODEL_DIR
$cmd version | tee "$tmp/v.txt"
grep -q "^fastdia $version\$" "$tmp/v.txt" || { echo "expected fastdia $version" >&2; exit 1; }
cat > "$tmp/t.fasta" <<'FASTA'
>sp|P02768|ALBU_HUMAN Albumin OS=Homo sapiens OX=9606 GN=ALB
MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVKLVNEVTEFAKTCVADESAENCDKSLHTLFGDKLCTVATLRETYGEMADCCAKQEPERNECFLQHKDDNPNLPRLVRPEVDVMCTAFHDNEETFLKKYLYEIARRHPYFYAPELLFFAKRYKAAFTECCQAADKAACLLPKLDELRDEGKASSAKQRLKCASLQKFGERAFKAWAVARLSQRFPKAEFAEVSKLVTDLTKVHTECCHGDLLECADDRADLAKYICENQDSISSKLKECCEKPLLEKSHCIAEVENDEMPADLPSLAADFVESKDVCKNYAEAKDVFLGMFLYEYARRHPDYSVVLLLRLAKTYETTLEKCCAAADPHECYAKVFDEFKPLVEEPQNLIKQNCELFEQLGEYKFQNALLVRYTKKVPQVSTPTLVEVSRNLGKVGSKCCKHPEAKRMPCAEDYLSVVLNQLCVLHEKTPVSDRVTKCCTESLVNRRPCFSALEVDETYVPKEFNAETFTFHADICTLSEKERQIKKQTALVELVKHKPKATKEQLKAVMDDFAAFVEKCCKADDKETCFAEEGKKLVAASQAALGL
FASTA
mkdir -p "$tmp/home"
(cd "$tmp" && HOME="$tmp/home" USERPROFILE="$tmp/home" $cmd predict-lib --fasta t.fasta --out-lib t.fdlib --threads 2)
test -s "$tmp/t.fdlib"
(cd "$tmp" && $cmd bench --proteins 200 --threads 2)
echo "smoke test passed: $cmd"
