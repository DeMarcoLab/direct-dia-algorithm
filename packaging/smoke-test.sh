#!/bin/bash
# Checks a packaged fastdia: right version, predicts a library with the model bundled in the package
# (empty HOME, no FASTDIA_MODEL_DIR), and a small synthetic search.
#   bash packaging/smoke-test.sh "FASTDIA_COMMAND" VERSION [PYTHON TOOLS_DIR]
# FASTDIA_COMMAND may carry arguments, e.g. "fastdia.AppImage --appimage-extract-and-run".
# With the package's Python and tools folder: also the browser interface's start-up and the route it runs for
# "Analyse runs" (tools/fastdia_run.py, AlphaPeptDeep library made by fastdia), standard library only.
set -euo pipefail
cmd=$1; version=$2; py=${3:-}; tools=${4:-}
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
# EXPECT_RAW=1: the package must read a Thermo .raw file directly (its fastdia-raw helper).
if [ -n "${EXPECT_RAW:-}" ]; then
  grep "^Thermo .raw reader: " "$tmp/v.txt" | grep -qv "not installed" || { echo "no .raw helper in the package" >&2; exit 1; }
  grep -q "RawFileReader. Copyright" "$tmp/v.txt"
  bash "$(dirname "$0")/fetch-test-raw.sh" "$tmp/small.RAW"
  (cd "$tmp" && $cmd search --lib t.fdlib --run small.RAW --out raw.tsv --threads 2 2>&1 | tee raw.log) || true
  grep -q "Read small: 48 spectra" "$tmp/raw.log" || { echo "the .raw file was not read" >&2; exit 1; }
  echo "Thermo .raw file read directly"
fi
if [ -n "$py" ]; then
  case "$py" in /*) ;; *) py="$PWD/$py" ;; esac
  case "$tools" in /*) ;; *) tools="$PWD/$tools" ;; esac
  exe=${cmd%% *}
  "$py" -I -B "$tools/gui.py" --help > /dev/null
  "$py" -I -B -c "import ssl, json, csv, statistics, http.server, webbrowser"
  (cd "$tmp" && $cmd simulate --proteins 150 --out-mzml sim.mzML --out-fasta sim.fasta > /dev/null \
     && HOME="$tmp/home" USERPROFILE="$(command -v cygpath >/dev/null && cygpath -w "$tmp/home" || echo "$tmp/home")" "$py" -I -B "$tools/fastdia_run.py" --fasta sim.fasta \
          --run sim.mzML --predictor alphapeptdeep --generate --yes --fastdia "$exe" --threads 2 --out r.tsv)
  test -s "$tmp/r.tsv"
  echo "interface Python and Analyse-runs route passed: $py"
  trfp=$("$py" -I -B -c "import sys; sys.path.insert(0, sys.argv[1]); import gui; print(gui.find_raw_converter())" "$tools")
  case "$trfp" in *thermorawfileparser*) ;; *) trfp="" ;; esac   # only the bundled copy is checked here
  if [ -n "$trfp" ]; then
    command -v cygpath >/dev/null && trfp=$(cygpath -u "$trfp")
    case "$trfp" in *.exe) [ "${OS:-}" = Windows_NT ] || trfp="mono $trfp" ;; esac
    out=$($trfp --version 2>&1 || true)
    echo "$out" | head -3
    echo "$out" | grep -qiE "[0-9]+\.[0-9]+\.[0-9]+|ThermoRawFileParser" || { echo "ThermoRawFileParser does not start" >&2; exit 1; }
    echo "bundled ThermoRawFileParser starts: $trfp"
  fi
fi
echo "smoke test passed: $cmd"
