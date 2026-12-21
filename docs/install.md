# Installing fastdia from a ready-made download

No compiler, conda or Python needed. Each [release](https://github.com/DeMarcoLab/fastdia/releases) has a
download for every system. Each one holds the `fastdia` program and AlphaPeptDeep's pre-trained model, so you can
make a library and search straight away. To build from source instead, or for the helper scripts and the browser
interface, see [Getting started](getting-started.md).

| System | Double-click installer | Or unpack and run |
|---|---|---|
| Windows 10/11, 64-bit | `fastdia-X.Y.Z-windows-x64-setup.exe` | `fastdia-X.Y.Z-windows-x64.zip` |
| macOS 11 or newer, Apple silicon or Intel | `fastdia-X.Y.Z-macos-universal.pkg` | `fastdia-X.Y.Z-macos-universal.tar.gz` |
| Linux, x86-64, any distribution | `fastdia-X.Y.Z-linux-x86_64.AppImage` | `fastdia-X.Y.Z-linux-x86_64.tar.gz` |
| Servers and Slurm clusters | Docker or Apptainer image (below) | |

The downloads are not signed with a paid developer certificate, so Windows and macOS warn the first time.
That is expected; the steps below get past it. `SHA256SUMS` in the release lists every file's checksum.

## Windows

1. Double-click `fastdia-X.Y.Z-windows-x64-setup.exe`.
2. If you see "Windows protected your PC", click **More info**, then **Run anyway**.
3. Click through the installer. It installs for your user only (no administrator rights needed) and adds
   fastdia to your PATH.
4. Start menu: **fastdia command prompt** opens a terminal where you can type `fastdia` commands. Any new terminal
   works too.

Uninstall from Settings > Apps, like any program. The `.zip` holds the same files: unpack it anywhere and run
`bin\fastdia.exe`.

## macOS

1. Double-click `fastdia-X.Y.Z-macos-universal.pkg`. macOS says it "cannot verify the developer". Click **Done**
   (not "Move to Bin"), then open **System Settings > Privacy & Security**, scroll down and click **Open Anyway**.
   Alternatively, right-click the .pkg in Finder and choose **Open**.
2. Click through the installer. It puts `fastdia` in `/usr/local/bin`, which Terminal already looks in.
3. Open Terminal and type `fastdia help`.

To remove it: `sudo rm -rf /usr/local/bin/fastdia /usr/local/share/fastdia /usr/local/share/doc/fastdia`.

From the `.tar.gz` instead: unpack it, then remove the download quarantine once with
`xattr -dr com.apple.quarantine fastdia-X.Y.Z-macos-universal` and run `fastdia-X.Y.Z-macos-universal/bin/fastdia`.

## Linux

The AppImage is one file that runs on any x86-64 distribution:

```bash
chmod +x fastdia-X.Y.Z-linux-x86_64.AppImage
./fastdia-X.Y.Z-linux-x86_64.AppImage help
```

If it says FUSE is missing, run it with `--appimage-extract-and-run` as the first argument, or use the
`.tar.gz`: unpack it anywhere and run `bin/fastdia` (the program is one static file with no dependencies). To
type just `fastdia`, put the AppImage or `bin/fastdia` on your PATH, for example
`ln -s "$PWD/fastdia-X.Y.Z-linux-x86_64/bin/fastdia" ~/.local/bin/fastdia`.

## Servers and Slurm clusters: container image

```bash
docker pull ghcr.io/demarcolab/fastdia:X.Y.Z
docker run --rm -v "$PWD":/data ghcr.io/demarcolab/fastdia:X.Y.Z help
```

Most clusters run Apptainer (formerly Singularity) instead of Docker. Make the image file once, then use it in
job scripts:

```bash
apptainer pull fastdia.sif docker://ghcr.io/demarcolab/fastdia:X.Y.Z
```

```bash
#!/bin/bash
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
apptainer exec fastdia.sif fastdia search --lib human.fdlib --run run1.mzML \
    --threads "$SLURM_CPUS_PER_TASK" --out run1.tsv
```

Apptainer sees your home and current folder by default; add `--bind /path/to/data` for other folders. To build
the image yourself from the source: `docker build -t fastdia .` in the repository folder (the build downloads
AlphaPeptDeep's model from GitHub).

## First search

The same on every system (on Windows, type the commands in the fastdia command prompt):

```bash
# once per FASTA and instrument settings: predict the library with the bundled AlphaPeptDeep model
fastdia predict-lib --fasta human.fasta --out-lib human.fdlib --instrument Exploris480 --nce 28
# every run
fastdia search --lib human.fdlib --run run1.mzML --run run2.mzML --out report.tsv
```

Use your method's instrument and collision energy ([command reference, section 4](usage.md#predicting-with-alphapeptdeep)).
fastdia reads mzML; convert Thermo `.raw` files first ([section 3](usage.md#3-prepare-the-input)). Every option:
`fastdia help` and the [command reference](usage.md).

The model file sits next to the program (`share/fastdia/models/alphapeptdeep-v3.fdmodel`). fastdia uses it unless
`$FASTDIA_MODEL_DIR` is set, `~/.fastdia/models/alphapeptdeep-v3.fdmodel` exists, or `--model` names another file.

What the downloads do not include: DIA-NN (for the DIA-NN-predicted library, fastdia's other predictor), the
Python helper scripts and the [browser interface](gui.md). For those, use the source download and its conda
environment ([Getting started](getting-started.md)); they work with an installed `fastdia` too.

## For maintainers: making a release

1. Set the version in `CMakeLists.txt` (`project(fastdia VERSION X.Y.Z ...)`) and merge it into main.
2. Tag that commit and push the tag: `git tag vX.Y.Z && git push origin vX.Y.Z`. Or, on GitHub's Releases page,
   "Draft a new release" with a new tag `vX.Y.Z` on main and publish it: the files are added to it when the
   workflow finishes (about 25 minutes).
3. The `release` workflow (`.github/workflows/release.yml`) builds and tests all packages, installs each installer
   once on a clean runner, pushes the container image `ghcr.io/demarcolab/fastdia:X.Y.Z` (and `:latest`), and
   attaches everything to a **draft** release.
4. Check the draft on GitHub's Releases page and press **Publish release**. Nothing is public before that, except
   the container image, which follows the package's own visibility on GitHub (set it once under the
   organization's Packages).

If a release run fails part-way, fix the cause on main, then on the Actions tab choose release > "Run workflow" on
main and enter the tag (e.g. `v0.0.1`): it builds that tag again and attaches the files to its release. Without a
tag, "Run workflow" runs the same builds and tests on any branch without releasing; the files are
kept as workflow artifacts (90 days by default).

How the packages are built: Linux and Windows binaries are linked statically (`-DFASTDIA_STATIC=ON`: GCC's C++ and
OpenMP runtimes inside, MinGW-w64 on Windows), macOS links Homebrew's static `libomp.a` and the two architectures
are joined into one universal binary. No `-march=native`: the AlphaPeptDeep kernels choose AVX-512, AVX2 or the
portable code when they start, so one download runs on every CPU of its kind. The packaging scripts are in
`packaging/`.
