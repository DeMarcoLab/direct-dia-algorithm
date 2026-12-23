# Installing fastdia from a ready-made download

No compiler, conda or Python needed. Each [release](https://github.com/DeMarcoLab/fastdia/releases) has a
download for every system. Each one holds the `fastdia` program, AlphaPeptDeep's pre-trained model and the
[browser interface](gui.md) with its own small Python, so after installing you **click the fastdia icon** and
analyse runs in your browser, without typing commands. To build from source instead, see
[Getting started](getting-started.md).

**Current version: 0.0.8** (22 December 2026). Click a file to download it. All versions, release notes and
checksums: [Releases page](https://github.com/DeMarcoLab/fastdia/releases) (the newest is always
[here](https://github.com/DeMarcoLab/fastdia/releases/latest)).

| System | Double-click installer (recommended) | Or unpack and run |
|---|---|---|
| Windows 10/11, 64-bit | [fastdia-0.0.8-windows-x64-setup.exe](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-windows-x64-setup.exe) (31 MB) | [fastdia-0.0.8-windows-x64.zip](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-windows-x64.zip) (33 MB) |
| macOS 11 or newer, Apple silicon or Intel | [fastdia-0.0.8-macos-universal.pkg](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-macos-universal.pkg) (126 MB) | [fastdia-0.0.8-macos-universal.tar.gz](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-macos-universal.tar.gz) (125 MB) |
| Linux, x86-64, any distribution | [fastdia-0.0.8-linux-x86_64.AppImage](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-linux-x86_64.AppImage) (76 MB) | [fastdia-0.0.8-linux-x86_64.tar.gz](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-linux-x86_64.tar.gz) (81 MB) |
| Servers and Slurm clusters | Docker or Apptainer image `ghcr.io/demarcolab/fastdia:0.0.8` ([below](#servers-and-slurm-clusters-container-image)) | |

Checksums: [SHA256SUMS](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/SHA256SUMS).

The downloads are not signed with a paid developer certificate, so Windows and macOS warn the first time.
That is expected; the steps below get past it. 

## Windows

1. Double-click `fastdia-0.0.8-windows-x64-setup.exe`.
2. If you see "Windows protected your PC", click **More info**, then **Run anyway**.
3. Click through the installer. It installs for your user only (no administrator rights needed), puts a
   **fastdia** icon on the desktop and in the Start menu, and adds fastdia to your PATH.
4. Double-click the **fastdia** icon: your browser opens the fastdia page. No extra window opens. When you are done, click **Quit fastdia** at the bottom of the left menu, or just close the tab: fastdia stops by itself a few minutes later (never while a run is still going). Clicking the icon again while it runs reopens the same page. Messages are written to `~/.fastdia/gui.log`.
   **fastdia command prompt** in the Start menu opens a
   terminal for `fastdia` commands.

Uninstall from Settings > Apps, like any program. The `.zip` holds the same files: unpack it anywhere and run
`bin\fastdia.exe`.

## macOS

1. Double-click `fastdia-0.0.8-macos-universal.pkg`. macOS says it "cannot verify the developer". Click **Done**
   (not "Move to Bin"), then open **System Settings > Privacy & Security**, scroll down and click **Open Anyway**.
   Alternatively, right-click the .pkg in Finder and choose **Open**.
2. Click through the installer. It puts the **fastdia** app in Applications and the `fastdia` command in
   `/usr/local/bin`.
3. Open **fastdia** from Applications or Launchpad: your browser opens the fastdia page. No extra window opens. When you are done, click **Quit fastdia** at the bottom of the left menu, or just close the tab: fastdia stops by itself a few minutes later (never while a run is still going). Clicking the icon again while it runs reopens the same page. Messages are written to `~/.fastdia/gui.log`.
   (Commands: `fastdia help` in Terminal.)

To remove it: `sudo rm -rf /Applications/fastdia.app /usr/local/bin/fastdia /usr/local/bin/fastdia-gui
/usr/local/share/fastdia /usr/local/share/doc/fastdia`.

From the `.tar.gz` instead: unpack it, then remove the download quarantine once with
`xattr -dr com.apple.quarantine fastdia-0.0.8-macos-universal` and run `fastdia-0.0.8-macos-universal/bin/fastdia`.

## Linux

The AppImage is one file that runs on any x86-64 distribution:

```bash
chmod +x fastdia-0.0.8-linux-x86_64.AppImage
./fastdia-0.0.8-linux-x86_64.AppImage          # opens the browser interface (also by double-click)
./fastdia-0.0.8-linux-x86_64.AppImage help     # any fastdia command
```

If it says FUSE is missing, run it with `--appimage-extract-and-run` as the first argument, or use the
`.tar.gz`: unpack it anywhere and run `bin/fastdia-gui` for the interface or `bin/fastdia` for commands (the
program is one static file with no dependencies). To
type just `fastdia`, put the AppImage or `bin/fastdia` on your PATH, for example
`ln -s "$PWD/fastdia-0.0.8-linux-x86_64/bin/fastdia" ~/.local/bin/fastdia`.

## Servers and Slurm clusters: container image

```bash
docker pull ghcr.io/demarcolab/fastdia:0.0.8
docker run --rm -v "$PWD":/data ghcr.io/demarcolab/fastdia:0.0.8 help
```

Most clusters run Apptainer (formerly Singularity) instead of Docker. Make the image file once, then use it in
job scripts:

```bash
apptainer pull fastdia.sif docker://ghcr.io/demarcolab/fastdia:0.0.8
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
AlphaPeptDeep's model and Thermo's RawFileReader from GitHub).

## License terms

fastdia is free and open source under the [MIT license](../LICENSE). It is provided "as is", without warranty of any
kind, and you use it at your own risk: the authors are not responsible for how it is used or for any damage or loss
that results from using it.

The packages and the container image also contain Thermo Fisher Scientific's
RawFileReader, which reads `.raw` files and has its own license: by installing or using a package you accept
[these terms](../packaging/THIRD-PARTY-TERMS.txt). Among other things, you may not pass RawFileReader on to others or
exploit it commercially. A build from the source code does not contain it.

## First search

The same on every system (on Windows, type the commands in the fastdia command prompt):

```bash
# once per FASTA and instrument settings: predict the library with the bundled AlphaPeptDeep model
fastdia predict-lib --fasta human.fasta --out-lib human.fdlib --instrument Exploris480 --nce 28
# every run
fastdia search --lib human.fdlib --run run1.mzML --run run2.mzML --out report.tsv
```

Use your method's instrument and collision energy ([command reference, section 4](usage.md#predicting-with-alphapeptdeep)).
After version 0.0.8, Thermo `.raw` files work in place of the `.mzML` files (`--run run1.raw`;
[section 3](usage.md#3-prepare-the-input)). Every option:
`fastdia help` and the [command reference](usage.md).

The model file sits next to the program (`share/fastdia/models/alphapeptdeep-v3.fdmodel`). fastdia uses it unless
`$FASTDIA_MODEL_DIR` is set, `~/.fastdia/models/alphapeptdeep-v3.fdmodel` exists, or `--model` names another file.

In the interface started from the icon, **Analyse runs** and **Make a library** use the bundled AlphaPeptDeep
model. Thermo `.raw` files are read directly after version 0.0.8 (0.0.3 to 0.0.8 convert them to mzML first). For making
mzML files the packages include [ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser) (1.4.5 on Windows; on macOS and Linux its 2.0.0-dev pre-release, the only version that needs no Mono there).
What the downloads do not include: DIA-NN (fastdia's other predictor; install it separately and choose
predictor "diann" with its path, which needs pandas and pyarrow from the source download's conda environment), and
the Python libraries of the training and comparison helpers (numpy, pandas). For those, use the source download and
its conda environment ([Getting started](getting-started.md)); they work with an installed `fastdia` too.

## For maintainers: making a release

1. Set the version in `CMakeLists.txt` (`project(fastdia VERSION X.Y.Z ...)`) and merge it into main.
2. Tag that commit and push the tag: `git tag vX.Y.Z && git push origin vX.Y.Z`. Or, on GitHub's Releases page,
   "Draft a new release" with a new tag `vX.Y.Z` on main and publish it: the files are added to it when the
   workflow finishes (about 25 minutes). Create the tag only **after** the version change is merged, and start a
   fresh release rather than one saved as a draft earlier: a saved draft keeps the commit main had then, and the
   build stops with "tag vX.Y.Z does not match project(VERSION)". To redo a tag, delete its release first, then
   the tag (`git push origin :refs/tags/vX.Y.Z`), or simply release the next version number.
3. The `release` workflow (`.github/workflows/release.yml`) builds and tests all packages, installs each installer
   once on a clean runner, pushes the container image `ghcr.io/demarcolab/fastdia:X.Y.Z` (and `:latest`), and
   attaches everything to a **draft** release.
4. Update the version, links and sizes at the top of this page.
5. Check the draft on GitHub's Releases page and press **Publish release**. Nothing is public before that, except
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
