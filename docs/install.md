# Installing fastdia

The installers need no compiler, conda or Python. They contain the `fastdia` program, the
[browser interface](gui.md), the AlphaPeptDeep model and the reader for Thermo `.raw` files. To compile fastdia yourself, see
[Building from source](#building-from-source).

**Current version: 0.0.8** ([all versions and release notes](https://github.com/DeMarcoLab/fastdia/releases)). Version 0.0.8
converts `.raw` files to mzML before searching; later versions read them directly.

| System | Double-click installer (recommended) | Or unpack and run |
|---|---|---|
| Windows 10/11, 64-bit | [fastdia-0.0.8-windows-x64-setup.exe](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-windows-x64-setup.exe) (31 MB) | [fastdia-0.0.8-windows-x64.zip](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-windows-x64.zip) (33 MB) |
| macOS 11 or newer, Apple silicon or Intel | [fastdia-0.0.8-macos-universal.pkg](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-macos-universal.pkg) (126 MB) | [fastdia-0.0.8-macos-universal.tar.gz](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-macos-universal.tar.gz) (125 MB) |
| Linux, x86-64, any distribution | [fastdia-0.0.8-linux-x86_64.AppImage](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-linux-x86_64.AppImage) (76 MB) | [fastdia-0.0.8-linux-x86_64.tar.gz](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/fastdia-0.0.8-linux-x86_64.tar.gz) (81 MB) |
| Servers and Slurm clusters | Docker or Apptainer image `ghcr.io/demarcolab/fastdia:0.0.8` ([below](#servers-and-slurm-clusters-container-image)) | |

Checksums: [SHA256SUMS](https://github.com/DeMarcoLab/fastdia/releases/download/v0.0.8/SHA256SUMS). The installers are not
signed, so Windows and macOS show a warning the first time.

## Windows

1. Double-click the `setup.exe`. If you see "Windows protected your PC", click **More info**, then **Run anyway**.
2. Follow the installer. It installs for your user only and needs no administrator rights.
3. Double-click the **fastdia** icon on the desktop. For commands, open **fastdia command prompt** in the Start menu.

Uninstall in Settings > Apps. The `.zip` needs no installation: unpack it and run `bin\fastdia.exe`.

## macOS

1. Double-click the `.pkg`. When macOS cannot verify the developer, click **Done**, then **System Settings > Privacy &
   Security > Open Anyway**.
2. Follow the installer. It adds **fastdia** to Applications and the `fastdia` command to `/usr/local/bin`.
3. Open **fastdia** from Applications.

To use the `.tar.gz` instead, unpack it, run `xattr -dr com.apple.quarantine` on the folder once and start `bin/fastdia`.
Uninstall:

```bash
sudo rm -rf /Applications/fastdia.app /usr/local/bin/fastdia /usr/local/bin/fastdia-gui \
    /usr/local/share/fastdia /usr/local/share/doc/fastdia
```

## Linux

```bash
chmod +x fastdia-*-linux-x86_64.AppImage
./fastdia-*-linux-x86_64.AppImage          # browser interface
./fastdia-*-linux-x86_64.AppImage help     # any fastdia command
```

If FUSE is missing, add `--appimage-extract-and-run` as the first argument, or unpack the `.tar.gz` and run
`bin/fastdia-gui` or `bin/fastdia`.

## Servers and Slurm clusters: container image

```bash
docker run --rm -v "$PWD":/data ghcr.io/demarcolab/fastdia:0.0.8 help
apptainer pull fastdia.sif docker://ghcr.io/demarcolab/fastdia:0.0.8
```

```bash
#!/bin/bash
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
apptainer exec fastdia.sif fastdia search --lib human.fdlib --run run1.mzML \
    --threads "$SLURM_CPUS_PER_TASK" --out run1.tsv
```

Apptainer sees your home and current folder; add `--bind /path/to/data` for others. `docker build -t fastdia .` builds the
image from the source.

## Building from source

You need a C++17 compiler and CMake 3.16 or newer. Nothing is downloaded during the build.

| System | Install |
|---|---|
| Ubuntu / Debian | `sudo apt install build-essential cmake git` |
| Fedora / RHEL | `sudo dnf install gcc-c++ cmake git` |
| macOS | `xcode-select --install`, then `brew install cmake libomp` |
| Windows | [Visual Studio 2022 Build Tools](https://visualstudio.microsoft.com/downloads/) with "Desktop development with C++", and [Git](https://git-scm.com/download/win) |

```bash
git clone https://github.com/DeMarcoLab/fastdia.git
cd fastdia
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure     # optional
```

The program is `build/fastdia` (`build\Release\fastdia.exe` on Windows). The build log must say
`fastdia: OpenMP enabled`; otherwise fastdia uses one core.

| CMake option | Effect |
|---|---|
| `-DFASTDIA_NATIVE=ON` | optimise for this computer's CPU; the program may not run on others |
| `-DFASTDIA_AVX2=ON` | use AVX2 (x86-64 from 2013 on): about 5 % faster, same results |
| `-DFASTDIA_OPENMP=OFF` | single-threaded, without the OpenMP runtime |
| `-DFASTDIA_STATIC=ON` | link the C++ and OpenMP runtimes into the program |
| `-DFASTDIA_WERROR=ON` | treat warnings as errors |

Minimum versions: GCC 9, Visual Studio 2019 16.10, a current Apple Clang.

### Python environment for the helper scripts

The scripts in `tools/` and the browser interface of a source checkout use a conda environment with pinned versions
(install [Miniforge](https://github.com/conda-forge/miniforge#install) first). It also contains a compiler and CMake; on
Windows the Visual Studio Build Tools are still needed.

```bash
conda env create -f environment.yml      # once
conda activate fastdia                   # in every new terminal
python tools/check_env.py                # what is installed, what is missing
```

Update it with `conda env update -n fastdia -f environment.yml --prune`. Two optional additions:

- `conda env update -n fastdia -f environment-raw.yml`: ThermoRawFileParser (Linux and Intel macOS).
- `conda env create -f environment-alphapeptdeep.yml`: the original AlphaPeptDeep in PyTorch, for GPU prediction.

### Thermo .raw reader

Build it once with the [.NET 8 SDK](https://dotnet.microsoft.com/download) or newer (on Windows in Git Bash):

```bash
packaging/build-rawreader.sh build/rawreader linux-x64      # or osx-arm64, osx-x64, win-x64
```

The `rawreader` folder must be next to the `fastdia` program (on Windows `build/Release/rawreader`), or set
`FASTDIA_RAW_READER` to the path of `fastdia-raw`.
`fastdia version` shows whether it was found.

## License terms

fastdia is free and open source under the [MIT license](../LICENSE). It is provided "as is", without warranty of any
kind, and you use it at your own risk: the authors are not responsible for how it is used or for any damage or loss
that results from using it.

The packages and the container image also contain Thermo Fisher Scientific's RawFileReader, which has its own license: by
installing or using a package you accept [these terms](../packaging/THIRD-PARTY-TERMS.txt). Among other things, you may
not pass RawFileReader on to others or exploit it commercially. A build from the source code does not contain it.
