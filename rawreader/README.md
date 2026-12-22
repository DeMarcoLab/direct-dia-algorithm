# fastdia-raw

A small .NET program that reads a Thermo `.raw` file with Thermo's
[RawFileReader](https://github.com/thermofisherlsms/RawFileReader) and streams its MS1 and MS2 spectra to fastdia
(`src/thermo_raw.cpp`), so no mzML file is needed. The stream format is described at the top of `Program.cs`.

It is a separate program on purpose: the fastdia binary stays plain C++ with no .NET, and works on mzML without it.

Build: `packaging/build-rawreader.sh DEST_DIR linux-x64|win-x64|osx-arm64|osx-x64` (needs the .NET 8 SDK or newer).
The script downloads Thermo's library, which has its own license (`packaging/THIRD-PARTY-TERMS.txt`): never commit it to
this repository.
