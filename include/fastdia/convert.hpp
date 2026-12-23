// Thermo .raw -> indexed mzML, for programs that cannot read .raw files.
// The fastdia-raw helper (thermo_raw.hpp) reads the file; fastdia compresses the spectra on all cores and writes them.
#pragma once
#include <cstdint>
#include <functional>
#include <ostream>
#include <string>
#include <vector>

namespace fastdia {

// Writes the helper's `--full` stream (format: rawreader/Program.cs) as indexed mzML: 64-bit values, zlib. Returns the
// number of spectra. read(buffer, n) must fill n bytes or return false; source is the .raw file's path, version the
// fastdia version to note in the file. Throws if the stream is damaged or ends early.
int64_t write_indexed_mzml(const std::function<bool(void*, size_t)>& read, const std::string& source,
                           const std::string& version, std::ostream& out);

// The .raw files among the given files and folders (a folder: every .raw directly inside, sorted by name).
std::vector<std::string> raw_files(const std::vector<std::string>& items);

// Where the mzML of a .raw file goes: next to it, or in out_dir if that is not empty.
std::string mzml_path(const std::string& raw, const std::string& out_dir);

// Converts one file. The mzML appears under its name only when it is complete. Returns the number of spectra.
int64_t convert_raw(const std::string& raw, const std::string& mzml, const std::string& version);

std::string sha1_hex(const std::string& data);

}  // namespace fastdia
