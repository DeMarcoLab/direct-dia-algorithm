// Step 5 input: Thermo .raw files, read directly.
// Thermo's format can only be read with Thermo's own .NET library (RawFileReader), so a separate helper program,
// fastdia-raw (rawreader/), reads the file and streams the spectra to fastdia through a pipe. The release packages
// include the helper; fastdia itself has no .NET in it, and mzML input never needs the helper.
#pragma once
#include <functional>
#include <string>

#include "fastdia/run.hpp"

namespace fastdia {

// The helper program: $FASTDIA_RAW_READER if set, otherwise the one that ships with this fastdia binary
// ("" if there is none).
std::string raw_reader_path();

RawRun read_thermo_raw(const std::string& path);

// Parses the helper's stream (format: rawreader/Program.cs). read(buffer, n) must fill n bytes or return false.
RawRun parse_raw_stream(const std::function<bool(void*, size_t)>& read, const std::string& name);

}  // namespace fastdia
