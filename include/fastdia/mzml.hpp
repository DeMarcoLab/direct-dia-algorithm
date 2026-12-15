// Step 5 input: mzML reading and writing (centroided DIA data).
// Supported: 32/64-bit float arrays, no compression or zlib (msconvert --zlib),
// scan time in seconds or minutes, MS1 + MS2 with isolation windows.
// Not supported: MS-Numpress (convert without --numpress*), profile spectra (use peak picking).
#pragma once
#include <string>

#include "fastdia/run.hpp"

namespace fastdia {

RawRun read_mzml(const std::string& path);
RawRun parse_mzml(const std::string& text, const std::string& name);

// Minimal mzML (indexed=false) for synthetic runs and tests. zlib-compressed 32-bit arrays
// when compress = true.
void write_mzml(const std::string& path, const RawRun& run, bool compress = true);
std::string mzml_string(const RawRun& run, bool compress = true);

std::string base64_encode(const unsigned char* data, size_t n);
std::string base64_decode(const char* s, size_t n);

}  // namespace fastdia
