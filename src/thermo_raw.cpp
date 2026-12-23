#include "fastdia/thermo_raw.hpp"

#include <cstdlib>
#include <stdexcept>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "fastdia/platform.hpp"

namespace fastdia {

std::string raw_reader_path() {
  if (const char* e = std::getenv("FASTDIA_RAW_READER"))
    if (*e) return is_file(e) ? e : "";
  const std::string dir = executable_dir();
  if (dir.empty()) return "";
#if defined(_WIN32)
  const std::string exe = "fastdia-raw.exe";
#else
  const std::string exe = "fastdia-raw";
#endif
  // Packages: share/fastdia/ (macOS: one folder per processor); source checkout: rawreader/ next to the binary.
#if defined(__aarch64__) || defined(_M_ARM64)
  const std::string arch = "rawreader-arm64/";
#else
  const std::string arch = "rawreader-x86_64/";
#endif
  for (const std::string& folder : {dir + "/../share/fastdia/rawreader/", dir + "/../share/fastdia/" + arch,
                                    dir + "/rawreader/"})
    if (is_file(folder + exe)) return folder + exe;
  return "";
}

RawRun parse_raw_stream(const std::function<bool(void*, size_t)>& read, const std::string& name) {
  // Numbers are little-endian, as on every supported platform.
  auto need = [&](void* p, size_t n) {
    if (n && !read(p, n)) throw std::runtime_error("the spectra of " + name + " ended early");
  };
  char magic[8];
  need(magic, sizeof magic);
  if (std::string(magic, sizeof magic) != "FDRAW001")
    throw std::runtime_error("fastdia-raw does not match this fastdia version (unknown stream format)");
  RawRun run;
  run.name = name;
  std::vector<float> mz, intensity;
  for (;;) {
    int32_t level = 0;
    need(&level, 4);
    if (level == 0) break;
    double head[3];  // RT (minutes), isolation window edges
    int32_t n = 0;
    need(head, sizeof head);
    need(&n, 4);
    if (level < 1 || level > 2 || n < 0) throw std::runtime_error("damaged spectrum in the stream of " + name);
    mz.resize(static_cast<size_t>(n));
    intensity.resize(static_cast<size_t>(n));
    need(mz.data(), mz.size() * sizeof(float));
    need(intensity.data(), intensity.size() * sizeof(float));
    run.add_spectrum(level, head[0], head[1], head[2], mz, intensity);
  }
  int64_t written = 0;
  need(&written, 8);
  if (written != run.n_spectra()) throw std::runtime_error("spectra are missing from the stream of " + name);
  if (written == 0) throw std::runtime_error("no MS1/MS2 spectra found in " + name);
  return run;
}

RawRun read_thermo_raw(const std::string& path) {
  const std::string reader = raw_reader_path();
  if (reader.empty())
    throw std::runtime_error("reading Thermo .raw files needs the fastdia-raw helper, which the release packages "
                             "include (docs/usage.md, section 3); without it, convert to mzML first: " + path);
  std::string name = path.substr(path.find_last_of("/\\") + 1);  // npos + 1 == 0: no folder
  name = name.substr(0, name.size() - 4);                        // ".raw", any case (read_run checked it)
  int threads = 1;
#ifdef _OPENMP
  threads = omp_get_max_threads();
#endif
  ChildProcess child({reader, "--threads", std::to_string(threads), path});
  try {
    RawRun run = parse_raw_stream([&](void* p, size_t n) { return child.read(p, n); }, name);
    const int code = child.wait();
    if (code != 0) throw std::runtime_error("fastdia-raw stopped with code " + std::to_string(code));
    return run;
  } catch (const std::exception& e) {
    // The helper's own message, if any, is already on standard error.
    throw std::runtime_error("cannot read " + path + ": " + e.what());
  }
}

}  // namespace fastdia
