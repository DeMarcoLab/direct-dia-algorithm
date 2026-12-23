#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>

#include "check.hpp"
#include "fastdia/thermo_raw.hpp"

using namespace fastdia;

namespace {

template <class T>
void put(std::string& s, T v) { s.append(reinterpret_cast<const char*>(&v), sizeof v); }

void put_spectrum(std::string& s, int32_t level, double rt, double lo, double hi, const std::vector<float>& mz,
                  const std::vector<float>& in) {
  put(s, level);
  put(s, rt);
  put(s, lo);
  put(s, hi);
  put(s, static_cast<int32_t>(mz.size()));
  for (float x : mz) put(s, x);
  for (float x : in) put(s, x);
}

std::string example_stream() {
  std::string s = "FDRAW001";
  put_spectrum(s, 1, 0.5, 0, 0, {400.1f, 500.2f}, {10.f, 20.f});
  put_spectrum(s, 2, 0.51, 400, 451, {200.5f, 300.25f, 700.125f}, {1.f, 2.f, 3.f});
  put_spectrum(s, 2, 0.52, 451, 502, {}, {});
  put(s, int32_t{0});
  put(s, int64_t{3});
  return s;
}

void use_reader(const char* path) {
#if defined(_WIN32)
  _putenv_s("FASTDIA_RAW_READER", path);
#else
  setenv("FASTDIA_RAW_READER", path, 1);
#endif
}

// The message of the error that reading a ".raw" file with this content gives ("" if it is read).
std::string read_error(const std::string& content) {
  const std::string path = "fastdia test run.RAW";  // a space, and the instrument's upper-case extension
  std::ofstream(path, std::ios::binary) << content;
  std::string message;
  try {
    const RawRun r = read_run(path);
    CHECK(r.name == "fastdia test run");
    CHECK(r.n_spectra() == 3);
    CHECK(r.ms_level[0] == 1 && r.ms_level[1] == 2);
    CHECK_NEAR(r.rt[1], 0.51, 1e-12);
    CHECK_NEAR(r.iso_lo[1], 400.0, 1e-12);
    CHECK_NEAR(r.iso_hi[2], 502.0, 1e-12);
    CHECK(r.peak_offsets[2] == 5 && r.peak_offsets[3] == 5);
    CHECK(r.mz[4] == 700.125f && r.intensity[4] == 3.f);
  } catch (const std::exception& e) {
    message = e.what();
  }
  std::remove(path.c_str());
  return message;
}

}  // namespace

TEST(thermo_raw_through_helper) {
  use_reader(FAKE_RAW_READER);
  const std::string s = example_stream();
  CHECK(read_error(s) == "");
  // A run that is cut short anywhere is an error, never a shorter run.
  for (size_t n : {size_t{0}, size_t{5}, size_t{8}, size_t{30}, size_t{60}, s.size() - 12, s.size() - 1})
    CHECK(read_error(s.substr(0, n)).find("ended early") != std::string::npos);
  CHECK(read_error("fail").find("cannot read") != std::string::npos);
  CHECK(read_error("FDRAW999" + s.substr(8)).find("does not match") != std::string::npos);
  std::string miscounted = s;
  miscounted[s.size() - 8] = 4;
  CHECK(read_error(miscounted).find("missing") != std::string::npos);
}

TEST(thermo_raw_without_helper) {
  use_reader("no/such/program");
  CHECK(raw_reader_path().empty());
  CHECK(read_error(example_stream()).find("convert to mzML") != std::string::npos);
  use_reader(FAKE_RAW_READER);
  CHECK(raw_reader_path() == FAKE_RAW_READER);
}
