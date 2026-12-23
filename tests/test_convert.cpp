#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string>

#include "check.hpp"
#include "fastdia/convert.hpp"
#include "fastdia/mzml.hpp"

using namespace fastdia;

namespace {

template <class T>
void put(std::string& s, T v) { s.append(reinterpret_cast<const char*>(&v), sizeof v); }

void put_text(std::string& s, const std::string& t) {
  put(s, static_cast<int32_t>(t.size()));
  s += t;
}

void put_spectrum(std::string& s, int32_t level, const std::string& text, const std::vector<double>& mz,
                  const std::vector<double>& in) {
  put(s, level);
  put_text(s, text);
  put(s, static_cast<int32_t>(mz.size()));
  for (double x : mz) put(s, x);
  for (double x : in) put(s, x);
}

std::string example() {
  std::string s = "FDRAW002";
  put_text(s, "model\tOrbitrap Astral Zoom\nserial\tA<1>\nname\t1 my & run.raw\nfolder\tC:\\data\nspectra\t3\n"
              "analyzer\tMassAnalyzerFTMS\nanalyzer\tMassAnalyzerASTMS\nsource\tNanoSpray\n");
  put_spectrum(s, 1, "scan\t1\nrt\t0.5\npolarity\tPositive\nanalyzer\tMassAnalyzerFTMS\nfilter\tFTMS + p\nlow\t380\nhigh\t980\n",
               {400.123456789012, 500.25}, {10, 20.5});
  put_spectrum(s, 2, "scan\t2\nrt\t0.51\nanalyzer\tMassAnalyzerASTMS\ntarget\t425.5\nlower\t25.5\nupper\t25.5\nion\t425.5\n"
                     "faims cv\t-45\nactivation\tHigherEnergyCollisionalDissociation\n",
               {200.5, 300.25, 700.125}, {1, 2, 3});
  put_spectrum(s, 2, "scan\t5\nrt\t0.52\ntarget\t476.5\nlower\t25.5\nupper\t25.5\n", {}, {});
  put(s, int32_t{0});
  put(s, int64_t{3});
  return s;
}

std::string convert(const std::string& stream) {
  size_t at = 0;
  std::ostringstream out;
  write_indexed_mzml(
      [&](void* p, size_t n) {
        if (n > stream.size() - at) return false;
        std::memcpy(p, stream.data() + at, n);
        at += n;
        return true;
      },
      "x.raw", "1.2.3", out);
  return out.str();
}

std::string error_of(const std::string& stream) {
  try {
    convert(stream);
  } catch (const std::exception& e) {
    return e.what();
  }
  return "";
}

}  // namespace

TEST(sha1) {
  CHECK(sha1_hex("") == "da39a3ee5e6b4b0d3255bfef95601890afd80709");
  CHECK(sha1_hex("abc") == "a9993e364706816aba3e25717850c26c9cd0d89d");
  CHECK(sha1_hex(std::string(1000000, 'a')) == "34aa973cd4c4daa4f61eeb2bdbad27316534016f");
}

TEST(convert_writes_indexed_mzml) {
  const std::string m = convert(example());
  const RawRun r = parse_mzml(m, "x");
  CHECK(r.n_spectra() == 3);
  CHECK(r.ms_level[0] == 1 && r.ms_level[1] == 2);
  CHECK_NEAR(r.rt[1], 0.51, 1e-12);
  CHECK_NEAR(r.iso_lo[1], 400.0, 1e-12);
  CHECK_NEAR(r.iso_hi[1], 451.0, 1e-12);
  CHECK(r.mz[0] == static_cast<float>(400.123456789012) && r.intensity[1] == 20.5f);
  CHECK(r.peak_offsets[2] == 5 && r.peak_offsets[3] == 5);
  // every index entry points at its spectrum, and the list position at the index
  size_t entries = 0;
  for (size_t p = m.find("<offset idRef=\""); p != std::string::npos; p = m.find("<offset idRef=\"", p + 1), ++entries) {
    const size_t a = p + 15, e = m.find('"', a);
    const size_t at = static_cast<size_t>(std::atoll(m.c_str() + e + 2));
    CHECK(m.compare(at, 14 + e - a, "<spectrum id=\"" + m.substr(a, e - a)) == 0);
  }
  CHECK(entries == 3);
  const size_t list = m.find("<indexListOffset>");
  CHECK(m.compare(static_cast<size_t>(std::atoll(m.c_str() + list + 17)), 10, "<indexList") == 0);
  const size_t sum = m.find("<fileChecksum>") + 14;
  CHECK(m.substr(sum, 40) == sha1_hex(m.substr(0, sum)));
  // names and details
  CHECK(m.find("name=\"1 my &amp; run.raw\" location=\"file:///C:/data\"") != std::string::npos);
  CHECK(m.find("<run id=\"_1_my___run\"") != std::string::npos);
  CHECK(m.find("value=\"A&lt;1&gt;\"") != std::string::npos);
  CHECK(m.find("MS:1003378") != std::string::npos);  // Astral Zoom -> Orbitrap Astral
  CHECK(m.find("<scan instrumentConfigurationRef=\"IC2\">") != std::string::npos);
  CHECK(m.find("name=\"FAIMS compensation voltage\" value=\"-45\"") != std::string::npos);
}

TEST(convert_refuses_incomplete_streams) {
  const std::string s = example();
  for (size_t n : {size_t{0}, size_t{8}, size_t{40}, s.size() - 12, s.size() - 1})
    CHECK(error_of(s.substr(0, n)).find("ended early") != std::string::npos);
  CHECK(error_of("FDRAW001" + s.substr(8)).find("does not match") != std::string::npos);
  std::string miscounted = s;
  miscounted[s.size() - 8] = 4;
  CHECK(error_of(miscounted).find("missing") != std::string::npos);
}

TEST(convert_file_appears_only_when_complete) {
#if defined(_WIN32)
  _putenv_s("FASTDIA_RAW_READER", FAKE_RAW_READER);
#else
  setenv("FASTDIA_RAW_READER", FAKE_RAW_READER, 1);
#endif
  const std::string raw = "fastdia convert test.RAW", mzml = mzml_path(raw, "");
  CHECK(mzml == "fastdia convert test.mzML");
  std::remove(mzml.c_str());
  auto run = [&](const std::string& content) {
    std::ofstream(raw, std::ios::binary) << content;
    try {
      return convert_raw(raw, mzml, "1.2.3");
    } catch (const std::exception&) {
      return int64_t{-1};
    }
  };
  CHECK(run(example().substr(0, 200)) == -1);
  CHECK(run("fail") == -1);
  CHECK(!std::ifstream(mzml).good() && !std::ifstream(mzml + ".part").good());
  CHECK(raw_files({raw, raw}).size() == 1);
  CHECK(run(example()) == 3);
  CHECK(read_mzml(mzml).n_spectra() == 3);
  std::remove(raw.c_str());
  std::remove(mzml.c_str());
}
