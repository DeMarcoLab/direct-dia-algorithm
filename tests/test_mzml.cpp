#include <cstring>

#include "check.hpp"
#include "fastdia/mzml.hpp"

using namespace fastdia;

TEST(base64_round_trip) {
  for (const char* s : {"", "a", "ab", "abc", "abcd", "hello world!"}) {
    const std::string e = base64_encode(reinterpret_cast<const unsigned char*>(s), std::strlen(s));
    CHECK(base64_decode(e.data(), e.size()) == s);
  }
  CHECK(base64_encode(reinterpret_cast<const unsigned char*>("Man"), 3) == "TWFu");
}

TEST(mzml_round_trip) {
  RawRun r;
  r.name = "t";
  r.add_spectrum(1, 0.5, 0, 0, {400.1f, 500.2f}, {10.f, 20.f});
  r.add_spectrum(2, 0.51, 400, 425, {200.5f, 300.25f, 700.125f}, {1.f, 2.f, 3.f});
  r.add_spectrum(2, 0.52, 425, 450, {}, {});
  for (bool z : {true, false}) {
    const RawRun b = parse_mzml(mzml_string(r, z), "t");
    CHECK(b.n_spectra() == 3);
    CHECK(b.ms_level[0] == 1 && b.ms_level[1] == 2);
    CHECK_NEAR(b.rt[1], 0.51, 1e-9);
    CHECK_NEAR(b.iso_lo[1], 400.0, 1e-9);
    CHECK_NEAR(b.iso_hi[2], 450.0, 1e-9);
    CHECK(b.peak_offsets[2] - b.peak_offsets[1] == 3);
    CHECK(b.mz[b.peak_offsets[1] + 2] == 700.125f);
    CHECK(b.intensity[b.peak_offsets[1] + 1] == 2.f);
    CHECK(b.peak_offsets[3] == b.peak_offsets[2]);
  }
}

TEST(mzml_seconds_and_numpress) {
  RawRun r;
  r.add_spectrum(2, 1.0, 400, 425, {200.f}, {1.f});
  std::string s = mzml_string(r, false);
  // seconds unit
  const std::string from = "value=\"1\" unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"";
  const size_t p = s.find(from);
  CHECK(p != std::string::npos);
  std::string sec = s;
  sec.replace(p, from.size(), "value=\"90\" unitCvRef=\"UO\" unitAccession=\"UO:0000010\" unitName=\"second\"");
  CHECK_NEAR(parse_mzml(sec, "x").rt[0], 1.5, 1e-9);
  // numpress is rejected with a helpful error
  std::string np = s;
  const size_t q = np.find("MS:1000576");
  np.replace(q, 10, "MS:1002312");
  bool threw = false;
  try { parse_mzml(np, "x"); } catch (const std::exception& e) { threw = std::strstr(e.what(), "Numpress") != nullptr; }
  CHECK(threw);
}
