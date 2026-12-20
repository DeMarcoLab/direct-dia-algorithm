#include "fastdia/mzml.hpp"

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "miniz.h"

namespace fastdia {

// ---------------------------------------------------------------- base64
std::string base64_encode(const unsigned char* d, size_t n) {
  static const char* t = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  std::string o;
  o.reserve((n + 2) / 3 * 4);
  size_t i = 0;
  for (; i + 2 < n; i += 3) {
    const unsigned v = (d[i] << 16) | (d[i + 1] << 8) | d[i + 2];
    o += t[v >> 18]; o += t[(v >> 12) & 63]; o += t[(v >> 6) & 63]; o += t[v & 63];
  }
  if (i + 1 == n) {
    const unsigned v = d[i] << 16;
    o += t[v >> 18]; o += t[(v >> 12) & 63]; o += "==";
  } else if (i + 2 == n) {
    const unsigned v = (d[i] << 16) | (d[i + 1] << 8);
    o += t[v >> 18]; o += t[(v >> 12) & 63]; o += t[(v >> 6) & 63]; o += '=';
  }
  return o;
}

std::string base64_decode(const char* s, size_t n) {
  static int8_t lut[256];
  static bool init = false;
  if (!init) {
    std::memset(lut, -1, sizeof lut);
    const char* t = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    for (int k = 0; k < 64; ++k) lut[static_cast<unsigned char>(t[k])] = static_cast<int8_t>(k);
    init = true;
  }
  std::string o;
  o.reserve(n / 4 * 3);
  unsigned v = 0;
  int bits = 0;
  for (size_t i = 0; i < n; ++i) {
    const int x = lut[static_cast<unsigned char>(s[i])];
    if (x < 0) continue;  // whitespace, '='
    v = (v << 6) | static_cast<unsigned>(x);
    bits += 6;
    if (bits >= 8) {
      bits -= 8;
      o += static_cast<char>((v >> bits) & 0xFF);
    }
  }
  return o;
}

// ---------------------------------------------------------------- parsing helpers
namespace {

struct CvParam {
  std::string accession, value, unit;
};

std::string attr(const std::string& s, size_t tag_begin, size_t tag_end, const char* name) {
  const std::string key = std::string(" ") + name + "=\"";
  const size_t a = s.find(key, tag_begin);
  if (a == std::string::npos || a >= tag_end) return {};
  const size_t v = a + key.size();
  const size_t e = s.find('"', v);
  return s.substr(v, e - v);
}

// All cvParams in [a, b).
std::vector<CvParam> cv_params(const std::string& s, size_t a, size_t b) {
  std::vector<CvParam> out;
  for (size_t p = s.find("<cvParam", a); p != std::string::npos && p < b; p = s.find("<cvParam", p + 8)) {
    const size_t e = s.find('>', p);
    out.push_back({attr(s, p, e, "accession"), attr(s, p, e, "value"), attr(s, p, e, "unitName")});
  }
  return out;
}

const CvParam* find_cv(const std::vector<CvParam>& v, const char* acc) {
  for (const auto& c : v)
    if (c.accession == acc) return &c;
  return nullptr;
}

std::vector<double> decode_array(const std::string& s, size_t a, size_t b, size_t expected) {
  const size_t bin = s.find("<binary>", a);
  const size_t bin_end = s.find("</binary>", a);
  const auto cv = cv_params(s, a, bin == std::string::npos || bin > b ? b : bin);
  if (find_cv(cv, "MS:1002312") || find_cv(cv, "MS:1002313") || find_cv(cv, "MS:1002314") ||
      find_cv(cv, "MS:1002746") || find_cv(cv, "MS:1002747") || find_cv(cv, "MS:1002748"))
    throw std::runtime_error("mzML uses MS-Numpress compression; convert again without --numpress options");
  const bool f64 = find_cv(cv, "MS:1000523") != nullptr;
  const bool f32 = find_cv(cv, "MS:1000521") != nullptr;
  if (!f64 && !f32) throw std::runtime_error("mzML binary array: unsupported number type");
  const bool zlib = find_cv(cv, "MS:1000574") != nullptr;
  std::vector<double> out;
  if (bin == std::string::npos || bin > b || bin_end > b) return out;  // empty <binary/>
  std::string raw = base64_decode(s.data() + bin + 8, bin_end - bin - 8);
  if (zlib && !raw.empty()) {
    const size_t want = expected * (f64 ? 8 : 4);
    std::string dec(want, '\0');
    mz_ulong len = static_cast<mz_ulong>(want);
    const int rc = mz_uncompress(reinterpret_cast<unsigned char*>(&dec[0]), &len,
                                 reinterpret_cast<const unsigned char*>(raw.data()), static_cast<mz_ulong>(raw.size()));
    if (rc != MZ_OK) throw std::runtime_error("mzML: zlib decompression failed");
    dec.resize(len);
    raw.swap(dec);
  }
  const size_t w = f64 ? 8 : 4;
  const size_t n = raw.size() / w;
  out.resize(n);
  // mzML binary data is little-endian; all supported platforms are little-endian.
  for (size_t i = 0; i < n; ++i) {
    if (f64) { double v; std::memcpy(&v, raw.data() + i * 8, 8); out[i] = v; }
    else { float v; std::memcpy(&v, raw.data() + i * 4, 4); out[i] = v; }
  }
  return out;
}

}  // namespace

namespace {

struct ParsedSpectrum {
  int level = 0;  // 0: skipped (not MS1/MS2)
  double rt = 0, lo = 0, hi = 0;
  std::vector<float> mz, in;
};

// One <spectrum> element, [a, b) in s.
ParsedSpectrum parse_spectrum(const std::string& s, size_t a, size_t b) {
  ParsedSpectrum sp;
  const size_t tag_end = s.find('>', a);
  const size_t expected = static_cast<size_t>(std::atoll(attr(s, a, tag_end, "defaultArrayLength").c_str()));
  // spectrum-level params (before the first binaryDataArrayList / precursorList)
  const size_t first_array = s.find("<binaryDataArrayList", a);
  const auto cv = cv_params(s, a, std::min(b, first_array));
  const CvParam* lvl = find_cv(cv, "MS:1000511");
  const int level = lvl ? std::atoi(lvl->value.c_str()) : 0;
  if (level != 1 && level != 2) return sp;
  if (find_cv(cv, "MS:1000128"))
    throw std::runtime_error("mzML has profile spectra; convert with peak picking (msconvert --filter \"peakPicking vendor msLevel=1-\")");
  const CvParam* st = find_cv(cv, "MS:1000016");
  if (!st) throw std::runtime_error("mzML spectrum without scan start time");
  sp.rt = std::atof(st->value.c_str());
  if (st->unit == "second") sp.rt /= 60.0;  // otherwise minutes
  if (level == 2) {
    const size_t iw = s.find("<isolationWindow", a);
    if (iw == std::string::npos || iw > b) throw std::runtime_error("mzML MS2 spectrum without isolation window");
    const size_t iwe = s.find("</isolationWindow>", iw);
    const auto icv = cv_params(s, iw, iwe);
    const CvParam* t = find_cv(icv, "MS:1000827");
    const CvParam* l = find_cv(icv, "MS:1000828");
    const CvParam* u = find_cv(icv, "MS:1000829");
    if (!t) throw std::runtime_error("mzML isolation window without target m/z");
    const double target = std::atof(t->value.c_str());
    sp.lo = target - (l ? std::atof(l->value.c_str()) : 0.0);
    sp.hi = target + (u ? std::atof(u->value.c_str()) : 0.0);
  }
  std::vector<double> mzs, ints;
  for (size_t p = s.find("<binaryDataArray ", a); p != std::string::npos && p < b;
       p = s.find("<binaryDataArray ", p + 16)) {
    const size_t pe = s.find("</binaryDataArray>", p);
    const auto acv = cv_params(s, p, s.find("<binary", p + 16));
    if (find_cv(acv, "MS:1000514")) mzs = decode_array(s, p, pe, expected);
    else if (find_cv(acv, "MS:1000515")) ints = decode_array(s, p, pe, expected);
  }
  if (mzs.size() != ints.size()) throw std::runtime_error("mzML: m/z and intensity arrays differ in length");
  // mzML stores 64-bit values; the index keeps 32-bit floats (enough for ppm-level m/z).
  sp.mz.resize(mzs.size());
  sp.in.resize(ints.size());
  for (size_t i = 0; i < mzs.size(); ++i) sp.mz[i] = static_cast<float>(mzs[i]);
  for (size_t i = 0; i < ints.size(); ++i) sp.in[i] = static_cast<float>(ints[i]);
  sp.level = level;
  return sp;
}

}  // namespace

// Spectra are located in one pass, then decoded in parallel (base64 + zlib dominate), in blocks
// so memory stays bounded, and added to the run in file order.
RawRun parse_mzml(const std::string& s, const std::string& name) {
  RawRun run;
  run.name = name;
  std::vector<std::pair<size_t, size_t>> spans;
  for (size_t pos = 0;;) {
    const size_t a = s.find("<spectrum ", pos);
    if (a == std::string::npos) break;
    const size_t b = s.find("</spectrum>", a);
    if (b == std::string::npos) throw std::runtime_error("mzML: unterminated <spectrum>");
    spans.emplace_back(a, b);
    pos = b + 11;
  }
  const int64_t n = static_cast<int64_t>(spans.size()), block = 4096;
  std::vector<ParsedSpectrum> parsed;
  for (int64_t s0 = 0; s0 < n; s0 += block) {
    const int64_t s1 = std::min(n, s0 + block);
    parsed.assign(s1 - s0, ParsedSpectrum{});
    std::string error;
#pragma omp parallel for schedule(dynamic, 16)
    for (int64_t k = s0; k < s1; ++k) {
      try {
        parsed[k - s0] = parse_spectrum(s, spans[k].first, spans[k].second);
      } catch (const std::exception& e) {
#pragma omp critical(mzml_error)
        if (error.empty()) error = e.what();
      }
    }
    if (!error.empty()) throw std::runtime_error(error);
    for (auto& sp : parsed)
      if (sp.level) run.add_spectrum(sp.level, sp.rt, sp.lo, sp.hi, sp.mz, sp.in);
  }
  if (run.n_spectra() == 0) throw std::runtime_error("no MS1/MS2 spectra found in " + name);
  return run;
}

RawRun read_mzml(const std::string& path) {
  std::ifstream f(path, std::ios::binary | std::ios::ate);
  if (!f) throw std::runtime_error("cannot open " + path);
  std::string data(static_cast<size_t>(f.tellg()), '\0');
  f.seekg(0);
  if (!f.read(&data[0], static_cast<std::streamsize>(data.size()))) throw std::runtime_error("cannot read " + path);
  std::string name = path;
  const size_t slash = name.find_last_of("/\\");
  if (slash != std::string::npos) name = name.substr(slash + 1);
  const size_t dot = name.rfind(".mzML");
  if (dot != std::string::npos) name = name.substr(0, dot);
  return parse_mzml(data, name);
}

// ---------------------------------------------------------------- writing
namespace {

std::string encode_floats(const std::vector<float>& v, bool compress) {
  const auto* p = reinterpret_cast<const unsigned char*>(v.data());
  const size_t n = v.size() * 4;
  if (!compress || n == 0) return base64_encode(p, n);
  mz_ulong len = mz_compressBound(static_cast<mz_ulong>(n));
  std::vector<unsigned char> out(len);
  if (mz_compress(out.data(), &len, p, static_cast<mz_ulong>(n)) != MZ_OK) throw std::runtime_error("zlib compression failed");
  return base64_encode(out.data(), len);
}

}  // namespace

std::string mzml_string(const RawRun& r, bool compress) {
  std::ostringstream o;
  o.precision(10);
  const char* comp = compress ? R"(<cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>)"
                              : R"(<cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>)";
  o << R"(<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <cvList count="2">
    <cv id="MS" fullName="Proteomics Standards Initiative Mass Spectrometry Ontology" URI="https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo"/>
    <cv id="UO" fullName="Unit Ontology" URI="https://raw.githubusercontent.com/bio-ontology-research-group/unit-ontology/master/unit.obo"/>
  </cvList>
  <fileDescription><fileContent>
    <cvParam cvRef="MS" accession="MS:1000579" name="MS1 spectrum" value=""/>
    <cvParam cvRef="MS" accession="MS:1000580" name="MSn spectrum" value=""/>
  </fileContent></fileDescription>
  <softwareList count="1"><software id="fastdia" version="0.0.1"><cvParam cvRef="MS" accession="MS:1000799" name="custom unreleased software tool" value="fastdia"/></software></softwareList>
  <instrumentConfigurationList count="1"><instrumentConfiguration id="IC1"><cvParam cvRef="MS" accession="MS:1000031" name="instrument model" value=""/></instrumentConfiguration></instrumentConfigurationList>
  <dataProcessingList count="1"><dataProcessing id="dp"><processingMethod order="0" softwareRef="fastdia"><cvParam cvRef="MS" accession="MS:1000035" name="peak picking" value=""/></processingMethod></dataProcessing></dataProcessingList>
  <run id=")" << r.name << R"(" defaultInstrumentConfigurationRef="IC1">
    <spectrumList count=")" << r.n_spectra() << R"(" defaultDataProcessingRef="dp">
)";
  std::vector<float> mz, in;
  for (int64_t s = 0; s < r.n_spectra(); ++s) {
    const int64_t a = r.peak_offsets[s], b = r.peak_offsets[s + 1];
    mz.assign(r.mz.begin() + a, r.mz.begin() + b);
    in.assign(r.intensity.begin() + a, r.intensity.begin() + b);
    const std::string emz = encode_floats(mz, compress), ein = encode_floats(in, compress);
    o << "      <spectrum index=\"" << s << "\" id=\"scan=" << s + 1 << "\" defaultArrayLength=\"" << (b - a) << "\">\n"
      << "        <cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"" << int(r.ms_level[s]) << "\"/>\n"
      << "        <cvParam cvRef=\"MS\" accession=\"" << (r.ms_level[s] == 1 ? "MS:1000579\" name=\"MS1 spectrum" : "MS:1000580\" name=\"MSn spectrum")
      << "\" value=\"\"/>\n"
      << "        <cvParam cvRef=\"MS\" accession=\"MS:1000127\" name=\"centroid spectrum\" value=\"\"/>\n"
      << "        <scanList count=\"1\"><cvParam cvRef=\"MS\" accession=\"MS:1000795\" name=\"no combination\" value=\"\"/>"
      << "<scan><cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"" << r.rt[s]
      << "\" unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"/></scan></scanList>\n";
    if (r.ms_level[s] == 2) {
      const double target = 0.5 * (r.iso_lo[s] + r.iso_hi[s]), half = 0.5 * (r.iso_hi[s] - r.iso_lo[s]);
      o << "        <precursorList count=\"1\"><precursor><isolationWindow>"
        << "<cvParam cvRef=\"MS\" accession=\"MS:1000827\" name=\"isolation window target m/z\" value=\"" << target << "\"/>"
        << "<cvParam cvRef=\"MS\" accession=\"MS:1000828\" name=\"isolation window lower offset\" value=\"" << half << "\"/>"
        << "<cvParam cvRef=\"MS\" accession=\"MS:1000829\" name=\"isolation window upper offset\" value=\"" << half << "\"/>"
        << "</isolationWindow><selectedIonList count=\"1\"><selectedIon><cvParam cvRef=\"MS\" accession=\"MS:1000744\" name=\"selected ion m/z\" value=\""
        << target << "\"/></selectedIon></selectedIonList><activation><cvParam cvRef=\"MS\" accession=\"MS:1000422\" name=\"beam-type collision-induced dissociation\" value=\"\"/></activation></precursor></precursorList>\n";
    }
    auto arr = [&](const char* acc, const char* nm, const std::string& data) {
      o << "          <binaryDataArray encodedLength=\"" << data.size() << "\">"
        << "<cvParam cvRef=\"MS\" accession=\"MS:1000521\" name=\"32-bit float\" value=\"\"/>" << comp
        << "<cvParam cvRef=\"MS\" accession=\"" << acc << "\" name=\"" << nm << "\" value=\"\"/>"
        << "<binary>" << data << "</binary></binaryDataArray>\n";
    };
    o << "        <binaryDataArrayList count=\"2\">\n";
    arr("MS:1000514", "m/z array", emz);
    arr("MS:1000515", "intensity array", ein);
    o << "        </binaryDataArrayList>\n      </spectrum>\n";
  }
  o << "    </spectrumList>\n  </run>\n</mzML>\n";
  return o.str();
}

void write_mzml(const std::string& path, const RawRun& run, bool compress) {
  std::ofstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot write " + path);
  f << mzml_string(run, compress);
}

}  // namespace fastdia
