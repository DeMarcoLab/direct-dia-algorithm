#include "fastdia/convert.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "fastdia/mzml.hpp"
#include "fastdia/platform.hpp"
#include "fastdia/thermo_raw.hpp"
#include "miniz.h"

namespace fs = std::filesystem;

namespace fastdia {
namespace {

// ---------------------------------------------------------------- SHA-1 (the checksum at the end of an indexed mzML)
class Sha1 {
 public:
  void update(const char* data, size_t n) {
    size_ += n;
    while (n > 0) {
      const size_t k = std::min(n, sizeof block_ - used_);
      std::memcpy(block_ + used_, data, k);
      used_ += k;
      data += k;
      n -= k;
      if (used_ == sizeof block_) { mix(); used_ = 0; }
    }
  }
  std::string hex() {
    const uint64_t bits = size_ * 8;
    const char one = '\x80', zero = '\0';
    update(&one, 1);
    while (used_ != 56) update(&zero, 1);
    char length[8];
    for (int i = 0; i < 8; ++i) length[i] = static_cast<char>(bits >> (56 - 8 * i));
    update(length, 8);
    std::string s;
    for (uint32_t h : h_) {
      char b[9];
      std::snprintf(b, sizeof b, "%08x", static_cast<unsigned>(h));
      s += b;
    }
    return s;
  }

 private:
  static uint32_t rotl(uint32_t x, int k) { return (x << k) | (x >> (32 - k)); }
  void mix() {
    uint32_t w[80];
    for (int i = 0; i < 16; ++i)
      w[i] = uint32_t{block_[4 * i]} << 24 | uint32_t{block_[4 * i + 1]} << 16 | uint32_t{block_[4 * i + 2]} << 8 |
             uint32_t{block_[4 * i + 3]};
    for (int i = 16; i < 80; ++i) w[i] = rotl(w[i - 3] ^ w[i - 8] ^ w[i - 14] ^ w[i - 16], 1);
    uint32_t a = h_[0], b = h_[1], c = h_[2], d = h_[3], e = h_[4];
    for (int i = 0; i < 80; ++i) {
      uint32_t f, k;
      if (i < 20) { f = (b & c) | (~b & d); k = 0x5A827999; }
      else if (i < 40) { f = b ^ c ^ d; k = 0x6ED9EBA1; }
      else if (i < 60) { f = (b & c) | (b & d) | (c & d); k = 0x8F1BBCDC; }
      else { f = b ^ c ^ d; k = 0xCA62C1D6; }
      const uint32_t t = rotl(a, 5) + f + e + k + w[i];
      e = d; d = c; c = rotl(b, 30); b = a; a = t;
    }
    h_[0] += a; h_[1] += b; h_[2] += c; h_[3] += d; h_[4] += e;
  }
  std::array<uint32_t, 5> h_{{0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0}};
  unsigned char block_[64];
  size_t used_ = 0;
  uint64_t size_ = 0;
};

// ---------------------------------------------------------------- XML and vocabulary
std::string xml(const std::string& s) {
  std::string o;
  for (char c : s) {
    if (c == '&') o += "&amp;";
    else if (c == '<') o += "&lt;";
    else if (c == '>') o += "&gt;";
    else if (c == '"') o += "&quot;";
    else if (static_cast<unsigned char>(c) >= 0x20) o += c;
  }
  return o;
}

struct Term {
  const char* accession;
  const char* name;
};

std::string cv(Term t, const std::string& value = "", const char* unit = "") {
  const std::string cvref = std::string(t.accession).substr(0, 2);
  return std::string("<cvParam cvRef=\"") + cvref + "\" accession=\"" + t.accession + "\" name=\"" + t.name +
         "\" value=\"" + xml(value) + "\"" + unit + "/>";
}

const char* const kMz = " unitCvRef=\"MS\" unitAccession=\"MS:1000040\" unitName=\"m/z\"";
const char* const kCounts = " unitCvRef=\"MS\" unitAccession=\"MS:1000131\" unitName=\"number of detector counts\"";
const char* const kMinute = " unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"";
const char* const kMillisecond = " unitCvRef=\"UO\" unitAccession=\"UO:0000028\" unitName=\"millisecond\"";
const char* const kElectronvolt = " unitCvRef=\"UO\" unitAccession=\"UO:0000266\" unitName=\"electronvolt\"";

using Table = std::vector<std::pair<const char*, Term>>;

Term lookup(const Table& table, const std::string& key, Term other) {
  for (const auto& e : table)
    if (key == e.first) return e.second;
  return other;
}

// The mappings from Thermo's names to the PSI-MS vocabulary follow ThermoRawFileParser (Writer/OntologyMapping.cs,
// compomics, Apache-2.0, see NOTICE), for the instruments that record DIA data.
Term model_term(std::string model) {
  for (char& c : model) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  static const Table models = {
      {"LTQ FT", {"MS:1000448", "LTQ FT"}},
      {"LTQ FT ULTRA", {"MS:1000557", "LTQ FT Ultra"}},
      {"LTQ ORBITRAP", {"MS:1000449", "LTQ Orbitrap"}},
      {"LTQ ORBITRAP XL", {"MS:1000556", "LTQ Orbitrap XL"}},
      {"ORBITRAP VELOS", {"MS:1001742", "LTQ Orbitrap Velos"}},
      {"ORBITRAP VELOS PRO", {"MS:1003096", "Orbitrap Velos Pro"}},
      {"ORBITRAP ELITE", {"MS:1001910", "Orbitrap Elite"}},
      {"ORBITRAP FUSION", {"MS:1002416", "Orbitrap Fusion"}},
      {"ORBITRAP FUSION LUMOS", {"MS:1002732", "Orbitrap Fusion Lumos"}},
      {"ORBITRAP ECLIPSE", {"MS:1003029", "Orbitrap Eclipse"}},
      {"ORBITRAP ASCEND", {"MS:1003356", "Orbitrap Ascend"}},
      {"ORBITRAP ID-X", {"MS:1003112", "Orbitrap ID-X"}},
      {"ORBITRAP EXPLORIS 120", {"MS:1003095", "Orbitrap Exploris 120"}},
      {"ORBITRAP EXPLORIS 240", {"MS:1003094", "Orbitrap Exploris 240"}},
      {"ORBITRAP EXPLORIS 480", {"MS:1003028", "Orbitrap Exploris 480"}},
      {"ORBITRAP ASTRAL", {"MS:1003378", "Orbitrap Astral"}},
      {"EXACTIVE", {"MS:1000649", "Exactive"}},
      {"EXACTIVE PLUS", {"MS:1002526", "Exactive Plus"}},
      {"Q EXACTIVE", {"MS:1001911", "Q Exactive"}},
      {"Q EXACTIVE PLUS", {"MS:1002634", "Q Exactive Plus"}},
      {"Q EXACTIVE HF", {"MS:1002523", "Q Exactive HF"}},
      {"Q EXACTIVE HF-X", {"MS:1002877", "Q Exactive HF-X"}},
  };
  // The longest name contained in the instrument's own ("Q Exactive Plus Orbitrap", "Orbitrap Astral Zoom").
  Term best{"MS:1000483", "Thermo Fisher Scientific instrument model"};
  size_t length = 0;
  for (const auto& e : models) {
    const std::string key = e.first;
    if (key.size() > length && model.find(key) != std::string::npos) { best = e.second; length = key.size(); }
  }
  return best;
}

const Table kSources = {{"ElectroSpray", {"MS:1000073", "electrospray ionization"}},
                        {"NanoSpray", {"MS:1000398", "nanoelectrospray"}},
                        {"CardNanoSprayIonization", {"MS:1000398", "nanoelectrospray"}}};
const Table kAnalyzers = {{"MassAnalyzerFTMS", {"MS:1000484", "orbitrap"}},
                          {"MassAnalyzerITMS", {"MS:1000264", "ion trap"}},
                          {"MassAnalyzerASTMS", {"MS:1003379", "asymmetric track lossless time-of-flight analyzer"}},
                          {"MassAnalyzerTOFMS", {"MS:1000084", "time-of-flight"}},
                          {"MassAnalyzerTQMS", {"MS:1000081", "quadrupole"}},
                          {"MassAnalyzerSQMS", {"MS:1000081", "quadrupole"}}};
const Table kDetectors = {{"MassAnalyzerFTMS", {"MS:1000624", "inductive detector"}},
                          {"MassAnalyzerASTMS", {"MS:1000108", "conversion dynode electron multiplier"}}};
const Table kActivations = {
    {"HigherEnergyCollisionalDissociation", {"MS:1000422", "beam-type collision-induced dissociation"}},
    {"CollisionInducedDissociation", {"MS:1000133", "collision-induced dissociation"}},
    {"ElectronTransferDissociation", {"MS:1000598", "electron transfer dissociation"}},
    {"ElectronCaptureDissociation", {"MS:1000250", "electron capture dissociation"}},
    {"UltraVioletPhotoDissociation", {"MS:1003246", "ultraviolet photodissociation"}},
    {"MultiPhotonDissociation", {"MS:1000262", "infrared multiphoton dissociation"}},
    {"PQD", {"MS:1000599", "pulsed q dissociation"}}};

// ---------------------------------------------------------------- the helper's stream
// "key<tab>value" lines, in order; a key may repeat.
class Text {
 public:
  explicit Text(const std::string& lines) {
    for (size_t a = 0; a < lines.size();) {
      const size_t e = std::min(lines.find('\n', a), lines.size()), t = lines.find('\t', a);
      if (t < e) items_.emplace_back(lines.substr(a, t - a), lines.substr(t + 1, e - t - 1));
      a = e + 1;
    }
  }
  bool has(const char* key) const { return find(key) != nullptr; }
  std::string operator[](const char* key) const {
    const std::string* v = find(key);
    return v ? *v : "";
  }
  std::vector<std::string> all(const char* key) const {
    std::vector<std::string> out;
    for (const auto& i : items_)
      if (i.first == key) out.push_back(i.second);
    return out;
  }

 private:
  const std::string* find(const char* key) const {
    for (const auto& i : items_)
      if (i.first == key) return &i.second;
    return nullptr;
  }
  std::vector<std::pair<std::string, std::string>> items_;
};

struct Spectrum {
  int level = 0;
  std::string text, scan, parent;  // parent: scan number of the last MS1 scan before, "" if none
  std::vector<double> mz, intensity;
};

std::string binary_array(const std::vector<double>& v, Term kind, const char* unit) {
  const auto* p = reinterpret_cast<const unsigned char*>(v.data());  // little-endian on every supported platform
  mz_ulong n = static_cast<mz_ulong>(v.size() * sizeof(double)), len = mz_compressBound(n);
  std::vector<unsigned char> z(len);
  static const unsigned char none = 0;
  if (mz_compress(z.data(), &len, n ? p : &none, n) != MZ_OK) throw std::runtime_error("zlib compression failed");
  const std::string data = base64_encode(z.data(), len);
  return "            <binaryDataArray encodedLength=\"" + std::to_string(data.size()) + "\">" + cv(kind, "", unit) +
         cv({"MS:1000523", "64-bit float"}) + cv({"MS:1000574", "zlib compression"}) + "<binary>" + data +
         "</binary></binaryDataArray>\n";
}

const char* const kScanId = "controllerType=0 controllerNumber=1 scan=";

// One <spectrum> element, without leading spaces.
std::string spectrum_xml(const Spectrum& s, int64_t index, const std::map<std::string, std::string>& configurations) {
  const Text t(s.text);
  const std::string parent = t.has("parent") ? t["parent"] : s.parent;
  std::string o = "<spectrum id=\"" + (kScanId + xml(s.scan)) + "\" index=\"" + std::to_string(index) +
                  "\" defaultArrayLength=\"" + std::to_string(s.mz.size()) + "\">\n";
  auto line = [&](int indent, const std::string& x) { o += std::string(static_cast<size_t>(indent), ' ') + x + "\n"; };
  auto param = [&](int indent, const char* key, Term term, const char* unit = "") {
    if (t.has(key)) line(indent, cv(term, t[key], unit));
  };
  line(10, s.level == 1 ? cv({"MS:1000579", "MS1 spectrum"}) : cv({"MS:1000580", "MSn spectrum"}));
  line(10, cv({"MS:1000511", "ms level"}, std::to_string(s.level)));
  if (t["polarity"] == "Positive") line(10, cv({"MS:1000130", "positive scan"}));
  if (t["polarity"] == "Negative") line(10, cv({"MS:1000129", "negative scan"}));
  param(10, "tic", {"MS:1000285", "total ion current"});
  param(10, "faims cv", {"MS:1001581", "FAIMS compensation voltage"});
  line(10, cv({"MS:1000127", "centroid spectrum"}));
  param(10, "base mz", {"MS:1000504", "base peak m/z"}, kMz);
  param(10, "base intensity", {"MS:1000505", "base peak intensity"}, kCounts);
  param(10, "first mz", {"MS:1000528", "lowest observed m/z"}, kMz);
  param(10, "last mz", {"MS:1000527", "highest observed m/z"}, kMz);
  line(10, "<scanList count=\"1\">");
  line(12, cv({"MS:1000795", "no combination"}));
  const auto ic = configurations.find(t["analyzer"]);
  line(12, "<scan instrumentConfigurationRef=\"" + (ic == configurations.end() ? "IC1" : ic->second) + "\">");
  param(14, "rt", {"MS:1000016", "scan start time"}, kMinute);
  param(14, "filter", {"MS:1000512", "filter string"});
  param(14, "injection time", {"MS:1000927", "ion injection time"}, kMillisecond);
  line(14, "<scanWindowList count=\"1\"><scanWindow>" + cv({"MS:1000501", "scan window lower limit"}, t["low"], kMz) +
               cv({"MS:1000500", "scan window upper limit"}, t["high"], kMz) + "</scanWindow></scanWindowList>");
  line(12, "</scan>");
  line(10, "</scanList>");
  if (s.level == 2) {
    line(10, "<precursorList count=\"1\">");
    line(12, parent.empty() ? "<precursor>" : "<precursor spectrumRef=\"" + (kScanId + xml(parent)) + "\">");
    line(14, "<isolationWindow>");
    param(16, "target", {"MS:1000827", "isolation window target m/z"}, kMz);
    param(16, "lower", {"MS:1000828", "isolation window lower offset"}, kMz);
    param(16, "upper", {"MS:1000829", "isolation window upper offset"}, kMz);
    line(14, "</isolationWindow>");
    line(14, "<selectedIonList count=\"1\"><selectedIon>");
    param(16, "ion", {"MS:1000744", "selected ion m/z"}, kMz);
    param(16, "charge", {"MS:1000041", "charge state"});
    line(14, "</selectedIon></selectedIonList>");
    line(14, "<activation>");
    param(16, "energy", {"MS:1000045", "collision energy"}, kElectronvolt);
    line(16, cv(lookup(kActivations, t["activation"], {"MS:1000044", "dissociation method"})));
    line(14, "</activation>");
    line(12, "</precursor>");
    line(10, "</precursorList>");
  }
  line(10, "<binaryDataArrayList count=\"2\">");
  o += binary_array(s.mz, {"MS:1000514", "m/z array"}, kMz);
  o += binary_array(s.intensity, {"MS:1000515", "intensity array"}, kCounts);
  line(10, "</binaryDataArrayList>");
  return o + "        </spectrum>\n";
}

// A valid XML identifier (NCName) from a file name.
std::string identifier(const std::string& name) {
  std::string o;
  for (char c : name) o += std::isalnum(static_cast<unsigned char>(c)) || c == '.' || c == '-' ? c : '_';
  return o.empty() || !std::isalpha(static_cast<unsigned char>(o[0])) ? "_" + o : o;
}

// Everything before the list of spectra; fills in the instrument configuration of each mass analyzer.
std::string header_xml(const Text& run, const std::string& version,
                       std::map<std::string, std::string>& configurations) {
  const std::string file = run["name"], stem = file.substr(0, file.rfind('.'));
  std::string folder = run["folder"];
  std::replace(folder.begin(), folder.end(), '\\', '/');
  const Term model = model_term(run["model"]);
  std::string o = R"(<?xml version="1.0" encoding="utf-8"?>
<indexedmzML xmlns="http://psi.hupo.org/ms/mzml" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="http://psi.hupo.org/ms/mzml http://psidev.info/files/ms/mzML/xsd/mzML1.1.2_idx.xsd">
  <mzML xmlns="http://psi.hupo.org/ms/mzml" xsi:schemaLocation="http://psi.hupo.org/ms/mzml http://psidev.info/files/ms/mzML/xsd/mzML1.1.0.xsd" version="1.1.0" id=")" +
                  xml(stem) + R"(">
    <cvList count="2">
      <cv id="MS" fullName="Proteomics Standards Initiative Mass Spectrometry Ontology" URI="https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo"/>
      <cv id="UO" fullName="Unit Ontology" URI="https://raw.githubusercontent.com/bio-ontology-research-group/unit-ontology/master/unit.obo"/>
    </cvList>
    <fileDescription>
      <fileContent>)" + cv({"MS:1000579", "MS1 spectrum"}) + cv({"MS:1000580", "MSn spectrum"}) + R"(</fileContent>
      <sourceFileList count="1">
        <sourceFile id="RAW1" name=")" + xml(file) + "\" location=\"file:///" + xml(folder) + "\">" +
                  cv({"MS:1000768", "Thermo nativeID format"}) + cv({"MS:1000563", "Thermo RAW format"}) +
                  cv({"MS:1000569", "SHA-1"}, run["sha1"]) + R"(</sourceFile>
      </sourceFileList>
    </fileDescription>
    <referenceableParamGroupList count="1">
      <referenceableParamGroup id="commonInstrumentParams">)" + cv(model) +
                  cv({"MS:1000529", "instrument serial number"}, run["serial"]) + R"(</referenceableParamGroup>
    </referenceableParamGroupList>
    <softwareList count="1">
      <software id="fastdia" version=")" + xml(version) + "\">" +
                  cv({"MS:1000799", "custom unreleased software tool"}, "fastdia") + R"(</software>
    </softwareList>
)";
  std::vector<std::string> analyzers = run.all("analyzer"), sources = run.all("source");
  if (analyzers.empty()) analyzers.push_back("");
  if (sources.empty()) sources.push_back("");
  const bool icr = std::string(model.name).rfind("LTQ FT", 0) == 0;  // its FTMS is an ICR cell, not an orbitrap
  o += "    <instrumentConfigurationList count=\"" + std::to_string(analyzers.size()) + "\">\n";
  for (size_t i = 0; i < analyzers.size(); ++i) {
    const std::string id = "IC" + std::to_string(i + 1);
    configurations.emplace(analyzers[i], id);
    Term analyzer = lookup(kAnalyzers, analyzers[i], {"MS:1000443", "mass analyzer type"});
    if (icr && analyzers[i] == "MassAnalyzerFTMS")
      analyzer = {"MS:1000079", "fourier transform ion cyclotron resonance mass spectrometer"};
    o += "      <instrumentConfiguration id=\"" + id +
         "\"><referenceableParamGroupRef ref=\"commonInstrumentParams\"/><componentList count=\"3\"><source order=\"1\">";
    std::set<std::string> seen;
    for (const auto& s : sources) {
      const Term term = lookup(kSources, s, {"MS:1000008", "ionization type"});
      if (seen.insert(term.accession).second) o += cv(term);
    }
    o += "</source><analyzer order=\"2\">" + cv(analyzer) + "</analyzer><detector order=\"3\">" +
         cv(lookup(kDetectors, analyzers[i], {"MS:1000253", "electron multiplier"})) +
         "</detector></componentList></instrumentConfiguration>\n";
  }
  o += R"(    </instrumentConfigurationList>
    <dataProcessingList count="1">
      <dataProcessing id="conversion"><processingMethod order="0" softwareRef="fastdia">)" +
       cv({"MS:1000544", "Conversion to mzML"}) + cv({"MS:1000035", "peak picking"}) +
       "</processingMethod></dataProcessing>\n    </dataProcessingList>\n    <run id=\"" + xml(identifier(stem)) +
       "\" defaultInstrumentConfigurationRef=\"IC1\" defaultSourceFileRef=\"RAW1\"" +
       (run.has("start") ? " startTimeStamp=\"" + xml(run["start"]) + "\"" : "") + ">\n";
  return o;
}

}  // namespace

std::string sha1_hex(const std::string& data) {
  Sha1 h;
  h.update(data.data(), data.size());
  return h.hex();
}

int64_t write_indexed_mzml(const std::function<bool(void*, size_t)>& read, const std::string& source,
                           const std::string& version, std::ostream& out) {
  auto need = [&](void* p, size_t n) {
    if (n && !read(p, n)) throw std::runtime_error("the spectra of " + source + " ended early");
  };
  auto need_int = [&] {
    int32_t v = 0;
    need(&v, sizeof v);
    if (v < 0) throw std::runtime_error("damaged spectrum in the stream of " + source);
    return v;
  };
  auto need_text = [&] {
    std::string s(static_cast<size_t>(need_int()), '\0');
    need(&s[0], s.size());
    return s;
  };
  Sha1 sha;
  int64_t written = 0;  // bytes
  auto put = [&](const std::string& s) {
    out.write(s.data(), static_cast<std::streamsize>(s.size()));
    if (!out) throw std::runtime_error("cannot write the mzML file (disk full?)");
    sha.update(s.data(), s.size());
    written += static_cast<int64_t>(s.size());
  };

  char magic[8];
  need(magic, sizeof magic);
  if (std::string(magic, sizeof magic) != "FDRAW002")
    throw std::runtime_error("fastdia-raw does not match this fastdia version (unknown stream format)");
  const Text run(need_text());
  std::map<std::string, std::string> configurations;  // mass analyzer -> instrument configuration
  put(header_xml(run, version, configurations));
  const int32_t total = std::atoi(run["spectra"].c_str());
  put("      <spectrumList count=\"" + std::to_string(total) + "\" defaultDataProcessingRef=\"conversion\">\n");

  std::vector<std::pair<std::string, int64_t>> offsets;  // scan number, byte position of its <spectrum>
  size_t per_block = 256;
#ifdef _OPENMP
  per_block = std::max<size_t>(per_block, 32 * static_cast<size_t>(omp_get_max_threads()));
#endif
  std::vector<Spectrum> block(per_block);
  std::vector<std::string> parts(per_block);
  std::string last_ms1;
  for (bool more = true; more;) {
    size_t n = 0;
    while (n < per_block) {
      Spectrum& s = block[n];
      s.level = need_int();
      if (s.level == 0) { more = false; break; }
      if (s.level > 2) throw std::runtime_error("damaged spectrum in the stream of " + source);
      s.text = need_text();
      s.scan = Text(s.text)["scan"];
      s.parent = last_ms1;
      if (s.level == 1) last_ms1 = s.scan;
      const size_t peaks = static_cast<size_t>(need_int());
      s.mz.resize(peaks);
      s.intensity.resize(peaks);
      need(s.mz.data(), peaks * sizeof(double));
      need(s.intensity.data(), peaks * sizeof(double));
      ++n;
    }
    const int64_t first = static_cast<int64_t>(offsets.size()), count = static_cast<int64_t>(n);
    std::string error;
#pragma omp parallel for schedule(dynamic, 4)
    for (int64_t k = 0; k < count; ++k) {
      try {
        parts[static_cast<size_t>(k)] = spectrum_xml(block[static_cast<size_t>(k)], first + k, configurations);
      } catch (const std::exception& e) {
#pragma omp critical(convert_error)
        error = e.what();
      }
    }
    if (!error.empty()) throw std::runtime_error(error);
    for (size_t k = 0; k < n; ++k) {
      offsets.emplace_back(block[k].scan, written + 8);
      put("        " + parts[k]);
    }
  }
  int64_t sent = 0;
  need(&sent, sizeof sent);
  const int64_t spectra = static_cast<int64_t>(offsets.size());
  if (sent != spectra || spectra != total) throw std::runtime_error("spectra are missing from the stream of " + source);
  if (spectra == 0) throw std::runtime_error("no MS1/MS2 spectra found in " + source);

  put("      </spectrumList>\n    </run>\n  </mzML>\n");
  const int64_t index_at = written + 2;
  std::string index = "  <indexList count=\"1\">\n    <index name=\"spectrum\">\n";
  for (const auto& o : offsets)
    index += "      <offset idRef=\"" + (kScanId + xml(o.first)) + "\">" + std::to_string(o.second) + "</offset>\n";
  put(index + "    </index>\n  </indexList>\n  <indexListOffset>" + std::to_string(index_at) +
      "</indexListOffset>\n  <fileChecksum>");
  out << sha.hex() << "</fileChecksum>\n</indexedmzML>\n";
  if (!out) throw std::runtime_error("cannot write the mzML file (disk full?)");
  return spectra;
}

namespace {

bool is_raw(const fs::path& p) {
  std::string e = p.extension().string();
  for (char& c : e) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return e == ".raw";
}

}  // namespace

std::vector<std::string> raw_files(const std::vector<std::string>& items) {
  std::vector<std::string> out;
  for (const auto& item : items) {
    std::vector<std::string> found;
    if (fs::is_directory(item)) {
      for (const auto& e : fs::directory_iterator(item))
        if (is_raw(e.path()) && e.is_regular_file()) found.push_back(e.path().string());
      if (found.empty()) throw std::runtime_error("no .raw files in the folder " + item);
      std::sort(found.begin(), found.end());
    } else if (!is_raw(item)) {
      throw std::runtime_error("not a Thermo .raw file: " + item);
    } else if (!fs::is_regular_file(item)) {
      throw std::runtime_error("file not found: " + item);
    } else {
      found.push_back(item);
    }
    for (const auto& f : found)
      if (std::find(out.begin(), out.end(), f) == out.end()) out.push_back(f);
  }
  return out;
}

std::string mzml_path(const std::string& raw, const std::string& out_dir) {
  fs::path p(raw);
  if (!out_dir.empty()) p = fs::path(out_dir) / p.filename();
  return p.replace_extension(".mzML").string();
}

int64_t convert_raw(const std::string& raw, const std::string& mzml, const std::string& version) {
  const std::string reader = raw_reader_path();
  if (reader.empty())
    throw std::runtime_error("converting Thermo .raw files needs the fastdia-raw helper, which the release packages "
                             "include (docs/install.md)");
  const std::string part = mzml + ".part";
  int threads = 1;
#ifdef _OPENMP
  threads = omp_get_max_threads();
#endif
  try {
    int64_t n = 0;
    {
      std::ofstream out(part, std::ios::binary);
      if (!out) throw std::runtime_error("cannot write " + part);
      ChildProcess child({reader, "--full", "--threads", std::to_string(threads), raw});
      n = write_indexed_mzml([&](void* p, size_t size) { return child.read(p, size); }, raw, version, out);
      const int code = child.wait();
      if (code != 0) throw std::runtime_error("fastdia-raw stopped with code " + std::to_string(code));
      out.close();
      if (!out) throw std::runtime_error("cannot write " + part + " (disk full?)");
    }
    fs::rename(part, mzml);
    return n;
  } catch (const std::exception& e) {
    std::error_code ignored;
    fs::remove(part, ignored);
    throw std::runtime_error("cannot convert " + raw + ": " + e.what());
  }
}

}  // namespace fastdia
