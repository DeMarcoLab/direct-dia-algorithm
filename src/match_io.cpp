// Library-to-spectrum matching network (branch-optim): see match_io.hpp. Written fresh for fastdia.
#include "fastdia/match_io.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include "fastdia/mods.hpp"

namespace fastdia {

namespace {

constexpr double kC13 = 1.0033548;

std::vector<std::string> split_tabs(const std::string& line) {
  std::vector<std::string> out(1);
  for (char ch : line) {
    if (ch == '\t') out.emplace_back();
    else if (ch != '\r') out.back() += ch;
  }
  return out;
}

std::unordered_map<std::string, float> read_labels(const std::string& path) {
  std::unordered_map<std::string, float> m;
  if (path.empty()) return m;
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open labels " + path);
  std::string line;
  if (!std::getline(in, line)) throw std::runtime_error("labels " + path + " is empty");
  const auto head = split_tabs(line);
  int ci = -1, cr = -1;
  for (int k = 0; k < static_cast<int>(head.size()); ++k) {
    if (head[k] == "precursor_id") ci = k;
    if (head[k] == "rt") cr = k;
  }
  if (ci < 0 || cr < 0) throw std::runtime_error("labels " + path + " needs the columns precursor_id and rt");
  while (std::getline(in, line)) {
    const auto f = split_tabs(line);
    if (static_cast<int>(f.size()) <= std::max(ci, cr) || f[cr].empty()) continue;
    m[f[ci]] = std::stof(f[cr]);
  }
  return m;
}

// Peptides are compared with I = L, which mass spectra cannot tell apart.
std::string peptide_key(const std::string& seq) {
  std::string s = unmodified_sequence(seq);
  std::replace(s.begin(), s.end(), 'I', 'L');
  return s;
}

// A row is entrapment when all its proteins are foreign and the sample's own peptides do not include it.
std::vector<uint8_t> entrapment_rows(const Library& lib, const std::vector<std::string>& accessions) {
  std::vector<uint8_t> ent(lib.size(), 0);
  if (accessions.empty()) return ent;
  const std::unordered_set<std::string> foreign(accessions.begin(), accessions.end());
  std::vector<uint8_t> prot(lib.protein_names.size());
  for (size_t a = 0; a < prot.size(); ++a) prot[a] = foreign.count(uniprot_accession(lib.protein_names[a])) > 0;
  std::unordered_set<uint64_t> own;
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (lib.decoy[i]) continue;
    bool all = lib.prot_stop[i] > lib.prot_start[i];
    for (int64_t a = lib.prot_start[i]; a < lib.prot_stop[i]; ++a) all = all && prot[lib.prot_ids[a]];
    ent[i] = all;
    if (!all) own.insert(match_hash(peptide_key(lib.sequence[i])));
  }
  for (int64_t i = 0; i < lib.size(); ++i)
    if (ent[i] && own.count(match_hash(peptide_key(lib.sequence[i])))) ent[i] = 0;
  return ent;
}

uint16_t pack_intensity(float v) {
  return static_cast<uint16_t>(std::min(65535.0, std::round(1600.0 * std::log2(1.0 + std::max(0.f, v)))));
}

int8_t pack_ppm(double err_over_tol) {
  return static_cast<int8_t>(std::round(127.0 * std::clamp(err_over_tol, -1.0, 1.0)));
}

}  // namespace

uint64_t match_hash(const std::string& s) {
  uint64_t h = 1469598103934665603ull;
  for (unsigned char ch : s) { h ^= ch; h *= 1099511628211ull; }
  h ^= h >> 33; h *= 0xff51afd7ed558ccdull;
  h ^= h >> 33; h *= 0xc4ceb9fe1a85ec53ull;
  return h ^ (h >> 33);
}

int64_t match_peptides(const Library& lib, const std::string& path) {
  std::vector<uint64_t> h;
  for (int64_t i = 0; i < lib.size(); ++i)
    if (!lib.decoy[i]) h.push_back(match_hash(peptide_key(lib.sequence[i])));
  std::sort(h.begin(), h.end());
  h.erase(std::unique(h.begin(), h.end()), h.end());
  std::ofstream o(path, std::ios::binary);
  o.write(reinterpret_cast<const char*>(h.data()), static_cast<std::streamsize>(h.size() * sizeof(uint64_t)));
  if (!o) throw std::runtime_error("cannot write " + path);
  return static_cast<int64_t>(h.size());
}

int64_t match_extract(const Library& lib, const DiaRun& run, const SearchParams& sp, const MatchExtractParams& p,
                      const std::string& prefix) {
  if (lib.frag_type.size() != lib.frag_mz.size() || lib.frag_charge.size() != lib.frag_mz.size() ||
      lib.frag_num.size() != lib.frag_mz.size())
    throw std::runtime_error("the library has no fragment types, ion numbers or charges");
  const Calibration cal = calibrate(lib, run, sp);
  if (cal.rt_tol > 1e8)
    throw std::runtime_error(run.name + ": calibration found too few peptides (wrong library, or a failed run?)");
  const auto labels = read_labels(p.labels);
  const auto ent = entrapment_rows(lib, p.entrapment_accessions);
  const int64_t n = lib.size();

  std::vector<float> label_rt(n, std::numeric_limits<float>::quiet_NaN());
  int64_t n_label = 0;
  if (!labels.empty())
    for (int64_t i = 0; i < n; ++i) {
      if (lib.decoy[i]) continue;
      const auto it = labels.find(diann_style(lib.sequence[i]) + std::to_string(int(lib.charge[i])));
      if (it != labels.end()) { label_rt[i] = it->second; ++n_label; }
    }

  QueryArrays qa = make_queries(lib, run, cal);
  if (p.train)  // unlabelled targets may be real peptides nobody reported: they are never examples of right or wrong
    for (int64_t i = 0; i < n; ++i)
      if (!lib.decoy[i] && (ent[i] || (std::isnan(label_rt[i]) && p.unlabelled <= 0))) qa.window[i] = -1;
  const Queries q = qa.view(lib);
  SelectionParams sel = sp.selection;
  sel.n_candidates = p.n_candidates;
  sel.top_f = kMatchFrag;
  sel.ppm = cal.ppm_tol;
  sel.ppm_offset = cal.ppm_offset;
  const Candidates c = select_candidates(run.ms2, q, sel);
  const int64_t nc = static_cast<int64_t>(c.query.size());

  std::vector<uint8_t> use(n, 1);
  if (p.train) {
    // Hard ones are drawn from the best 4 x `hard`, so that runs do not all contribute the same ones.
    auto sample = [&](bool decoys, int64_t hard, int64_t random) {
      std::vector<std::pair<float, int64_t>> all;  // (best selection score, row)
      for (int64_t k = 0; k < nc; ++k) {
        const int64_t i = c.query[k];
        if (c.rank[k] != 0 || (lib.decoy[i] != 0) != decoys || !std::isnan(label_rt[i])) continue;
        all.emplace_back(c.score[k], i);
        use[i] = 0;
      }
      std::sort(all.begin(), all.end(), [](const auto& a, const auto& b) { return a.first > b.first || (a.first == b.first && a.second < b.second); });
      auto draw = [&](int64_t to, int64_t want) {
        std::vector<std::pair<uint64_t, int64_t>> h;
        for (int64_t k = 0; k < to; ++k)
          h.emplace_back(match_hash(std::to_string(all[k].second) + "/" + std::to_string(p.seed)), all[k].second);
        std::sort(h.begin(), h.end());
        for (int64_t k = 0; k < std::min<int64_t>(want, h.size()); ++k) use[h[k].second] = 1;
      };
      const int64_t m = static_cast<int64_t>(all.size());
      draw(std::min(m, 4 * hard), hard);
      draw(m, random);
    };
    sample(true, p.decoys_hard, p.decoys_random);
    if (p.unlabelled > 0) sample(false, p.unlabelled / 2, p.unlabelled - p.unlabelled / 2);
  }

  std::ofstream fx(prefix + ".x.bin", std::ios::binary), fr(prefix + ".rows.bin", std::ios::binary);
  if (!fx || !fr) throw std::runtime_error("cannot write " + prefix + ".*.bin");
  const double tol = cal.ppm_tol * 1e-6, off = cal.ppm_offset * 1e-6;
  const double tol1 = cal.ms1_ppm_tol * 1e-6, off1 = cal.ms1_ppm_offset * 1e-6;
  const bool ms1 = run.has_ms1();
  constexpr int64_t kChunk = 1 << 17;
  std::vector<MatchSignal> xs(static_cast<size_t>(std::min(nc, kChunk)));
  std::vector<MatchRow> rs(xs.size());
  std::vector<uint8_t> keep(xs.size());
  int64_t written = 0;
  for (int64_t a = 0; a < nc; a += kChunk) {
    const int64_t m = std::min(kChunk, nc - a);
#pragma omp parallel
    {
      float in[kMatchT], acc[kMatchT];
#pragma omp for schedule(dynamic, 256)
      for (int64_t u = 0; u < m; ++u) {
        const int64_t k = a + u, i = c.query[k];
        keep[u] = 0;
        if (!use[i]) continue;
        MatchSignal& x = xs[u];
        MatchRow& r = rs[u];
        std::memset(&x, 0, sizeof x);
        std::memset(&r, 0, sizeof r);
        const int64_t fs = lib.frag_start[i];
        const int F = static_cast<int>(std::min<int64_t>(kMatchFrag, lib.frag_stop[i] - fs));
        const int c0 = c.apex[k] - kMatchHalf;
        float area[kMatchFrag] = {};
        int matched = 0;
        auto channel = [&](int j, const RunIndex& ix, int w, double mz, double t, double o) {
          std::fill(in, in + kMatchT, 0.f);
          std::fill(acc, acc + kMatchT, 0.f);
          const double mzc = mz * (1.0 + o);
          ix.xic(w, mzc * (1 - t), mzc * (1 + t), c0, c0 + kMatchT, in, acc, mzc);
          for (int s = 0; s < kMatchT; ++s) {
            x.intensity[j][s] = pack_intensity(in[s]);
            x.ppm[j][s] = in[s] > 0 ? pack_ppm(acc[s] / in[s] * 1e-6 / t) : int8_t{0};
          }
        };
        for (int j = 0; j < F; ++j) {
          channel(j, run.ms2, qa.window[i], lib.frag_mz[fs + j], tol, off);
          x.predicted[j] = static_cast<uint16_t>(std::lround(65535.0 * std::clamp(lib.frag_int[fs + j], 0.f, 1.f)));
          x.kind[j] = static_cast<uint8_t>((lib.frag_type[fs + j] == 'b' ? 1 : 2) | std::min<int>(63, lib.frag_num[fs + j]) << 2);
          x.charge[j] = lib.frag_charge[fs + j];
          matched += in[kMatchHalf - 1] > 0 || in[kMatchHalf] > 0 || in[kMatchHalf + 1] > 0;
          for (int s = kMatchHalf - 3; s <= kMatchHalf + 3; ++s) area[j] += in[s];
        }
        if (matched < p.min_matched) continue;
        if (ms1) {
          const int z = std::max<int>(1, lib.charge[i]);
          // M1/M0 of an average peptide grows by ~0.000555 per Da (as in scoring.cpp); M2 ~ half its square
          const double r1 = lib.mz[i] * z * 0.000555, iso[3] = {1.0, r1, 0.5 * r1 * r1};
          const double top = std::max({iso[0], iso[1], iso[2]});
          for (int j = 0; j < kMatchMs1; ++j) {
            channel(kMatchFrag + j, run.ms1, 0, lib.mz[i] + j * kC13 / z, tol1, off1);
            x.predicted[kMatchFrag + j] = static_cast<uint16_t>(std::lround(65535.0 * iso[j] / top));
            x.kind[kMatchFrag + j] = 3;
            x.charge[kMatchFrag + j] = static_cast<uint8_t>(z);
          }
        }
        std::partial_sort(area, area + 3, area + kMatchFrag, std::greater<float>());
        const std::string pep = peptide_key(lib.sequence[i]);
        x.length = static_cast<uint8_t>(std::min<size_t>(255, pep.size()));
        r.lib_row = i;
        r.peptide = match_hash(pep);
        r.fold = static_cast<uint32_t>(match_hash(pep.size() > 7 ? pep.substr(pep.size() - 7) : pep));
        r.apex = c.apex[k];
        r.window = qa.window[i];
        r.rt = static_cast<float>(run.rt_of_cycle(c.apex[k]));
        r.rt_err = static_cast<float>(run.rt_of_cycle(c.apex[k]) - cal.predict_rt(lib.rt[i], lib.sequence[i]));
        r.label_rt = label_rt[i];
        r.selection = c.score[k];
        r.quantity = area[0] + area[1] + area[2];
        r.decoy = lib.decoy[i];
        r.entrapment = ent[i];
        r.rank = static_cast<uint8_t>(c.rank[k]);
        r.charge = static_cast<uint8_t>(lib.charge[i]);
        r.n_fragments = static_cast<uint8_t>(F);
        r.n_matched = static_cast<uint8_t>(matched);
        keep[u] = 1;
      }
    }
    int64_t w = 0;
    for (int64_t u = 0; u < m; ++u)
      if (keep[u]) {
        if (w != u) { xs[w] = xs[u]; rs[w] = rs[u]; }
        ++w;
      }
    fx.write(reinterpret_cast<const char*>(xs.data()), static_cast<std::streamsize>(w * sizeof(MatchSignal)));
    fr.write(reinterpret_cast<const char*>(rs.data()), static_cast<std::streamsize>(w * sizeof(MatchRow)));
    written += w;
  }
  fx.close();
  fr.close();
  if (!fx || !fr) throw std::runtime_error("error writing " + prefix + ".*.bin (disk full?)");

  int64_t searched = 0, n_ent = 0, n_dec = 0;  // precursors inside the run's isolation windows
  for (int64_t i = 0; i < n; ++i) {
    if (run.window_of(lib.mz[i]) < 0) continue;
    if (lib.decoy[i]) ++n_dec;
    else if (ent[i]) ++n_ent;
    else ++searched;
  }
  const double cycle_s = run.n_cycles() > 1 ? 60.0 * (run.cycle_rt.back() - run.cycle_rt.front()) / (run.n_cycles() - 1) : 0;
  std::ofstream j(prefix + ".json");  // written last: its presence means the extraction finished
  j.precision(8);
  j << "{\"format\": " << kMatchFormat << ", \"rows\": " << written << ", \"channels\": " << kMatchChan << ", \"cycles\": " << kMatchT
    << ", \"signal_bytes\": " << sizeof(MatchSignal) << ", \"row_bytes\": " << sizeof(MatchRow)
    << ", \"train\": " << (p.train ? "true" : "false") << ", \"unlabelled\": " << (p.train ? p.unlabelled : 0) << ", \"library_rows\": " << n << ", \"sample_targets\": " << searched
    << ", \"entrapment_targets\": " << n_ent << ", \"decoys\": " << n_dec << ", \"labels_given\": " << labels.size()
    << ", \"labels_in_library\": " << n_label << ", \"calibration_ids\": " << cal.n_ids << ", \"rt_tol\": " << cal.rt_tol
    << ", \"ppm_tol\": " << cal.ppm_tol << ", \"ppm_offset\": " << cal.ppm_offset << ", \"ms1_ppm_tol\": " << cal.ms1_ppm_tol
    << ", \"has_ms1\": " << (ms1 ? "true" : "false") << ", \"windows\": " << run.n_windows() << ", \"cycle_s\": " << cycle_s
    << "}\n";
  if (!j) throw std::runtime_error("cannot write " + prefix + ".json");
  return written;
}

RunResult match_report(const Library& lib, const std::string& prefix, const std::string& scores,
                       const std::string& run_name, const std::string& report, double fdr) {
  auto open = [](const std::string& path, size_t item, size_t& count) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) throw std::runtime_error("cannot open " + path);
    const auto bytes = static_cast<size_t>(in.tellg());
    if (bytes % item) throw std::runtime_error(path + " is truncated");
    count = bytes / item;
    in.seekg(0);
    return in;
  };
  size_t n = 0, ns = 0;
  std::vector<MatchRow> rows;
  std::vector<float> s;
  {
    auto in = open(prefix + ".rows.bin", sizeof(MatchRow), n);
    rows.resize(n);
    in.read(reinterpret_cast<char*>(rows.data()), static_cast<std::streamsize>(n * sizeof(MatchRow)));
    auto is = open(scores, sizeof(float), ns);
    s.resize(ns);
    is.read(reinterpret_cast<char*>(s.data()), static_cast<std::streamsize>(ns * sizeof(float)));
    if (!in || !is) throw std::runtime_error("error reading " + prefix);
  }
  if (n != ns) throw std::runtime_error(scores + " has " + std::to_string(ns) + " scores for " + std::to_string(n) + " rows");
  RunResult r;
  std::vector<int32_t> window(lib.size(), -1);
  for (size_t k = 0; k < n; ++k) {
    const MatchRow& m = rows[k];
    if (m.lib_row < 0 || m.lib_row >= lib.size() || lib.decoy[m.lib_row] != m.decoy)
      throw std::runtime_error(prefix + " was made with another library");
    if (!std::isfinite(s[k])) throw std::runtime_error(scores + " holds a value that is not a number");
    window[m.lib_row] = m.window;
    r.candidates.query.push_back(m.lib_row);
    r.candidates.apex.push_back(m.apex);
    r.candidates.score.push_back(m.selection);
    r.candidates.rank.push_back(static_cast<int8_t>(m.rank));
  }
  const FdrResult f = rank_scored_candidates(lib, window, r.candidates, s, CompetitionParams{}, kMatchFrag, &r.n_competed);
  r.best = f.best;
  r.qvalue = f.qvalue;
  r.score.assign(lib.size(), -std::numeric_limits<float>::infinity());
  r.rt_obs.assign(lib.size(), std::numeric_limits<double>::quiet_NaN());
  r.quantity.assign(lib.size(), 0.f);
  for (int64_t i = 0; i < lib.size(); ++i) {
    const int64_t k = r.best[i];
    if (k < 0) continue;
    r.score[i] = s[k];
    r.rt_obs[i] = rows[k].rt;
    r.quantity[i] = rows[k].quantity;
  }
  DiaRun named;
  named.name = run_name;
  write_report(report, lib, named, r, fdr);
  return r;
}

}  // namespace fastdia
