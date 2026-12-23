// HeLa QC mode: panel library and QC metrics (see qc.hpp). Written fresh for fastdia.
#include "fastdia/qc.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "fastdia/protein_fdr.hpp"
#include "fastdia/scoring.hpp"

namespace fastdia {

std::vector<std::string> split_row(const std::string& line, char sep) {
  std::vector<std::string> out(1);
  bool quoted = false;
  for (size_t i = 0; i < line.size(); ++i) {
    const char c = line[i];
    if (c == '"') {
      if (quoted && i + 1 < line.size() && line[i + 1] == '"') out.back() += line[++i];
      else quoted = !quoted;
    } else if (c == sep && !quoted) {
      out.emplace_back();
    } else if (c != '\r') {
      out.back() += c;
    }
  }
  return out;
}

namespace {

const double kNaN = std::numeric_limits<double>::quiet_NaN();

double median(std::vector<double> v) {
  v.erase(std::remove_if(v.begin(), v.end(), [](double x) { return !std::isfinite(x); }), v.end());
  if (v.empty()) return kNaN;
  const size_t m = v.size() / 2;
  std::nth_element(v.begin(), v.begin() + m, v.end());
  const double hi = v[m];
  if (v.size() % 2) return hi;
  return 0.5 * (hi + *std::max_element(v.begin(), v.begin() + m));
}

double mad(const std::vector<double>& v) {
  const double m = median(v);
  std::vector<double> d;
  d.reserve(v.size());
  for (double x : v)
    if (std::isfinite(x)) d.push_back(std::abs(x - m));
  return median(d);
}

std::string json_str(const std::string& s) {
  std::string o = "\"";
  for (unsigned char ch : s) {
    if (ch == '"' || ch == '\\') { o += '\\'; o += static_cast<char>(ch); }
    else if (ch < 0x20) { char b[8]; std::snprintf(b, sizeof b, "\\u%04x", ch); o += b; }
    else o += static_cast<char>(ch);
  }
  return o + "\"";
}

std::string json_num(double v) {
  if (!std::isfinite(v)) return "null";
  char b[40];
  std::snprintf(b, sizeof b, "%.6g", v);
  return b;
}

}  // namespace

// ---------------------------------------------------------------- panel library

PanelSpec read_panel(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open panel " + path);
  std::string line;
  if (!std::getline(in, line)) throw std::runtime_error("panel " + path + " is empty");
  const char sep = line.find('\t') != std::string::npos ? '\t' : ',';
  const auto head = split_row(line, sep);
  int c_id = -1, c_rt = -1;
  for (int k = 0; k < static_cast<int>(head.size()); ++k) {
    if (head[k] == "Precursor.Id") c_id = k;
    if (c_rt < 0 && (head[k] == "iRT" || head[k] == "RT")) c_rt = k;
  }
  if (c_id < 0) throw std::runtime_error("panel " + path + " has no Precursor.Id column");
  PanelSpec p;
  while (std::getline(in, line)) {
    if (line.empty() || line == "\r") continue;
    const auto f = split_row(line, sep);
    if (static_cast<int>(f.size()) <= c_id) continue;
    p.precursor_id.push_back(f[c_id]);
    if (c_rt >= 0) {
      double v = kNaN;
      if (static_cast<int>(f.size()) > c_rt && !f[c_rt].empty()) {
        try { v = std::stod(f[c_rt]); } catch (const std::exception&) { v = kNaN; }
      }
      p.rt.push_back(v);
    }
  }
  return p;
}

Library panel_library(const Library& lib, const PanelSpec& panel, PanelStats* stats) {
  PanelStats st;
  st.asked = static_cast<int64_t>(panel.precursor_id.size());
  std::unordered_map<std::string, int64_t> want;  // id -> index in panel
  for (int64_t k = 0; k < st.asked; ++k) want.emplace(panel.precursor_id[k], k);
  std::vector<int64_t> keep, panel_of;  // kept target rows and their panel index
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (lib.decoy[i]) continue;
    const auto it = want.find(diann_style(lib.sequence[i]) + std::to_string(int(lib.charge[i])));
    if (it == want.end()) continue;
    keep.push_back(i);
    panel_of.push_back(it->second);
  }
  st.found = static_cast<int64_t>(keep.size());

  // empirical RT -> library RT scale: least squares, then again without points beyond 3 MAD
  std::vector<float> new_rt(lib.size(), std::numeric_limits<float>::quiet_NaN());
  if (!panel.rt.empty()) {
    std::vector<std::pair<double, double>> pts;  // (panel rt, library rt)
    for (size_t k = 0; k < keep.size(); ++k) {
      const double x = panel.rt[panel_of[k]];
      if (std::isfinite(x)) pts.emplace_back(x, lib.rt[keep[k]]);
    }
    if (pts.size() >= 10) {
      double a = 0, b = 1;
      std::vector<uint8_t> use(pts.size(), 1);
      for (int pass = 0; pass < 2; ++pass) {
        double n = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (size_t k = 0; k < pts.size(); ++k) {
          if (!use[k]) continue;
          n += 1; sx += pts[k].first; sy += pts[k].second;
          sxx += pts[k].first * pts[k].first; sxy += pts[k].first * pts[k].second;
        }
        const double den = n * sxx - sx * sx;
        if (n < 10 || std::abs(den) < 1e-12) break;
        b = (n * sxy - sx * sy) / den;
        a = (sy - b * sx) / n;
        std::vector<double> res(pts.size());
        for (size_t k = 0; k < pts.size(); ++k) res[k] = pts[k].second - (a + b * pts[k].first);
        const double m = mad(res);
        for (size_t k = 0; k < pts.size(); ++k) use[k] = std::abs(res[k]) <= 3 * 1.4826 * m + 1e-9;
      }
      st.rt_slope = b;
      st.rt_intercept = a;
      for (size_t k = 0; k < keep.size(); ++k) {
        const double x = panel.rt[panel_of[k]];
        if (std::isfinite(x)) { new_rt[keep[k]] = static_cast<float>(a + b * x); ++st.rt_replaced; }
      }
    }
  }

  std::vector<int64_t> rows = keep;
  for (int64_t i : keep)
    if (lib.pair[i] >= 0) { rows.push_back(lib.pair[i]); ++st.decoys; }
  std::sort(rows.begin(), rows.end());
  rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
  for (int64_t i = 0; i < lib.size(); ++i)
    if (lib.decoy[i] && lib.pair[i] < 0) ++st.unpaired_decoys_dropped;

  Library copy = lib;  // apply the new RTs (targets and their decoys) before subsetting
  for (int64_t i : keep) {
    if (!std::isfinite(new_rt[i])) continue;
    copy.rt[i] = new_rt[i];
    if (lib.pair[i] >= 0) copy.rt[lib.pair[i]] = new_rt[i];
  }
  Library out = subset(copy, rows);
  out.set_info("panel", std::to_string(st.found) + " of " + std::to_string(st.asked) + " precursors found");
  if (st.rt_replaced) {
    char b[128];
    std::snprintf(b, sizeof b, "%lld targets and their decoys; library RT = %.6g + %.6g x panel RT",
                  (long long)st.rt_replaced, st.rt_intercept, st.rt_slope);
    out.set_info("panel-rt", b);
  }
  if (stats) *stats = st;
  return out;
}

// ---------------------------------------------------------------- QC metrics

RawStats raw_stats(const RawRun& raw) {
  RawStats s;
  if (raw.n_spectra() == 0) return s;
  s.rt_first = raw.rt.front();
  s.rt_last = raw.rt.front();
  for (int64_t k = 0; k < raw.n_spectra(); ++k) {
    double t = 0;
    for (int64_t j = raw.peak_offsets[k]; j < raw.peak_offsets[k + 1]; ++j) t += raw.intensity[j];
    if (raw.ms_level[k] == 1) { ++s.n_ms1; s.tic_ms1 += t; }
    else { ++s.n_ms2; s.tic_ms2 += t; }
    s.rt_first = std::min(s.rt_first, raw.rt[k]);
    s.rt_last = std::max(s.rt_last, raw.rt[k]);
  }
  return s;
}

std::vector<std::pair<std::string, double>> qc_metrics(const Library& lib, const DiaRun& run, const Calibration& cal,
                                                       const RunResult& r, const RawStats& raw, double fdr) {
  std::vector<std::pair<std::string, double>> m;
  std::vector<double> ppm2, ppm1, rt_err, fwhm, logq;
  std::set<std::string> peptides;
  int64_t n_prec = 0, n_panel = 0;
  double total_q = 0;
  for (int64_t i = 0; i < lib.size(); ++i) {
    if (lib.decoy[i]) continue;
    if (run.window_of(lib.mz[i]) >= 0) ++n_panel;
    const int64_t k = r.best[i];
    if (k < 0 || r.qvalue[i] > fdr) continue;
    ++n_prec;
    peptides.insert(lib.sequence[i]);
    ppm2.push_back(r.scores.at(k, kMassErrSigned));
    if (run.has_ms1() && r.scores.at(k, kMs1LogInt) > 0) ppm1.push_back(r.scores.at(k, kMs1PpmSigned));
    rt_err.push_back(std::abs(r.rt_obs[i] - cal.predict_rt(lib.rt[i], lib.sequence[i])));
    fwhm.push_back(r.scores.at(k, kFwhm));
    if (r.quantity[i] > 0) { logq.push_back(std::log10(r.quantity[i])); total_q += r.quantity[i]; }
  }
  const GroupFdr pg = group_fdr(lib, r.score, false, &r.qvalue), gg = group_fdr(lib, r.score, true, &r.qvalue);
  std::vector<double> dt;
  for (int c = 1; c < run.n_cycles(); ++c) dt.push_back(60.0 * (run.cycle_rt[c] - run.cycle_rt[c - 1]));
  const double cycle_s = median(dt);

  m.emplace_back("precursors", static_cast<double>(n_prec));
  m.emplace_back("peptides", static_cast<double>(peptides.size()));
  m.emplace_back("protein_groups", static_cast<double>(n_reported(pg, lib, r.qvalue, fdr)));
  m.emplace_back("genes", static_cast<double>(n_reported(gg, lib, r.qvalue, fdr)));
  m.emplace_back("panel_targets", static_cast<double>(n_panel));
  m.emplace_back("panel_fraction", n_panel ? double(n_prec) / static_cast<double>(n_panel) : kNaN);
  m.emplace_back("ms2_ppm_median", median(ppm2));
  m.emplace_back("ms2_ppm_mad", mad(ppm2));
  m.emplace_back("ms1_ppm_median", median(ppm1));
  m.emplace_back("ms1_ppm_mad", mad(ppm1));
  m.emplace_back("ms2_ppm_tolerance", cal.ppm_tol);
  m.emplace_back("ms1_ppm_tolerance", cal.ms1_ppm_tol);
  m.emplace_back("rt_abs_err_median_min", median(rt_err));
  m.emplace_back("rt_tolerance_min", cal.rt_tol < 1e8 ? cal.rt_tol : kNaN);
  m.emplace_back("rt_at_lib_10_min", cal.rt.x.empty() ? kNaN : cal.rt.predict(0.1));
  m.emplace_back("rt_at_lib_50_min", cal.rt.x.empty() ? kNaN : cal.rt.predict(0.5));
  m.emplace_back("rt_at_lib_90_min", cal.rt.x.empty() ? kNaN : cal.rt.predict(0.9));
  m.emplace_back("fwhm_median_cycles", median(fwhm));
  m.emplace_back("fwhm_median_s", median(fwhm) * cycle_s);
  m.emplace_back("cycle_time_s", cycle_s);
  m.emplace_back("quantity_log10_median", median(logq));
  m.emplace_back("quantity_log10_total", total_q > 0 ? std::log10(total_q) : kNaN);
  m.emplace_back("ms1_spectra", static_cast<double>(raw.n_ms1));
  m.emplace_back("ms2_spectra", static_cast<double>(raw.n_ms2));
  m.emplace_back("ms1_tic_log10", raw.tic_ms1 > 0 ? std::log10(raw.tic_ms1) : kNaN);
  m.emplace_back("ms2_tic_log10", raw.tic_ms2 > 0 ? std::log10(raw.tic_ms2) : kNaN);
  m.emplace_back("acquisition_min", raw.rt_last - raw.rt_first);
  m.emplace_back("windows", static_cast<double>(run.n_windows()));
  return m;
}

int write_qc_json(const std::string& path, const std::string& run_name, const std::string& file,
                  const std::string& model_path, const QcModel* model,
                  const std::vector<std::pair<std::string, double>>& metrics,
                  const std::vector<std::pair<std::string, double>>& timing_s, double z_flag) {
  std::ofstream o(path);
  if (!o) throw std::runtime_error("cannot write " + path);
  std::vector<std::string> flags;
  o << "{\n  \"fastdia_qc\": 1,\n  \"run\": " << json_str(run_name) << ",\n  \"file\": " << json_str(file) << ",\n";
  o << "  \"model\": {\"path\": " << json_str(model_path) << ", \"label\": "
    << json_str(model ? model->info_value("label") : std::string()) << "},\n";
  o << "  \"metrics\": {";
  for (size_t k = 0; k < metrics.size(); ++k)
    o << (k ? ", " : "") << "\n    " << json_str(metrics[k].first) << ": " << json_num(metrics[k].second);
  o << "\n  },\n  \"reference\": {";
  bool first = true;
  if (model) {
    for (const auto& ref : model->reference) {
      double x = kNaN;
      for (const auto& kv : metrics)
        if (kv.first == ref.metric) x = kv.second;
      const double scale = 1.4826 * ref.mad;
      const double z = (std::isfinite(x) && scale > 0) ? (x - ref.median) / scale : kNaN;
      o << (first ? "" : ",") << "\n    " << json_str(ref.metric) << ": {\"median\": " << json_num(ref.median)
        << ", \"mad\": " << json_num(ref.mad) << ", \"z\": " << json_num(z) << "}";
      first = false;
      if (std::isfinite(z) && std::abs(z) > z_flag) {
        char b[160];
        std::snprintf(b, sizeof b, "%s %s than the training runs (%.4g vs median %.4g, z = %.1f)", ref.metric.c_str(),
                      z > 0 ? "higher" : "lower", x, ref.median, z);
        flags.push_back(b);
      }
    }
  }
  o << "\n  },\n  \"flags\": [";
  for (size_t k = 0; k < flags.size(); ++k) o << (k ? ", " : "") << "\n    " << json_str(flags[k]);
  o << "\n  ],\n  \"status\": " << json_str(!model || model->reference.empty() ? "no reference" : flags.empty() ? "ok" : "check")
    << ",\n  \"timing_s\": {";
  for (size_t k = 0; k < timing_s.size(); ++k)
    o << (k ? ", " : "") << json_str(timing_s[k].first) << ": " << json_num(timing_s[k].second);
  o << "}\n}\n";
  return static_cast<int>(flags.size());
}

}  // namespace fastdia
