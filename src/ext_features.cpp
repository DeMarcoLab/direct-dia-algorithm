// Extended per-peak feature vector following the score set of DIA-NN 1.7.12 (src/diann.cpp,
// github.com/vdemichev/DiaNN commit cff04086, CC BY 4.0; the enum starting at pTimeCorr and
// QueryRunner::score()). Ideas reimplemented in fresh C++ for fastdia's data layout:
// per-fragment correlations against the smoothed trace of the best fragment, per-scan library
// cosine weighted by the elution profile, running-minimum traces, unfragmented precursor in MS2,
// MS2/MS1 ratio, per-fragment signal shares, mass errors and library intensities, a 5-bin elution
// shape, and peptide properties (m/z, charge, length, amino-acid composition, modifications).
// Computed only for the peaks given (the best peak per precursor), for stage 2 and diagnostics.
#include "fastdia/ext_features.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace fastdia {
namespace {

constexpr int kS = 5, kW = 2 * kS + 1;   // DIA-NN chose a scan window radius of 5 on these runs
constexpr int kTop = 6, kAux = 12;
constexpr char kAA[21] = "ACDEFGHIKLMNPQRSTVWY";

enum Ext : int {
  eTimeCorr = 0, eLocCorr, eMinCorr, eResCorr, eTotal, eMs1Ratio, eCos, eCosCube, eNfCorr, eMs1Corr, eDRt, eRtPos,
  eCorr,                    // 12 per-fragment correlations vs the elution profile
  eSig = eCorr + kAux,      // 6 shares of the window signal
  eRef = eSig + kTop,       // 11 library intensities of fragments 2-12
  eAcc = eRef + kAux - 1,   // 6 |mass error| / tolerance x correlation
  eShape = eAcc + kTop,     // 5 elution shape bins
  eMz = eShape + 5, eCharge, eLength, eNFrag, eMods,
  eAAs,                     // 20 amino-acid counts
  eN = eAAs + 20
};

double corr(const double* a, const double* b, int n) {
  double ma = 0, mb = 0;
  for (int i = 0; i < n; ++i) { ma += a[i]; mb += b[i]; }
  ma /= n; mb /= n;
  double ab = 0, aa = 0, bb = 0;
  for (int i = 0; i < n; ++i) { ab += (a[i] - ma) * (b[i] - mb); aa += (a[i] - ma) * (a[i] - ma); bb += (b[i] - mb) * (b[i] - mb); }
  return (aa > 0 && bb > 0) ? ab / std::sqrt(aa * bb) : 0.0;
}

}  // namespace

int ext_feature_count() { return eN; }

std::string ext_feature_name(int f) {
  static const char* base[] = {"e_time_corr", "e_loc_corr", "e_min_corr", "e_res_corr", "e_total", "e_ms2_ms1_ratio",
                               "e_cos", "e_cos_cube", "e_nf_corr", "e_ms1_corr", "e_drt", "e_rt_pos"};
  if (f < eCorr) return base[f];
  if (f < eSig) return "e_corr" + std::to_string(f - eCorr);
  if (f < eRef) return "e_sig" + std::to_string(f - eSig);
  if (f < eAcc) return "e_ref" + std::to_string(f - eRef + 1);
  if (f < eShape) return "e_acc" + std::to_string(f - eAcc);
  if (f < eMz) return "e_shape" + std::to_string(f - eShape);
  static const char* pep[] = {"e_mz", "e_charge", "e_length", "e_nfrag", "e_mods"};
  if (f < eAAs) return pep[f - eMz];
  return std::string("e_aa_") + kAA[f - eAAs];
}

void ext_features(const RunIndex& ms2, const RunIndex* ms1, const Queries& q, const Candidates& c,
                  const ScoringParams& p, const std::vector<std::string>& sequence,
                  const std::vector<int64_t>& cands, std::vector<float>& out) {
  const int64_t n = static_cast<int64_t>(cands.size());
  out.assign(static_cast<size_t>(n) * eN, 0.f);
  const double tol = p.ppm * 1e-6, off = p.ppm_offset * 1e-6;
  const double tol1 = p.ms1_ppm * 1e-6, off1 = p.ms1_ppm_offset * 1e-6;
  const double span = std::max(1, ms2.n_cycles);
  const int WR = kW + 2;  // one extra cycle each side for the running minimum
#pragma omp parallel
  {
    std::vector<float> raw(kAux * WR), acc(kAux * WR), nf(kW), m1(kW);
    std::vector<double> x(kAux * kW), xmin(kAux * kW), el(kW), dnf(kW), dm1(kW), v(kTop), ref(kAux);
#pragma omp for schedule(dynamic, 512)
    for (int64_t z = 0; z < n; ++z) {
      const int64_t k = cands[z];
      const int64_t i = c.query[k];
      float* o = &out[static_cast<size_t>(z) * eN];
      // peptide properties
      const std::string& s = sequence[i];
      int len = 0, mods = 0;
      for (char ch : s) {
        if (ch == 'm') { ++mods; ++o[eAAs + 10]; ++len; continue; }
        const char* pos = std::strchr(kAA, ch);
        if (ch && pos) { ++o[eAAs + (pos - kAA)]; ++len; }
      }
      o[eMz] = static_cast<float>(q.prec_mz ? q.prec_mz[i] : 0.0);
      o[eCharge] = static_cast<float>(q.charge ? q.charge[i] : 0);
      o[eLength] = static_cast<float>(len);
      o[eMods] = static_cast<float>(mods);
      const int w = q.window[i];
      const int64_t fs = q.frag_start[i];
      const int m = static_cast<int>(std::min<int64_t>(kAux, q.frag_stop[i] - fs));
      o[eNFrag] = static_cast<float>(q.frag_stop[i] - fs);
      const int apex = c.apex[k];
      o[eRtPos] = static_cast<float>(apex / span);
      o[eDRt] = static_cast<float>(std::sqrt(std::min(static_cast<double>(std::abs(apex - q.rt_center[i])), span) / span));
      if (w < 0 || m <= 0) continue;
      const int c0 = apex - kS - 1;
      std::fill(raw.begin(), raw.end(), 0.f);
      std::fill(acc.begin(), acc.end(), 0.f);
      for (int f = 0; f < m; ++f) {
        const double mz = q.frag_mz[fs + f], mzc = mz * (1.0 + off);
        ms2.xic(w, mzc * (1 - tol), mzc * (1 + tol), c0, c0 + WR, &raw[f * WR], &acc[f * WR], mz);
        ref[f] = q.frag_int[fs + f];
      }
      for (int f = 0; f < m; ++f)
        for (int t = 0; t < kW; ++t) {
          const float* r = &raw[f * WR + t + 1];
          x[f * kW + t] = r[0];
          xmin[f * kW + t] = std::min({r[-1], r[0], r[1]});
        }
      const int mt = std::min(m, kTop);
      // best fragment: highest summed correlation with the other top fragments
      int best = 0;
      double bs = -1e9;
      for (int f = 0; f < mt; ++f) {
        double sum = 0;
        for (int g = 0; g < mt; ++g) if (g != f) sum += corr(&x[f * kW], &x[g * kW], kW);
        if (sum > bs) { bs = sum; best = f; }
      }
      for (int t = 0; t < kW; ++t) {
        const double* b = &x[best * kW];
        el[t] = 0.5 * b[t] + 0.25 * (t > 0 ? b[t - 1] : b[t]) + 0.25 * (t + 1 < kW ? b[t + 1] : b[t]);
      }
      // correlations
      const int T = std::max(kS / 2, 1);
      double tc = 0, lc = 0, mc = 0, rc = 0;
      for (int f = 0; f < m; ++f) {
        const double u = corr(el.data(), &x[f * kW], kW);
        o[eCorr + f] = static_cast<float>(u);
        if (f < kTop) {
          tc += u;
          lc += corr(&el[kS - T], &x[f * kW + kS - T], 2 * T + 1);
          mc += corr(el.data(), &xmin[f * kW], kW);
          const float h = raw[f * WR + kS + 1];
          if (h > 0) {
            const double ppm = acc[f * WR + kS + 1] / h;
            o[eAcc + f] = static_cast<float>(std::abs(ppm - p.ppm_offset) / p.ppm * u);
          }
        } else {
          rc += u;
        }
      }
      o[eTimeCorr] = static_cast<float>(tc);
      o[eLocCorr] = static_cast<float>(lc);
      o[eMinCorr] = static_cast<float>(mc);
      o[eResCorr] = static_cast<float>(m > kTop ? rc / (m - kTop) : 0.0);
      for (int f = 1; f < m; ++f) o[eRef + f - 1] = static_cast<float>(ref[f]);
      // apex heights: sum of the 2nd to 6th highest, as DIA-NN's pTotal
      for (int f = 0; f < mt; ++f) v[f] = x[f * kW + kS];
      std::sort(v.begin(), v.begin() + mt, std::greater<double>());
      double tot = 0;
      for (int f = 1; f < mt; ++f) tot += v[f];
      if (tot <= 0) tot += v[0];
      o[eTotal] = static_cast<float>(std::log(std::max(1.0, tot)));
      // per-scan cosine with the library, weighted by the squared elution profile
      double cs = 0, cc = 0, ws = 0;
      for (int t = 0; t < kW; ++t) {
        const double wt = el[t] * el[t];
        if (wt <= 0) continue;
        double d = 0, na = 0, nb = 0;
        for (int f = 0; f < mt; ++f) { d += x[f * kW + t] * ref[f]; na += x[f * kW + t] * x[f * kW + t]; nb += ref[f] * ref[f]; }
        const double cv = (na > 0 && nb > 0) ? d / std::sqrt(na * nb) : 0.0;
        cs += cv * wt; cc += cv * cv * cv * wt; ws += wt;
      }
      o[eCos] = static_cast<float>(ws > 0 ? cs / ws : 0.0);
      o[eCosCube] = static_cast<float>(ws > 0 ? cc / ws : 0.0);
      // signal shares
      double all = 0;
      for (int f = 0; f < mt; ++f) for (int t = 0; t < kW; ++t) all += x[f * kW + t];
      if (all > 0)
        for (int f = 0; f < mt; ++f) {
          double a = 0;
          for (int t = 0; t < kW; ++t) a += x[f * kW + t];
          o[eSig + f] = static_cast<float>(a / all);
        }
      // shape: 5 bins of the elution profile (DIA-NN nnS = 2)
      {
        const int nnD = 2 * (kS / 4) + 1;
        double sw = 0;
        double bins[5] = {0, 0, 0, 0, 0};
        for (int t = 0; t < kW; ++t) {
          const int d = std::min(2, (std::abs(t - kS) + nnD / 2) / nnD);
          bins[t >= kS ? 2 + d : 2 - d] += el[t];
          sw += el[t];
        }
        if (sw > 0) for (int b = 0; b < 5; ++b) o[eShape + b] = static_cast<float>(bins[b] / sw);
      }
      // unfragmented precursor in MS2, and MS1
      if (q.prec_mz) {
        const double pm = q.prec_mz[i] * (1.0 + off);
        std::fill(nf.begin(), nf.end(), 0.f);
        ms2.xic(w, pm * (1 - tol), pm * (1 + tol), c0 + 1, c0 + 1 + kW, nf.data());
        for (int t = 0; t < kW; ++t) dnf[t] = nf[t];
        o[eNfCorr] = static_cast<float>(corr(el.data(), dnf.data(), kW));
        if (ms1 && ms1->n_cycles > 0) {
          const double p1 = q.prec_mz[i] * (1.0 + off1);
          std::fill(m1.begin(), m1.end(), 0.f);
          ms1->xic(0, p1 * (1 - tol1), p1 * (1 + tol1), c0 + 1, c0 + 1 + kW, m1.data());
          for (int t = 0; t < kW; ++t) dm1[t] = m1[t];
          o[eMs1Corr] = static_cast<float>(corr(el.data(), dm1.data(), kW));
          o[eMs1Ratio] = static_cast<float>(o[eTotal] - std::log(std::max(1.0, dm1[kS])));
        }
      }
    }
  }
}

}  // namespace fastdia

namespace fastdia {
// Developer aid (FASTDIA_DUMP_RAW): the raw 12 x 11 fragment XIC around the apex plus the 12 library
// intensities, per candidate, so offline tests can learn from the matrix itself.
int raw_matrix_width() { return kAux * kW + kAux; }
void raw_matrix(const RunIndex& ms2, const Queries& q, const Candidates& c, const ScoringParams& p,
                const std::vector<int64_t>& cands, std::vector<float>& out) {
  const int64_t n = static_cast<int64_t>(cands.size());
  const int W = raw_matrix_width();
  out.assign(static_cast<size_t>(n) * W, 0.f);
  const double tol = p.ppm * 1e-6, off = p.ppm_offset * 1e-6;
#pragma omp parallel
  {
    std::vector<float> raw(kW), acc(kW);
#pragma omp for schedule(dynamic, 512)
    for (int64_t z = 0; z < n; ++z) {
      const int64_t k = cands[z], i = c.query[k];
      float* o = &out[static_cast<size_t>(z) * W];
      const int w = q.window[i];
      const int64_t fs = q.frag_start[i];
      const int m = static_cast<int>(std::min<int64_t>(kAux, q.frag_stop[i] - fs));
      if (w < 0 || m <= 0) continue;
      const int c0 = c.apex[k] - kS;
      for (int f = 0; f < m; ++f) {
        const double mz = q.frag_mz[fs + f], mzc = mz * (1.0 + off);
        std::fill(raw.begin(), raw.end(), 0.f);
        ms2.xic(w, mzc * (1 - tol), mzc * (1 + tol), c0, c0 + kW, raw.data(), acc.data(), mz);
        for (int t = 0; t < kW; ++t) o[f * kW + t] = raw[t];
        o[kAux * kW + f] = static_cast<float>(q.frag_int[fs + f]);
      }
    }
  }
}
}  // namespace fastdia
