// AlphaPeptDeep MS2 and RT inference in C++ (see include/fastdia/apd.hpp). Layer semantics follow
// PyTorch / HuggingFace BertEncoder in eval mode (dropout off): Linear y = x W^T + b, LayerNorm with
// eps 1e-8, exact (erf) GELU, PyTorch LSTM gate order i, f, g, o.
#include "fastdia/mods.hpp"
#include "fastdia/apd.hpp"
#include "fastdia/platform.hpp"
#include "fastdia/progress.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace fastdia {

// ------------------------------------------------------------------ matrix kernel
// Y[m][n] = (accumulate ? Y : bias[n] or 0) + sum_k X[m][k] * W[n][k]. W (a PyTorch Linear weight) is
// stored packed: panels of 16 output columns, each K x 16 contiguous, zero-padded. On x86-64 an
// AVX-512 or AVX2+FMA kernel is picked at run time (GCC/Clang), so a portable build still runs fast;
// elsewhere a plain kernel that the compiler vectorises. Each output value is one chain of fused
// multiply-adds over k in the same order in both x86 kernels, so results do not depend on the CPU's
// vector width, the batch or the thread count.
#if (defined(__x86_64__) || defined(_M_X64)) && !defined(FASTDIA_NO_SIMD)
#define FASTDIA_X86_KERNELS 1
#include <immintrin.h>
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
#define FASTDIA_TARGET(x)  // MSVC compiles AVX intrinsics without per-function flags
#else
#define FASTDIA_TARGET(x) __attribute__((target(x)))
#endif
#endif

namespace {

constexpr int kPanel = 16;

inline void store_tile(const float* t, int nv, const float* bias, float* y, bool accumulate) {
  for (int j = 0; j < nv; ++j) y[j] = (accumulate ? y[j] : (bias ? bias[j] : 0.f)) + t[j];
}

#if defined(__GNUC__) || defined(__clang__)
// GCC/Clang vector extension: 4 floats, mapped to NEON on ARM (e.g. Apple silicon) and SSE on x86.
typedef float v4f __attribute__((vector_size(16)));
inline v4f load4(const float* p) { v4f v; std::memcpy(&v, p, sizeof v); return v; }

void gemm_plain(const float* X, int M, int K, int ldx, const float* P, int N, const float* bias, float* Y, int ldy,
                bool accumulate) {
  constexpr int MR = 4;
  const int np = (N + kPanel - 1) / kPanel;
  for (int p = 0; p < np; ++p) {
    const int nv = std::min(kPanel, N - p * kPanel);
    const float* b = bias ? bias + p * kPanel : nullptr;
    for (int m0 = 0; m0 < M; m0 += MR) {
      const int mr = std::min(MR, M - m0);
      const float* x[MR];
      for (int r = 0; r < MR; ++r) x[r] = X + static_cast<size_t>(m0 + std::min(r, mr - 1)) * ldx;
      v4f c[MR][4] = {};
      const float* w = P + static_cast<size_t>(p) * K * kPanel;
      for (int k = 0; k < K; ++k, w += kPanel) {
        const v4f w0 = load4(w), w1 = load4(w + 4), w2 = load4(w + 8), w3 = load4(w + 12);
        for (int r = 0; r < MR; ++r) {
          const float a = x[r][k];
          c[r][0] += a * w0;
          c[r][1] += a * w1;
          c[r][2] += a * w2;
          c[r][3] += a * w3;
        }
      }
      for (int r = 0; r < mr; ++r) {
        float t[kPanel];
        std::memcpy(t, c[r], sizeof t);
        store_tile(t, nv, b, Y + static_cast<size_t>(m0 + r) * ldy + p * kPanel, accumulate);
      }
    }
  }
}
#else
void gemm_plain(const float* X, int M, int K, int ldx, const float* P, int N, const float* bias, float* Y, int ldy,
                bool accumulate) {
  const int np = (N + kPanel - 1) / kPanel;
  for (int p = 0; p < np; ++p) {
    const int nv = std::min(kPanel, N - p * kPanel);
    for (int m = 0; m < M; ++m) {
      float c[kPanel] = {};
      const float* w = P + static_cast<size_t>(p) * K * kPanel;
      const float* xm = X + static_cast<size_t>(m) * ldx;
      for (int k = 0; k < K; ++k, w += kPanel)
        for (int j = 0; j < kPanel; ++j) c[j] += xm[k] * w[j];
      store_tile(c, nv, bias ? bias + p * kPanel : nullptr, Y + static_cast<size_t>(m) * ldy + p * kPanel, accumulate);
    }
  }
}
#endif

#ifdef FASTDIA_X86_KERNELS
FASTDIA_TARGET("avx2,fma") void gemm_avx2(const float* X, int M, int K, int ldx, const float* P, int N,
                                                    const float* bias, float* Y, int ldy, bool accumulate) {
  const int np = (N + kPanel - 1) / kPanel;
  for (int p = 0; p < np; ++p)  // one weight panel (K x 16) stays in cache while all rows pass
    for (int m0 = 0; m0 < M; m0 += 6) {
      const int mr = std::min(6, M - m0);
      const float* x[6];
      for (int r = 0; r < 6; ++r) x[r] = X + static_cast<size_t>(m0 + std::min(r, mr - 1)) * ldx;
      {
      const float* w = P + static_cast<size_t>(p) * K * kPanel;
      __m256 c[6][2];
      for (int r = 0; r < 6; ++r) c[r][0] = c[r][1] = _mm256_setzero_ps();
      for (int k = 0; k < K; ++k, w += kPanel) {
        const __m256 w0 = _mm256_loadu_ps(w), w1 = _mm256_loadu_ps(w + 8);
        for (int r = 0; r < 6; ++r) {
          const __m256 a = _mm256_broadcast_ss(x[r] + k);
          c[r][0] = _mm256_fmadd_ps(a, w0, c[r][0]);
          c[r][1] = _mm256_fmadd_ps(a, w1, c[r][1]);
        }
      }
      const int nv = std::min(kPanel, N - p * kPanel);
      for (int r = 0; r < mr; ++r) {
        alignas(32) float t[kPanel];
        _mm256_store_ps(t, c[r][0]);
        _mm256_store_ps(t + 8, c[r][1]);
        store_tile(t, nv, bias ? bias + p * kPanel : nullptr, Y + static_cast<size_t>(m0 + r) * ldy + p * kPanel,
                   accumulate);
      }
    }
  }
}

FASTDIA_TARGET("avx512f") void gemm_avx512(const float* X, int M, int K, int ldx, const float* P, int N,
                                                     const float* bias, float* Y, int ldy, bool accumulate) {
  const int np = (N + kPanel - 1) / kPanel;
  for (int p = 0; p < np; p += 2)  // two weight panels (K x 32) stay in cache while all rows pass
    for (int m0 = 0; m0 < M; m0 += 12) {
      const int mr = std::min(12, M - m0);
      const float* x[12];
      for (int r = 0; r < 12; ++r) x[r] = X + static_cast<size_t>(m0 + std::min(r, mr - 1)) * ldx;
      {
      const int nh = p + 1 < np ? 2 : 1;
      const float* w0 = P + static_cast<size_t>(p) * K * kPanel;
      const float* w1 = nh == 2 ? w0 + static_cast<size_t>(K) * kPanel : w0;
      __m512 c[12][2];
      for (int r = 0; r < 12; ++r) c[r][0] = c[r][1] = _mm512_setzero_ps();
      for (int k = 0; k < K; ++k) {
        const __m512 a0 = _mm512_loadu_ps(w0 + static_cast<size_t>(k) * kPanel);
        const __m512 a1 = _mm512_loadu_ps(w1 + static_cast<size_t>(k) * kPanel);
        for (int r = 0; r < 12; ++r) {
          const __m512 a = _mm512_set1_ps(x[r][k]);
          c[r][0] = _mm512_fmadd_ps(a, a0, c[r][0]);
          c[r][1] = _mm512_fmadd_ps(a, a1, c[r][1]);
        }
      }
      for (int h = 0; h < nh; ++h) {
        const int nv = std::min(kPanel, N - (p + h) * kPanel);
        for (int r = 0; r < mr; ++r) {
          alignas(64) float t[kPanel];
          _mm512_store_ps(t, c[r][h]);
          store_tile(t, nv, bias ? bias + (p + h) * kPanel : nullptr,
                     Y + static_cast<size_t>(m0 + r) * ldy + (p + h) * kPanel, accumulate);
        }
      }
    }
  }
}
#endif

using GemmFn = void (*)(const float*, int, int, int, const float*, int, const float*, float*, int, bool);

GemmFn pick_gemm() {
  if (std::getenv("FASTDIA_APD_PLAIN")) return gemm_plain;  // developer switch: portable kernel only
#if defined(FASTDIA_X86_KERNELS) && defined(_MSC_VER) && !defined(__clang__)
  int r1[4], r7[4];
  __cpuid(r1, 1);
  __cpuidex(r7, 7, 0);
  const bool osxsave = (r1[2] >> 27) & 1;
  const unsigned long long xcr0 = osxsave ? _xgetbv(0) : 0;
  const bool ymm = (xcr0 & 0x6) == 0x6, zmm = (xcr0 & 0xe6) == 0xe6;
  if (zmm && ((r7[1] >> 16) & 1)) return gemm_avx512;
  if (ymm && ((r7[1] >> 5) & 1) && ((r1[2] >> 12) & 1)) return gemm_avx2;
#elif defined(FASTDIA_X86_KERNELS)
  __builtin_cpu_init();
  if (__builtin_cpu_supports("avx512f")) return gemm_avx512;
  if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) return gemm_avx2;
#endif
  return gemm_plain;
}

const GemmFn gemm = pick_gemm();

const char* gemm_name() {
#ifdef FASTDIA_X86_KERNELS
  if (gemm == gemm_avx512) return "AVX-512";
  if (gemm == gemm_avx2) return "AVX2";
#endif
  return "portable";
}

// A Linear layer with its weight packed for gemm.
struct Linear {
  int in = 0, out = 0;
  std::vector<float> packed;  // panels of kPanel output columns, in x kPanel each
  std::vector<float> bias;    // out (padded to whole panels), empty = none
  // w: PyTorch layout, out x in
  void set(const float* w, int in_, int out_) {
    in = in_; out = out_;
    const int np = (out + kPanel - 1) / kPanel;
    packed.assign(static_cast<size_t>(np) * in * kPanel, 0.f);
    for (int o = 0; o < out; ++o)
      for (int i = 0; i < in; ++i)
        packed[(static_cast<size_t>(o / kPanel) * in + i) * kPanel + o % kPanel] = w[static_cast<size_t>(o) * in + i];
  }
  void set_bias(const std::vector<float>& b) {
    bias.assign(((out + kPanel - 1) / kPanel) * kPanel, 0.f);
    std::copy(b.begin(), b.end(), bias.begin());
  }
  void apply(const float* X, int M, int ldx, float* Y, int ldy, bool accumulate = false) const {
    gemm(X, M, in, ldx, packed.data(), out, bias.empty() ? nullptr : bias.data(), Y, ldy, accumulate);
  }
};

void layer_norm(float* x, int n, const float* g, const float* b) {
  double mean = 0;
  for (int i = 0; i < n; ++i) mean += x[i];
  mean /= n;
  double var = 0;
  for (int i = 0; i < n; ++i) var += (x[i] - mean) * (x[i] - mean);
  var /= n;
  const float inv = static_cast<float>(1.0 / std::sqrt(var + 1e-8));
  const float mu = static_cast<float>(mean);
  for (int i = 0; i < n; ++i) x[i] = (x[i] - mu) * inv * g[i] + b[i];
}

// Branch-free exp, erf and sigmoid that compilers vectorise (libm's are scalar calls, and were half of
// the run time). exp: e^x = 2^n e^r, |r| <= ln2/2, degree-7 Taylor polynomial for e^r (relative error
// < 1e-8 before float rounding). erf: Abramowitz & Stegun 7.1.26 (absolute error < 1.5e-7).
inline float fast_exp(float x) {
  x = std::min(88.0f, std::max(-87.0f, x));
  const float t = x * 1.44269504088896341f;
  const float magic = 12582912.0f;  // 1.5 * 2^23: adding and subtracting it rounds to an integer
  const float n = (t + magic) - magic;
  const float r = (x - n * 0.693145751953125f) - n * 1.428606765330187e-06f;  // ln2 split for accuracy
  float p = 1.0f / 5040.0f;
  p = p * r + 1.0f / 720.0f;
  p = p * r + 1.0f / 120.0f;
  p = p * r + 1.0f / 24.0f;
  p = p * r + 1.0f / 6.0f;
  p = p * r + 0.5f;
  p = p * r + 1.0f;
  p = p * r + 1.0f;
  const int32_t bits = (static_cast<int32_t>(n) + 127) << 23;
  float scale;
  std::memcpy(&scale, &bits, sizeof scale);
  return p * scale;
}

inline float fast_erf(float x) {
  const float ax = std::fabs(x);
  const float t = 1.0f / (1.0f + 0.3275911f * ax);
  float y = 1.061405429f;
  y = y * t - 1.453152027f;
  y = y * t + 1.421413741f;
  y = y * t - 0.284496736f;
  y = y * t + 0.254829592f;
  y = 1.0f - y * t * fast_exp(-ax * ax);
  return std::copysign(y, x);
}

inline float gelu(float x) { return 0.5f * x * (1.0f + fast_erf(x * 0.70710678118654752f)); }
inline float sigmoid(float x) { return 1.0f / (1.0f + fast_exp(-x)); }
inline float fast_tanh(float x) { return 2.0f / (1.0f + fast_exp(-2.0f * x)) - 1.0f; }

struct BertLayer {
  Linear q, k, v, attn_out, inter, out;
  std::vector<float> ln1_g, ln1_b, ln2_g, ln2_b;
};

struct LstmDir {
  Linear ih, hh;  // ih carries bias_ih + bias_hh
  std::vector<float> h0, c0;
};

struct Conv1d {
  int ch = 0, k = 0;
  std::vector<float> w;  // [j][in][out]
  std::vector<float> bias;
};

}  // namespace

// Work buffers of one thread, kept from batch to batch: allocating them anew for every batch (~10 MB for long
// peptides) makes the operating system clear fresh memory each time.
struct ApdScratch {
  std::vector<float> in_x, h, q, k, v, ctx, a, inter, sc, d1, d2;
};

struct ApdWeights {
  std::vector<std::string> info;
  std::map<std::string, std::pair<std::vector<uint32_t>, std::vector<float>>> raw;

  // shared input features
  int mod_k = 6;                 // first k element counts passed through
  std::vector<std::string> elements;  // the model's mod_elements (109)
  // per modification of mod_table(): the 8 input features [6 element counts | mod_nn(other 103)]
  std::vector<std::array<float, 8>> ms2_mod_feat, rt_mod_feat;
  // MS2
  std::vector<float> ms2_mod_w;  // 2 x 103
  std::vector<float> aa_emb;     // 27 x 240
  std::vector<float> pe;         // 200 x 248
  Linear meta;                   // 9 -> 7
  std::vector<BertLayer> bert;
  Linear dec1, dec2;
  float dec_prelu = 0;
  int n_instruments = 8;
  // RT
  std::vector<float> rt_mod_w;   // 2 x 103
  Conv1d cnn[3];
  LstmDir lstm[2][2];            // [layer][dir]
  std::vector<float> attn_w;     // 256
  Linear rt_dec1, rt_dec2;
  float rt_prelu = 0;

  const std::vector<float>& t(const std::string& name, std::vector<uint32_t> shape) const {
    auto it = raw.find(name);
    if (it == raw.end()) throw std::runtime_error("AlphaPeptDeep model file: missing tensor " + name);
    if (it->second.first != shape) throw std::runtime_error("AlphaPeptDeep model file: unexpected shape of " + name);
    return it->second.second;
  }
  Linear linear(const std::string& p, int in, int out, bool bias = true) const {
    Linear l;
    l.set(t(p + ".weight", {static_cast<uint32_t>(out), static_cast<uint32_t>(in)}).data(), in, out);
    if (bias) l.set_bias(t(p + ".bias", {static_cast<uint32_t>(out)}));
    return l;
  }
};

namespace {

uint32_t read_u32(std::istream& in) {
  unsigned char b[4];
  in.read(reinterpret_cast<char*>(b), 4);
  if (!in) throw std::runtime_error("AlphaPeptDeep model file is truncated");
  return b[0] | (b[1] << 8) | (b[2] << 16) | (static_cast<uint32_t>(b[3]) << 24);
}

std::string read_str(std::istream& in) {
  const uint32_t n = read_u32(in);
  std::string s(n, '\0');
  in.read(&s[0], n);
  if (!in) throw std::runtime_error("AlphaPeptDeep model file is truncated");
  return s;
}

// The modification at model position t (0 = N-terminal padding, 1..L residues, L+1 = C-terminal padding), as
// AlphaBase places them: residue mods at their residue, N-terminal mods at 0, C-terminal mods at L+1.
int token_mod(const std::string& s, int t, int T) {
  if (t == 0) return residue_of(s.front()).nmod;
  if (t == T - 1) return residue_of(s.back()).cmod;
  return residue_of(s[t - 1]).rmod;
}

int aa_index(char c) {
  const char u = base_aa(c);
  if (u < 'A' || u > 'Z') throw std::runtime_error(std::string("AlphaPeptDeep: unsupported residue ") + c);
  return u - 'A' + 1;
}

// The model's mod_elements list from its model_const text ("mod_elements:\n- C\n- H\n...").
std::vector<std::string> parse_elements(const std::string& model_const) {
  std::vector<std::string> el;
  size_t p = model_const.find("mod_elements:\\n");
  if (p == std::string::npos) return el;
  p += 15;  // past 'mod_elements:' and the escaped newline
  while (model_const.compare(p, 2, "- ") == 0) {
    const size_t e = model_const.find("\\n", p);
    std::string v = model_const.substr(p + 2, e - p - 2);
    if (v.size() >= 2 && v.front() == '\'' && v.back() == '\'') v = v.substr(1, v.size() - 2);
    el.push_back(v);
    if (e == std::string::npos) break;
    p = e + 2;
  }
  return el;
}

// AlphaBase/peptdeep modification features: element counts over mod_elements, the first 6 passed through, the
// other 103 through mod_nn (a linear map without bias to 2 values).
std::vector<std::array<float, 8>> mod_features_all(const std::vector<std::string>& elements, const std::vector<float>& w) {
  const auto& t = mod_table();
  std::vector<std::array<float, 8>> out(t.size());
  for (size_t k = 0; k < t.size(); ++k) {
    const std::vector<float> v = mod_element_counts(static_cast<int>(k), elements);
    auto& f = out[k];
    for (int i = 0; i < 6; ++i) f[i] = v[i];
    for (int o = 0; o < 2; ++o) {
      double acc = 0;
      for (int i = 0; i < 103; ++i) acc += static_cast<double>(w[o * 103 + i]) * v[6 + i];
      f[6 + o] = static_cast<float>(acc);
    }
  }
  return out;
}

}  // namespace

ApdModel::ApdModel(const std::string& path) : w_(new ApdWeights) {
  std::ifstream in(path, std::ios::binary);
  if (!in)
    throw std::runtime_error("cannot open AlphaPeptDeep model " + path +
                             " (make it once with: python tools/apd_weights.py, see docs/usage.md;"
                             " the release packages include it, docs/install.md)");
  char magic[8];
  in.read(magic, 8);
  if (!in || std::memcmp(magic, "FDAPD001", 8) != 0) throw std::runtime_error(path + ": not a fastdia .fdmodel file");
  ApdWeights& W = *w_;
  for (uint32_t i = 0, n = read_u32(in); i < n; ++i) W.info.push_back(read_str(in));
  for (uint32_t i = 0, n = read_u32(in); i < n; ++i) {
    std::string name = read_str(in);
    std::vector<uint32_t> shape(read_u32(in));
    size_t count = 1;
    for (auto& d : shape) { d = read_u32(in); count *= d; }
    std::vector<float> v(count);
    in.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(count * sizeof(float)));
    if (!in) throw std::runtime_error(path + ": truncated tensor " + name);
    W.raw.emplace(std::move(name), std::make_pair(std::move(shape), std::move(v)));
  }
  for (const auto& s : W.info)  // the element order of the modification features
    if (s.rfind("ms2.model_const=", 0) == 0) W.elements = parse_elements(s);
  if (W.elements.empty())  // no model_const stored (test models): AlphaBase's element list
    W.elements = {"C", "H", "N", "O", "P", "S", "B", "F", "I", "K", "U", "V", "W", "X", "Y", "Ac", "Ag", "Al", "Am", "Ar", "As", "At", "Au", "Ba", "Be", "Bi", "Bk", "Br", "Ca", "Cd", "Ce", "Cf", "Cl", "Cm", "Co", "Cr", "Cs", "Cu", "Dy", "Er", "Es", "Eu", "Fe", "Fm", "Fr", "Ga", "Gd", "Ge", "He", "Hf", "Hg", "Ho", "In", "Ir", "Kr", "La", "Li", "Lr", "Lu", "Md", "Mg", "Mn", "Mo", "Na", "Nb", "Nd", "Ne", "Ni", "No", "Np", "Os", "Pa", "Pb", "Pd", "Pm", "Po", "Pr", "Pt", "Pu", "Ra", "Rb", "Re", "Rh", "Rn", "Ru", "Sb", "Sc", "Se", "Si", "Sm", "Sn", "Sr", "Ta", "Tb", "Tc", "Te", "Th", "Ti", "Tl", "Tm", "Xe", "Yb", "Zn", "Zr", "2H", "13C", "15N", "18O", "?"};
  if (W.elements.size() != 109 || W.elements[0] != "C" || W.elements[5] != "S")
    throw std::runtime_error(path + ": unexpected modification element list in the model");

  // ---- MS2
  W.ms2_mod_w = W.t("ms2.input_nn.mod_nn.nn.weight", {2, 103});
  W.ms2_mod_feat = mod_features_all(W.elements, W.ms2_mod_w);
  W.aa_emb = W.t("ms2.input_nn.aa_emb.weight", {27, 240});
  W.pe = W.t("ms2.input_nn.pos_encoder.pe", {1, 200, 248});
  W.meta = W.linear("ms2.meta_nn.nn", 9, 7);
  for (int l = 0; l < 4; ++l) {
    const std::string p = "ms2.hidden_nn.bert.layer." + std::to_string(l) + ".";
    BertLayer b;
    b.q = W.linear(p + "attention.self.query", 256, 256);
    b.k = W.linear(p + "attention.self.key", 256, 256);
    b.v = W.linear(p + "attention.self.value", 256, 256);
    b.attn_out = W.linear(p + "attention.output.dense", 256, 256);
    b.ln1_g = W.t(p + "attention.output.LayerNorm.weight", {256});
    b.ln1_b = W.t(p + "attention.output.LayerNorm.bias", {256});
    b.inter = W.linear(p + "intermediate.dense", 256, 1024);
    b.out = W.linear(p + "output.dense", 1024, 256);
    b.ln2_g = W.t(p + "output.LayerNorm.weight", {256});
    b.ln2_b = W.t(p + "output.LayerNorm.bias", {256});
    W.bert.push_back(std::move(b));
  }
  W.dec1 = W.linear("ms2.output_nn.nn.0", 256, 64);
  W.dec_prelu = W.t("ms2.output_nn.nn.1.weight", {1})[0];
  W.dec2 = W.linear("ms2.output_nn.nn.2", 64, 4);

  // ---- RT
  W.rt_mod_w = W.t("rt.rt_encoder.mod_nn.nn.weight", {2, 103});
  W.rt_mod_feat = mod_features_all(W.elements, W.rt_mod_w);
  const char* conv_names[3] = {"cnn_short", "cnn_medium", "cnn_long"};
  for (int c = 0; c < 3; ++c) {
    Conv1d& cv = W.cnn[c];
    cv.ch = 35;
    cv.k = 3 + 2 * c;
    const std::string p = std::string("rt.rt_encoder.input_cnn.") + conv_names[c];
    const auto& w = W.t(p + ".weight", {35, 35, static_cast<uint32_t>(cv.k)});
    cv.bias = W.t(p + ".bias", {35});
    cv.w.resize(static_cast<size_t>(cv.k) * 35 * 35);
    for (int o = 0; o < 35; ++o)
      for (int i = 0; i < 35; ++i)
        for (int j = 0; j < cv.k; ++j) cv.w[(static_cast<size_t>(j) * 35 + i) * 35 + o] = w[(o * 35 + i) * cv.k + j];
  }
  const auto& h0 = W.t("rt.rt_encoder.hidden_nn.rnn_h0", {4, 1, 128});
  const auto& c0 = W.t("rt.rt_encoder.hidden_nn.rnn_c0", {4, 1, 128});
  for (int l = 0; l < 2; ++l)
    for (int d = 0; d < 2; ++d) {
      const std::string sfx = "_l" + std::to_string(l) + (d ? "_reverse" : "");
      const std::string p = "rt.rt_encoder.hidden_nn.rnn.";
      const int n_in = l == 0 ? 140 : 256;
      LstmDir& ld = W.lstm[l][d];
      ld.ih.set(W.t(p + "weight_ih" + sfx, {512, static_cast<uint32_t>(n_in)}).data(), n_in, 512);
      const auto& bih = W.t(p + "bias_ih" + sfx, {512});
      const auto& bhh = W.t(p + "bias_hh" + sfx, {512});
      std::vector<float> b(512);
      for (int o = 0; o < 512; ++o) b[o] = bih[o] + bhh[o];
      ld.ih.set_bias(b);
      ld.hh.set(W.t(p + "weight_hh" + sfx, {512, 128}).data(), 128, 512);
      const int s = l * 2 + d;  // PyTorch state order: layer-major, then direction
      ld.h0.assign(h0.begin() + s * 128, h0.begin() + (s + 1) * 128);
      ld.c0.assign(c0.begin() + s * 128, c0.begin() + (s + 1) * 128);
    }
  W.attn_w = W.t("rt.rt_encoder.attn_sum.attn.0.weight", {1, 256});
  W.rt_dec1 = W.linear("rt.rt_decoder.nn.0", 256, 64);
  W.rt_prelu = W.t("rt.rt_decoder.nn.1.weight", {1})[0];
  W.rt_dec2 = W.linear("rt.rt_decoder.nn.2", 64, 1);
  W.raw.clear();
}

ApdModel::~ApdModel() = default;

const std::vector<std::string>& ApdModel::info() const { return w_->info; }

const char* ApdModel::kernel() { return gemm_name(); }

int ApdModel::instrument_index(const std::string& name, std::string* group) {
  std::string u = name;
  for (auto& c : u) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  // peptdeep default_settings.yaml model_mgr.instrument_group; unknown names -> Lumos
  static const std::map<std::string, std::string> groups = {
      {"THERMOTOF", "ThermoTOF"}, {"ASTRAL", "Lumos"}, {"LUMOS", "Lumos"}, {"QE", "QE"}, {"TIMSTOF", "timsTOF"},
      {"SCIEXTOF", "SciexTOF"}, {"FUSION", "Lumos"}, {"ECLIPSE", "Lumos"}, {"VELOS", "Lumos"}, {"ELITE", "Lumos"},
      {"ORBITRAPTRIBRID", "Lumos"}, {"THERMOTRIBRID", "Lumos"}, {"QE+", "QE"}, {"QEHF", "QE"}, {"QEHFX", "QE"},
      {"EXPLORIS", "QE"}, {"EXPLORIS480", "QE"}};
  auto it = groups.find(u);
  const std::string g = it == groups.end() ? "Lumos" : it->second;
  if (group) *group = g;
  static const char* order[] = {"QE", "Lumos", "timsTOF", "SciexTOF", "ThermoTOF"};  // model_const instruments
  for (int i = 0; i < 5; ++i)
    if (g == order[i]) return i;
  return 7;  // max_instrument_num - 1 = unknown
}

// ---------------------------------------------------------------------------------------- MS2
void ApdModel::predict_ms2_batch(const std::vector<const std::string*>& seqs, const std::vector<int>& charges,
                                 double nce, int instrument, std::vector<std::vector<float>>& out) const {
  ApdScratch scratch;
  predict_ms2_batch(seqs, charges, nce, instrument, out, scratch);
}

void ApdModel::predict_ms2_batch(const std::vector<const std::string*>& seqs, const std::vector<int>& charges,
                                 double nce, int instrument, std::vector<std::vector<float>>& out,
                                 ApdScratch& buf) const {
  const ApdWeights& W = *w_;
  const int B = static_cast<int>(seqs.size());
  out.assign(B, {});
  if (B == 0) return;
  const int L = static_cast<int>(seqs[0]->size());
  if (L < 2) throw std::runtime_error("AlphaPeptDeep: peptide too short");
  if (L + 2 > 200) throw std::runtime_error("AlphaPeptDeep: peptide longer than 198 residues");
  const int T = L + 2, H = 256, M = B * T;
  const size_t MH = static_cast<size_t>(M) * H;
  std::vector<float>& in_x = buf.in_x;
  in_x.assign(MH, 0.f);
  // input: [aa embedding 240 | mod 8] + positional encoding (248), then meta (8)
  float meta[8];
  {
    float x9[9] = {0};
    x9[instrument] = 1.f;
    x9[8] = static_cast<float>(nce * 0.01);
    W.meta.apply(x9, 1, 9, meta, 8);
  }
  for (int b = 0; b < B; ++b) {
    const std::string& s = *seqs[b];
    if (static_cast<int>(s.size()) != L) throw std::runtime_error("AlphaPeptDeep: batch with mixed lengths");
    for (int t = 0; t < T; ++t) {
      float* x = &in_x[(static_cast<size_t>(b) * T + t) * H];
      const int aa = (t == 0 || t == T - 1) ? 0 : aa_index(s[t - 1]);
      std::copy(&W.aa_emb[aa * 240], &W.aa_emb[aa * 240] + 240, x);
      const int mod = token_mod(s, t, T);  // residue mod; N-/C-terminal mods sit on the padding tokens
      if (mod >= 0) std::copy(W.ms2_mod_feat[mod].begin(), W.ms2_mod_feat[mod].end(), x + 240);
      const float* pe = &W.pe[static_cast<size_t>(t) * 248];
      for (int i = 0; i < 248; ++i) x[i] += pe[i];
      std::copy(meta, meta + 7, x + 248);
      x[255] = static_cast<float>(charges[b] * 0.1);
    }
  }
  // BERT encoder
  // every value of these is written before it is read
  std::vector<float>&h = buf.h, &q = buf.q, &k = buf.k, &v = buf.v, &ctx = buf.ctx, &a = buf.a, &inter = buf.inter;
  std::vector<float>& sc = buf.sc;
  h = in_x;
  for (auto* x : {&q, &k, &v, &ctx, &a}) x->resize(MH);
  inter.resize(static_cast<size_t>(M) * 1024);
  sc.resize(T);
  const float scale = 1.0f / std::sqrt(32.0f);
  for (const BertLayer& ly : W.bert) {
    ly.q.apply(h.data(), M, H, q.data(), H);
    ly.k.apply(h.data(), M, H, k.data(), H);
    ly.v.apply(h.data(), M, H, v.data(), H);
    for (int b = 0; b < B; ++b)
      for (int hd = 0; hd < 8; ++hd)
        for (int i = 0; i < T; ++i) {
          const float* qi = &q[(static_cast<size_t>(b) * T + i) * H + hd * 32];
          float mx = -1e30f;
          for (int j = 0; j < T; ++j) {
            const float* kj = &k[(static_cast<size_t>(b) * T + j) * H + hd * 32];
            float d = 0;
            for (int e = 0; e < 32; ++e) d += qi[e] * kj[e];
            sc[j] = d * scale;
            mx = std::max(mx, sc[j]);
          }
          float sum = 0;
          for (int j = 0; j < T; ++j) { sc[j] = fast_exp(sc[j] - mx); sum += sc[j]; }
          float* ci = &ctx[(static_cast<size_t>(b) * T + i) * H + hd * 32];
          std::fill(ci, ci + 32, 0.f);
          for (int j = 0; j < T; ++j) {
            const float p = sc[j] / sum;
            const float* vj = &v[(static_cast<size_t>(b) * T + j) * H + hd * 32];
            for (int e = 0; e < 32; ++e) ci[e] += p * vj[e];
          }
        }
    ly.attn_out.apply(ctx.data(), M, H, a.data(), H);
    for (int r = 0; r < M; ++r) {
      float* ar = &a[static_cast<size_t>(r) * H];
      const float* hr = &h[static_cast<size_t>(r) * H];
      for (int i = 0; i < H; ++i) ar[i] += hr[i];
      layer_norm(ar, H, ly.ln1_g.data(), ly.ln1_b.data());
    }
    ly.inter.apply(a.data(), M, H, inter.data(), 1024);
    for (auto& x : inter) x = gelu(x);
    ly.out.apply(inter.data(), M, 1024, h.data(), H);
    for (int r = 0; r < M; ++r) {
      float* hr = &h[static_cast<size_t>(r) * H];
      const float* ar = &a[static_cast<size_t>(r) * H];
      for (int i = 0; i < H; ++i) hr[i] += ar[i];
      layer_norm(hr, H, ly.ln2_g.data(), ly.ln2_b.data());
    }
  }
  for (size_t i = 0; i < h.size(); ++i) h[i] += 0.2f * in_x[i];
  // decoder on all tokens at once (rows 3 .. T-1 of each peptide are the L-1 bonds)
  const int R = L - 1;
  std::vector<float>&d1 = buf.d1, &d2 = buf.d2;
  d1.resize(static_cast<size_t>(M) * 64);
  d2.resize(static_cast<size_t>(M) * 4);
  W.dec1.apply(h.data(), M, H, d1.data(), 64);
  for (auto& x : d1) x = x >= 0 ? x : W.dec_prelu * x;
  W.dec2.apply(d1.data(), M, 64, d2.data(), 4);
  for (int b = 0; b < B; ++b) {
    std::vector<float>& o = out[b];
    o.assign(d2.begin() + (static_cast<size_t>(b) * T + 3) * 4, d2.begin() + (static_cast<size_t>(b) * T + 3 + R) * 4);
    float mx = 0;
    for (float x : o) mx = std::max(mx, x);
    if (mx <= 0) mx = 1;
    for (auto& x : o) {
      x /= mx;
      if (x < 1e-4f) x = 0;
    }
  }
}

// ---------------------------------------------------------------------------------------- RT
namespace {

// One batch of same-length peptides through the RT model.
void rt_batch(const ApdWeights& W, const std::vector<const std::string*>& seqs, float* out) {
  const int B = static_cast<int>(seqs.size());
  const int L = static_cast<int>(seqs[0]->size());
  const int T = L + 2, M = B * T;
  std::vector<float> x0(static_cast<size_t>(M) * 35, 0.f), x1(static_cast<size_t>(M) * 140);
  for (int b = 0; b < B; ++b)
    for (int t = 0; t < T; ++t) {
      float* x = &x0[(static_cast<size_t>(b) * T + t) * 35];
      const bool res = t > 0 && t < T - 1;
      x[res ? aa_index((*seqs[b])[t - 1]) : 0] = 1.f;  // one-hot; padding tokens are index 0
      const int mod = token_mod(*seqs[b], t, T);
      if (mod >= 0) std::copy(W.rt_mod_feat[mod].begin(), W.rt_mod_feat[mod].end(), x + 27);
    }
  // SeqCNN: [x | conv3 | conv5 | conv7]
  for (int b = 0; b < B; ++b)
    for (int t = 0; t < T; ++t) {
      float* y = &x1[(static_cast<size_t>(b) * T + t) * 140];
      std::copy(&x0[(static_cast<size_t>(b) * T + t) * 35], &x0[(static_cast<size_t>(b) * T + t) * 35] + 35, y);
      for (int c = 0; c < 3; ++c) {
        const Conv1d& cv = W.cnn[c];
        float* yc = y + 35 * (c + 1);
        std::copy(cv.bias.begin(), cv.bias.end(), yc);
        const int pad = cv.k / 2;
        for (int j = 0; j < cv.k; ++j) {
          const int ts = t + j - pad;
          if (ts < 0 || ts >= T) continue;
          const float* xs = &x0[(static_cast<size_t>(b) * T + ts) * 35];
          for (int i = 0; i < 35; ++i) {
            const float a = xs[i];
            if (a == 0.f) continue;
            const float* w = &cv.w[(static_cast<size_t>(j) * 35 + i) * 35];
            for (int o = 0; o < 35; ++o) yc[o] += a * w[o];
          }
        }
      }
    }
  // 2-layer bidirectional LSTM
  std::vector<float> in = std::move(x1), outl(static_cast<size_t>(M) * 256), gx(static_cast<size_t>(M) * 512);
  std::vector<float> hcur(static_cast<size_t>(B) * 128), ccur(static_cast<size_t>(B) * 128), g(static_cast<size_t>(B) * 512);
  int in_dim = 140;
  for (int l = 0; l < 2; ++l) {
    for (int d = 0; d < 2; ++d) {
      const LstmDir& ld = W.lstm[l][d];
      ld.ih.apply(in.data(), M, in_dim, gx.data(), 512);
      for (int b = 0; b < B; ++b) {
        std::copy(ld.h0.begin(), ld.h0.end(), &hcur[static_cast<size_t>(b) * 128]);
        std::copy(ld.c0.begin(), ld.c0.end(), &ccur[static_cast<size_t>(b) * 128]);
      }
      for (int step = 0; step < T; ++step) {
        const int t = d ? T - 1 - step : step;
        for (int b = 0; b < B; ++b)
          std::copy(&gx[(static_cast<size_t>(b) * T + t) * 512], &gx[(static_cast<size_t>(b) * T + t) * 512] + 512,
                    &g[static_cast<size_t>(b) * 512]);
        ld.hh.apply(hcur.data(), B, 128, g.data(), 512, true);
        for (int b = 0; b < B; ++b) {
          const float* gb = &g[static_cast<size_t>(b) * 512];
          float* hb = &hcur[static_cast<size_t>(b) * 128];
          float* cb = &ccur[static_cast<size_t>(b) * 128];
          float* ob = &outl[(static_cast<size_t>(b) * T + t) * 256 + d * 128];
          for (int u = 0; u < 128; ++u) {
            const float ig = sigmoid(gb[u]), fg = sigmoid(gb[128 + u]), gg = fast_tanh(gb[256 + u]),
                        og = sigmoid(gb[384 + u]);
            cb[u] = fg * cb[u] + ig * gg;
            hb[u] = og * fast_tanh(cb[u]);
            ob[u] = hb[u];
          }
        }
      }
    }
    in.swap(outl);
    outl.assign(static_cast<size_t>(M) * 256, 0.f);
    in_dim = 256;
  }
  // attention sum over tokens, decoder
  std::vector<float> pooled(256), d1(64), sc(T);
  for (int b = 0; b < B; ++b) {
    float mx = -1e30f;
    for (int t = 0; t < T; ++t) {
      const float* x = &in[(static_cast<size_t>(b) * T + t) * 256];
      float s = 0;
      for (int i = 0; i < 256; ++i) s += x[i] * W.attn_w[i];
      sc[t] = s;
      mx = std::max(mx, s);
    }
    float sum = 0;
    for (int t = 0; t < T; ++t) { sc[t] = fast_exp(sc[t] - mx); sum += sc[t]; }
    std::fill(pooled.begin(), pooled.end(), 0.f);
    for (int t = 0; t < T; ++t) {
      const float p = sc[t] / sum;
      const float* x = &in[(static_cast<size_t>(b) * T + t) * 256];
      for (int i = 0; i < 256; ++i) pooled[i] += p * x[i];
    }
    W.rt_dec1.apply(pooled.data(), 1, 256, d1.data(), 64);
    for (auto& x : d1) x = x >= 0 ? x : W.rt_prelu * x;
    float r;
    W.rt_dec2.apply(d1.data(), 1, 64, &r, 1);
    out[b] = std::max(0.f, r);  // peptdeep clips at min_pred_value 0
  }
}

// Batches of up to `max_batch` indices with equal sequence length.
std::vector<std::vector<int64_t>> length_batches(const std::vector<const std::string*>& seqs, int max_batch) {
  std::vector<int64_t> idx(seqs.size());
  for (size_t i = 0; i < idx.size(); ++i) idx[i] = static_cast<int64_t>(i);
  std::stable_sort(idx.begin(), idx.end(), [&](int64_t a, int64_t b) { return seqs[a]->size() < seqs[b]->size(); });
  std::vector<std::vector<int64_t>> out;
  for (size_t i = 0; i < idx.size();) {
    size_t j = i;
    std::vector<int64_t> bt;
    while (j < idx.size() && seqs[idx[j]]->size() == seqs[idx[i]]->size() && static_cast<int>(bt.size()) < max_batch)
      bt.push_back(idx[j++]);
    out.push_back(std::move(bt));
    i = j;
  }
  return out;
}

}  // namespace

std::vector<float> ApdModel::predict_rt(const std::vector<std::string>& seqs) const {
  std::vector<const std::string*> ptr(seqs.size());
  for (size_t i = 0; i < seqs.size(); ++i) ptr[i] = &seqs[i];
  const auto batches = length_batches(ptr, 32);
  std::vector<float> rt(seqs.size(), 0.f);
  const int64_t nb = static_cast<int64_t>(batches.size());
#pragma omp parallel for schedule(dynamic, 1)
  for (int64_t bi = 0; bi < nb; ++bi) {
    std::vector<const std::string*> s;
    for (int64_t i : batches[bi]) s.push_back(ptr[i]);
    std::vector<float> r(s.size());
    rt_batch(*w_, s, r.data());
    for (size_t k = 0; k < s.size(); ++k) rt[batches[bi][k]] = r[k];
    progress::add(static_cast<int64_t>(s.size()), static_cast<double>(s.size() * s[0]->size()));
  }
  return rt;
}

// ---------------------------------------------------------------------------------------- predictor
namespace {
bool file_exists(const std::string& p) { return static_cast<bool>(std::ifstream(p, std::ios::binary)); }

// For the progress display only: the share of the retention times in the whole prediction, and the relative cost
// of one spectrum (matrix products grow with the peptide's length, attention with its square).
constexpr double kRtShare = 0.1;
double ms2_cost(size_t length) { const double L = static_cast<double>(length) + 2; return L + L * L / 60; }
}  // namespace

std::string default_apd_model_path() {
  const std::string name = "/alphapeptdeep-v3.fdmodel";
  const char* d = std::getenv("FASTDIA_MODEL_DIR");
  if (d && *d) return std::string(d) + name;
  const char* home = std::getenv("HOME");
#ifdef _WIN32
  if (!home || !*home) home = std::getenv("USERPROFILE");
#endif
  const std::string user = std::string(home ? home : ".") + "/.fastdia/models" + name;
  if (file_exists(user)) return user;
  // Installed packages ship the converted model with the binary: <prefix>/bin/fastdia with
  // <prefix>/share/fastdia/models/, or (Windows, zip) a models/ folder next to fastdia.exe.
  const std::string exe = executable_dir();
  if (!exe.empty()) {
    for (const char* rel : {"/../share/fastdia/models", "/models"}) {
      const std::string p = exe + rel + name;
      if (file_exists(p)) return p;
    }
  }
  return user;
}

ApdPredictor::ApdPredictor(const ApdModel& model, double nce, const std::string& instrument, int max_fragments)
    : m_(model), nce_(nce), instrument_(ApdModel::instrument_index(instrument, &group_)), max_fragments_(max_fragments) {}

std::string ApdPredictor::description() const {
  char buf[64];
  std::snprintf(buf, sizeof buf, "%g", nce_);
  return "AlphaPeptDeep pretrained v3 (C++ inference in fastdia), nce " + std::string(buf) + ", " + group_;
}

void ApdPredictor::predict(Library& lib, const FragmentParams& fp) const {
  const int64_t n = lib.size();
  // RT once per sequence
  {
    std::unordered_map<std::string, int64_t> uniq;
    std::vector<std::string> useq;
    std::vector<int64_t> which(n);
    for (int64_t i = 0; i < n; ++i) {
      auto it = uniq.emplace(lib.sequence[i], static_cast<int64_t>(useq.size()));
      if (it.second) useq.push_back(lib.sequence[i]);
      which[i] = it.first->second;
    }
    double residues = 0;
    for (const auto& s : useq) residues += static_cast<double>(s.size());
    progress::start("predicting retention times" + step_, "peptides", static_cast<int64_t>(useq.size()), residues,
                    from_, from_ + kRtShare * (to_ - from_));
    const std::vector<float> rt = m_.predict_rt(useq);
    for (int64_t i = 0; i < n; ++i) lib.rt[i] = rt[which[i]];
  }
  double cost = 0;
  for (const auto& s : lib.sequence) cost += ms2_cost(s.size());
  progress::start("predicting spectra" + step_, "precursors", n, cost, from_ + kRtShare * (to_ - from_), to_);
  // MS2 in chunks, fragments appended in row order
  lib.frag_mz.clear(); lib.frag_int.clear(); lib.frag_type.clear();
  lib.frag_num.clear(); lib.frag_charge.clear();
  const int64_t chunk = 1 << 16;
  struct Frag { float mz, inten; uint8_t type, num, charge; };
  for (int64_t c0 = 0; c0 < n; c0 += chunk) {
    const int64_t c1 = std::min(n, c0 + chunk);
    std::vector<const std::string*> seqs;
    for (int64_t i = c0; i < c1; ++i) seqs.push_back(&lib.sequence[i]);
    const auto batches = length_batches(seqs, 16);
    std::vector<std::vector<Frag>> frags(c1 - c0);
    const int64_t nb = static_cast<int64_t>(batches.size());
#pragma omp parallel
    {
    ApdScratch scratch;
#pragma omp for schedule(dynamic, 1)
    for (int64_t bi = 0; bi < nb; ++bi) {
      const auto& bt = batches[bi];
      std::vector<const std::string*> s;
      std::vector<int> z;
      for (int64_t k : bt) { s.push_back(seqs[k]); z.push_back(lib.charge[c0 + k]); }
      std::vector<std::vector<float>> inten;
      m_.predict_ms2_batch(s, z, nce_, instrument_, inten, scratch);
      std::vector<float> mz;
      std::vector<uint8_t> type, num, ch;
      for (size_t q = 0; q < bt.size(); ++q) {
        const std::string& seq = *s[q];
        const int L = static_cast<int>(seq.size());
        fragment_ions(seq, z[q], fp, mz, type, num, ch);
        std::vector<Frag>& f = frags[bt[q]];
        for (size_t r = 0; r < mz.size(); ++r) {
          const int row = type[r] == 'b' ? num[r] - 1 : L - 1 - num[r];
          const int col = (type[r] == 'b' ? 0 : 2) + (ch[r] - 1);
          const float v = inten[q][static_cast<size_t>(row) * 4 + col];
          if (v > 0) f.push_back({mz[r], v, type[r], num[r], ch[r]});
        }
        if (max_fragments_ > 0 && static_cast<int>(f.size()) > max_fragments_) {
          std::stable_sort(f.begin(), f.end(), [](const Frag& a, const Frag& b) { return a.inten > b.inten; });
          f.resize(max_fragments_);
        }
      }
      progress::add(static_cast<int64_t>(bt.size()), ms2_cost(s[0]->size()) * static_cast<double>(bt.size()));
    }
    }
    for (int64_t i = c0; i < c1; ++i) {
      lib.frag_start[i] = static_cast<int64_t>(lib.frag_mz.size());
      for (const Frag& f : frags[i - c0]) {
        lib.frag_mz.push_back(f.mz); lib.frag_int.push_back(f.inten); lib.frag_type.push_back(f.type);
        lib.frag_num.push_back(f.num); lib.frag_charge.push_back(f.charge);
      }
      lib.frag_stop[i] = static_cast<int64_t>(lib.frag_mz.size());
    }
  }
}

// ---------------------------------------------------------------------------------------- decoys
namespace {

// Python's random.Random(seed) for a seed < 2**32: MT19937 seeded by init_by_array([seed]).
class PyRandom {
 public:
  explicit PyRandom(uint32_t seed) {
    init_genrand(19650218u);
    uint32_t i = 1;
    for (int k = kN; k; --k) {  // init_by_array with key length 1, j stays 0
      mt_[i] = (mt_[i] ^ ((mt_[i - 1] ^ (mt_[i - 1] >> 30)) * 1664525u)) + seed;
      ++i;
      if (i >= kN) { mt_[0] = mt_[kN - 1]; i = 1; }
    }
    for (int k = kN - 1; k; --k) {
      mt_[i] = (mt_[i] ^ ((mt_[i - 1] ^ (mt_[i - 1] >> 30)) * 1566083941u)) - i;
      ++i;
      if (i >= kN) { mt_[0] = mt_[kN - 1]; i = 1; }
    }
    mt_[0] = 0x80000000u;
  }
  uint32_t next() {
    if (mti_ >= kN) twist();
    uint32_t y = mt_[mti_++];
    y ^= y >> 11;
    y ^= (y << 7) & 0x9d2c5680u;
    y ^= (y << 15) & 0xefc60000u;
    y ^= y >> 18;
    return y;
  }
  // random._randbelow_with_getrandbits(n), n < 2**32
  uint32_t below(uint32_t n) {
    int k = 0;
    while ((n >> k) != 0) ++k;  // n.bit_length()
    uint32_t r = next() >> (32 - k);
    while (r >= n) r = next() >> (32 - k);
    return r;
  }
  template <class V>
  void shuffle(V& x) {
    for (size_t i = x.size(); i-- > 1;) std::swap(x[i], x[below(static_cast<uint32_t>(i + 1))]);
  }

 private:
  static constexpr int kN = 624, kM = 397;
  uint32_t mt_[kN];
  int mti_ = kN;
  void init_genrand(uint32_t s) {
    mt_[0] = s;
    for (int i = 1; i < kN; ++i) mt_[i] = 1812433253u * (mt_[i - 1] ^ (mt_[i - 1] >> 30)) + static_cast<uint32_t>(i);
  }
  void twist() {
    for (int k = 0; k < kN; ++k) {
      const uint32_t y = (mt_[k] & 0x80000000u) | (mt_[(k + 1) % kN] & 0x7fffffffu);
      mt_[k] = mt_[(k + kM) % kN] ^ (y >> 1) ^ ((y & 1u) ? 0x9908b0dfu : 0u);
    }
    mti_ = 0;
  }
};

}  // namespace

std::vector<Protein> shuffled_decoy_proteins(const std::vector<Protein>& proteins, uint32_t seed) {
  PyRandom rng(seed);
  std::unordered_map<std::string, std::string> decoy_of;  // tryptic segment -> its shuffled copy
  std::vector<Protein> out;
  out.reserve(proteins.size());
  for (const Protein& p : proteins) {
    Protein d;
    d.accession = "DECOY_" + p.accession;
    std::string seg;
    // The same segment gets the same decoy in every protein. Otherwise the near-copies of a protein in TrEMBL (or
    // isoforms), which share their target peptides, would each add decoys of their own: many more decoys than
    // targets. Repeats still draw from the generator, so the first occurrences do not depend on them.
    auto flush = [&]() {
      if (seg.empty()) return;
      std::string mixed = seg;
      rng.shuffle(mixed);
      d.sequence += decoy_of.emplace(seg, std::move(mixed)).first->second;
      seg.clear();
    };
    // an initiator Met stays in front (tools/entrapment.py shuffle_tryptic does the same), so decoys also get
    // Met-excised and protein N-terminal peptides
    const bool met = !p.sequence.empty() && p.sequence[0] == 'M';
    if (met) d.sequence = "M";
    for (size_t i = met ? 1 : 0; i < p.sequence.size(); ++i) {
      const char c = p.sequence[i];
      if (c == 'K' || c == 'R') {
        flush();
        d.sequence += c;
      } else {
        seg += c;
      }
    }
    flush();
    out.push_back(std::move(d));
  }
  return out;
}

}  // namespace fastdia
