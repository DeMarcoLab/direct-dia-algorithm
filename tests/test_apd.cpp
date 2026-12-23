// AlphaPeptDeep inference plumbing (src/apd.cpp). Numerical agreement with peptdeep itself needs the real
// weights and PyTorch; CI checks it with tools/apd_check.py. Here a model file with random weights tests
// shapes, scaling, and that results do not depend on batching or threads.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

#include "check.hpp"
#include "fastdia/apd.hpp"

using namespace fastdia;

namespace {

void put_u32(std::ofstream& f, uint32_t v) {
  const unsigned char b[4] = {static_cast<unsigned char>(v), static_cast<unsigned char>(v >> 8),
                              static_cast<unsigned char>(v >> 16), static_cast<unsigned char>(v >> 24)};
  f.write(reinterpret_cast<const char*>(b), 4);
}

// Writes a .fdmodel with every tensor fastdia reads, filled with small pseudo-random values.
std::string random_model() {
  std::vector<std::pair<std::string, std::vector<uint32_t>>> t = {
      {"ms2.input_nn.mod_nn.nn.weight", {2, 103}}, {"ms2.input_nn.aa_emb.weight", {27, 240}},
      {"ms2.input_nn.pos_encoder.pe", {1, 200, 248}}, {"ms2.meta_nn.nn.weight", {7, 9}}, {"ms2.meta_nn.nn.bias", {7}},
      {"ms2.output_nn.nn.0.weight", {64, 256}}, {"ms2.output_nn.nn.0.bias", {64}}, {"ms2.output_nn.nn.1.weight", {1}},
      {"ms2.output_nn.nn.2.weight", {4, 64}}, {"ms2.output_nn.nn.2.bias", {4}},
      {"rt.rt_encoder.mod_nn.nn.weight", {2, 103}}, {"rt.rt_encoder.hidden_nn.rnn_h0", {4, 1, 128}},
      {"rt.rt_encoder.hidden_nn.rnn_c0", {4, 1, 128}}, {"rt.rt_encoder.attn_sum.attn.0.weight", {1, 256}},
      {"rt.rt_decoder.nn.0.weight", {64, 256}}, {"rt.rt_decoder.nn.0.bias", {64}}, {"rt.rt_decoder.nn.1.weight", {1}},
      {"rt.rt_decoder.nn.2.weight", {1, 64}}, {"rt.rt_decoder.nn.2.bias", {1}}};
  for (int l = 0; l < 4; ++l) {
    const std::string p = "ms2.hidden_nn.bert.layer." + std::to_string(l) + ".";
    for (const char* n : {"attention.self.query", "attention.self.key", "attention.self.value", "attention.output.dense"}) {
      t.push_back({p + n + ".weight", {256, 256}});
      t.push_back({p + n + ".bias", {256}});
    }
    t.push_back({p + "attention.output.LayerNorm.weight", {256}});
    t.push_back({p + "attention.output.LayerNorm.bias", {256}});
    t.push_back({p + "intermediate.dense.weight", {1024, 256}});
    t.push_back({p + "intermediate.dense.bias", {1024}});
    t.push_back({p + "output.dense.weight", {256, 1024}});
    t.push_back({p + "output.dense.bias", {256}});
    t.push_back({p + "output.LayerNorm.weight", {256}});
    t.push_back({p + "output.LayerNorm.bias", {256}});
  }
  const char* conv[3] = {"cnn_short", "cnn_medium", "cnn_long"};
  for (int c = 0; c < 3; ++c) {
    t.push_back({std::string("rt.rt_encoder.input_cnn.") + conv[c] + ".weight", {35, 35, static_cast<uint32_t>(3 + 2 * c)}});
    t.push_back({std::string("rt.rt_encoder.input_cnn.") + conv[c] + ".bias", {35}});
  }
  for (int l = 0; l < 2; ++l)
    for (const char* sfx : {"", "_reverse"}) {
      const std::string s = "_l" + std::to_string(l) + sfx, p = "rt.rt_encoder.hidden_nn.rnn.";
      t.push_back({p + "weight_ih" + s, {512, static_cast<uint32_t>(l == 0 ? 140 : 256)}});
      t.push_back({p + "weight_hh" + s, {512, 128}});
      t.push_back({p + "bias_ih" + s, {512}});
      t.push_back({p + "bias_hh" + s, {512}});
    }
  const std::string path = "test_random.fdmodel";
  std::ofstream f(path, std::ios::binary);
  f.write("FDAPD001", 8);
  put_u32(f, 0);
  put_u32(f, static_cast<uint32_t>(t.size()));
  uint64_t state = 12345;
  for (const auto& [name, shape] : t) {
    put_u32(f, static_cast<uint32_t>(name.size()));
    f.write(name.data(), static_cast<std::streamsize>(name.size()));
    put_u32(f, static_cast<uint32_t>(shape.size()));
    size_t n = 1;
    for (uint32_t d : shape) { put_u32(f, d); n *= d; }
    const bool ln_gain = name.find("LayerNorm.weight") != std::string::npos;
    for (size_t i = 0; i < n; ++i) {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      const float u = static_cast<float>((state >> 40) & 0xffffff) / 16777216.0f - 0.5f;  // [-0.5, 0.5)
      const float v = ln_gain ? 1.0f + 0.1f * u : 0.1f * u;
      f.write(reinterpret_cast<const char*>(&v), 4);
    }
  }
  return path;
}

}  // namespace

TEST(apd_shuffled_decoys_match_python) {
  // Expected strings from tools/entrapment.py shuffle_tryptic with random.Random(20261216), proteins in order
  // (tools/diann_library.py decoy_fasta), so the C++ and Python routes predict the same decoys.
  std::vector<Protein> p(2);
  p[0].accession = "sp|P1|A_HUMAN";
  p[0].sequence =
      "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRL"
      "SPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDV"
      "RAPDYDDWUAIDGKPHRL";
  p[1].accession = "P2";
  p[1].sequence = "PEPTIDEKRAAA";
  const auto d = shuffled_decoy_proteins(p);
  CHECK(d.size() == 2);
  CHECK(d[0].accession == "DECOY_sp|P1|A_HUMAN");
  CHECK(d[0].sequence ==
        "MKYAAITKQRQVSIFKHSFSRQLEERASPLGIELLVQIRTQDGGSAVDLGENKQVAVKVKADHLFQVPESVLAAKWKRTGTMQAHGSDEGYLFLQHKLARPEDDRSE"
        "DQYWLHVWVDLSPREDGMGVRSLFQTKWAVTISIGAEKAHELVHTEQLLGPFSIDEAPSLFASEFQVARLDDYPAKGRERAIAKFLDVAGLGVGGIKHSLDGRHDVR"
        "AGWIPDDDDAYUKPHRL");
  CHECK(d[1].sequence == "PPEITDEKRAAA");
}

TEST(apd_shuffled_decoys_repeat_for_repeated_peptides) {
  // Near-copies of a protein (TrEMBL, isoforms) share target peptides, so they must share the decoys too.
  std::vector<Protein> p(3);
  p[0].accession = "A";
  p[0].sequence = "SAMPLEPEPTIDEKLLNGTVEQDSRWYHAGGTSPEDLNK";
  p[1].accession = "B";
  p[1].sequence = "LLNGTVEQDSRWYHAGGTSPEDLNK";
  p[2].accession = "C";
  p[2].sequence = "SAMPLEPEPTIDEKWYHAGGTSPEDLNK";
  const auto d = shuffled_decoy_proteins(p);
  CHECK(d[1].sequence == d[0].sequence.substr(14));
  CHECK(d[2].sequence == d[0].sequence.substr(0, 14) + d[0].sequence.substr(25));
  CHECK(d[0].sequence != p[0].sequence);
}

TEST(apd_instrument_groups) {
  std::string g;
  CHECK(ApdModel::instrument_index("Exploris480", &g) == 0 && g == "QE");
  CHECK(ApdModel::instrument_index("qehfx", &g) == 0 && g == "QE");
  CHECK(ApdModel::instrument_index("Astral", &g) == 1 && g == "Lumos");
  CHECK(ApdModel::instrument_index("timsTOF", &g) == 2);
  CHECK(ApdModel::instrument_index("something else", &g) == 1 && g == "Lumos");
}

TEST(apd_inference_shapes_and_batch_independence) {
  const std::string path = random_model();
  const ApdModel m(path);
  const std::vector<std::string> seqs = {"PEPTIDECK", "AmCDEFGHK", "LLLVVLLLR"};
  std::vector<const std::string*> ptr;
  for (const auto& s : seqs) ptr.push_back(&s);
  std::vector<std::vector<float>> all;
  m.predict_ms2_batch(ptr, {2, 3, 2}, 30.0, 1, all);
  CHECK(all.size() == 3);
  for (size_t i = 0; i < seqs.size(); ++i) {
    CHECK(all[i].size() == (seqs[i].size() - 1) * 4);
    float mx = 0;
    for (float v : all[i]) { CHECK(v >= 0 && std::isfinite(v)); mx = std::max(mx, v); }
    CHECK_NEAR(mx, 1.0, 1e-6);
    std::vector<std::vector<float>> one;  // same peptide alone: identical values
    m.predict_ms2_batch({ptr[i]}, {i == 1 ? 3 : 2}, 30.0, 1, one);
    CHECK(one[0] == all[i]);
  }
  // charge and NCE change the prediction
  std::vector<std::vector<float>> z3;
  m.predict_ms2_batch({ptr[0]}, {3}, 30.0, 1, z3);
  CHECK(z3[0] != all[0]);
  // RT: batching and order do not matter
  const std::vector<std::string> mixed = {"PEPTIDECK", "AK", "LLLVVLLLRAAAK", "PEPTIDECK", "AmCDEFGHK"};
  const auto rt = m.predict_rt(mixed);
  CHECK(rt.size() == mixed.size());
  CHECK(rt[0] == rt[3]);
  const auto rt1 = m.predict_rt({"AmCDEFGHK"});
  CHECK(rt1[0] == rt[4]);
  for (float v : rt) CHECK(v >= 0 && std::isfinite(v));
  std::remove(path.c_str());
}

TEST(apd_predictor_fills_library) {
  const std::string path = random_model();
  const ApdModel m(path);
  std::vector<Protein> prot(1);
  prot[0].accession = "P1";
  prot[0].sequence = "MSTNPKPQRKTKRNTNRRPQDVKFPGGGQIVGGVYLLPRRGPRLGVRATRK";
  DigestParams dp;
  dp.min_mz = 300;
  Library lib = digest(prot, dp);
  CHECK(lib.size() > 0);
  ApdPredictor pred(m, 30.0, "Lumos", 12);
  FragmentParams fp;
  pred.predict(lib, fp);
  for (int64_t i = 0; i < lib.size(); ++i) {
    const int64_t nf = lib.frag_stop[i] - lib.frag_start[i];
    CHECK(nf > 0 && nf <= 12);
    for (int64_t k = lib.frag_start[i]; k < lib.frag_stop[i]; ++k) {
      CHECK(lib.frag_int[k] > 0);
      CHECK(lib.frag_num[k] >= fp.min_ion_number);
      CHECK(lib.frag_charge[k] == 1 || lib.frag_charge[k] < lib.charge[i]);
    }
  }
  CHECK(pred.description().find("Lumos") != std::string::npos);
  std::remove(path.c_str());
}
