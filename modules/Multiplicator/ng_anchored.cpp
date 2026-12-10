// A^2, A^4, ... A^P by squaring with the row-anchored product (multAnchored).
//
// usage: ng_anchored <compressed> <bicliques> P [--check K] [--min-area A]
//                    [--min-side S] [--save]
//   --check K   compare K random rows of every power with a direct computation
//               (P steps over the expanded input) and count repeated cells
//   --save      write <compressed>_anch<p>_cm.bin and <bicliques>_anch<p>_cb.bin
//   --approx N  after every product, N passes of absorbResidual (approximate
//               fusion: similar residual rows -> new bicliques)
//   --approx-input  also apply it to the input before the first product
// Run under LD_PRELOAD=libmemtrack.so (repo clean/paper) for heap marks.
#include "anchored_boolean.hpp"
#include "biclique_boolean.hpp"
#include "matrix_boolean.hpp"
#include "multiplicator_boolean.hpp"
#include "Utils.hpp"

#include <algorithm>
#include <chrono>
#include <cstring>
#include <dlfcn.h>
#include <iostream>
#include <random>
#include <string>
#include <vector>

static void memMark(const std::string& label)
{
  typedef void (*markfn)(const char*);
  static markfn f = (markfn)dlsym(RTLD_DEFAULT, "memtrack_mark");
  if (f) f(label.c_str());
}

// row i of a csr_matrix (row_id sorted), appended to out
static void csrRow(const csr_matrix* M, uint32_t i, std::vector<uint32_t>& out)
{
  auto it = std::lower_bound(M->row_id.begin(), M->row_id.end(), i);
  if (it == M->row_id.end() or *it != i) return;
  size_t r = it - M->row_id.begin();
  out.insert(out.end(), M->col_ind.begin() + M->row_ptr[r], M->col_ind.begin() + M->row_ptr[r + 1]);
}

static void check(const csr_matrix* F, Matrix* R, Biclique* B, int p, int K)
{
  std::mt19937 rng(12345 + p);
  std::uniform_int_distribution<size_t> pick(0, F->row_id.size() - 1);
  uint64_t bad = 0, stored = 0, distinct = 0;
  std::vector<uint32_t> cur, nxt, got;
  for (int s = 0; s < K; s++) {
    uint32_t i = F->row_id[pick(rng)];
    cur.assign(1, i);
    for (int step = 0; step < p; step++) {
      nxt.clear();
      for (uint32_t v : cur) csrRow(F, v, nxt);
      std::sort(nxt.begin(), nxt.end());
      nxt.erase(std::unique(nxt.begin(), nxt.end()), nxt.end());
      cur.swap(nxt);
    }
    got.clear();
    csrRow(R->get_csr(), i, got);
    auto& M = *B->get_marks();
    auto m = std::lower_bound(M.begin(), M.end(), i, [](const auto& a, uint32_t v) { return a.first < v; });
    if (m != M.end() and m->first == i)
      for (uint32_t l : m->second) {
        auto& C = *B->get_csr()->at(l)->col_ind;
        got.insert(got.end(), C.begin(), C.end());
      }
    stored += got.size();
    std::sort(got.begin(), got.end());
    got.erase(std::unique(got.begin(), got.end()), got.end());
    distinct += got.size();
    if (got != cur) bad++;
  }
  std::cout << "A^" << p << " check " << K << " rows: " << (bad ? "MISMATCH " : "ok ") << bad
            << ", stored " << stored << ", distinct " << distinct << ", repeated " << stored - distinct
            << std::endl;
}

int main(int argc, char const* argv[])
{
  if (argc < 4) {
    std::cerr << "usage: ng_anchored <compressed> <bicliques> P [--check K] [--min-area A] "
                 "[--min-side S] [--save] [--approx N] [--approx-input]\n";
    return 1;
  }
  int P = std::stoi(argv[3]), K = 0;
  uint64_t minArea = 100;
  uint32_t minSide = 1;
  bool save = false, approxInput = false;
  int approx = 0;
  for (int i = 4; i < argc; i++) {
    if (!strcmp(argv[i], "--check") and i + 1 < argc) K = std::stoi(argv[++i]);
    else if (!strcmp(argv[i], "--min-area") and i + 1 < argc) minArea = std::stoull(argv[++i]);
    else if (!strcmp(argv[i], "--min-side") and i + 1 < argc) minSide = std::stoul(argv[++i]);
    else if (!strcmp(argv[i], "--save")) save = true;
    else if (!strcmp(argv[i], "--approx") and i + 1 < argc) approx = std::stoi(argv[++i]);
    else if (!strcmp(argv[i], "--approx-input")) approxInput = true;
  }

  std::string pathM = argv[1], pathB = argv[2];
  Matrix* X = new Matrix(pathM);
  Biclique* bx = new Biclique(pathB);
  X->make_csr();
  bx->make_csr();
  csr_matrix* F = nullptr;  // expanded input, for --check
  if (K) {
    auto* fromBic = bx->toMatrix();
    F = csr_add(X->get_csr(), fromBic);
    delete fromBic;
  }
  auto sizes = [](const std::string& tag, Matrix* R, Biclique* B) {
    const csr_matrix* RC = R->get_csr();
    uint64_t sc = 0, cells = 0, nb = 0, rows = RC->row_id.size(), E = RC->nEdges();
    for (auto* b : *B->get_csr()) {
      nb++;
      sc += b->row_id->size() + b->col_ind->size();
      cells += (uint64_t)b->row_id->size() * b->col_ind->size();
    }
    uint64_t cm = 4 + 8 * rows + 4 * E, cb = nb * 9 + 4 * sc;
    std::cout << tag << ": residual edges " << E << " (" << 100.0 * E / (E + cells) << "%), bicliques "
              << nb << ", biclique cells " << cells << ", edges " << E + cells << ", sum S+C " << sc
              << ", words " << sc + 2 * E << ", file bytes cm " << cm << " cb " << cb
              << ", bpe (file) " << 8.0 * (cm + cb) / (E + cells) << std::endl;
  };
  auto absorb = [&](const std::string& tag, Matrix* R, Biclique* B) {
    AbsorbStats ab;
    auto t0 = std::chrono::steady_clock::now();
    absorbResidual(R, B, approx, minArea, 256, &ab);
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << tag << " approx: time " << s << " s, residual " << ab.cellsBefore << " -> "
              << ab.cellsAfter << ", new bicliques " << ab.bicliques << ", clusters " << ab.clusters
              << std::endl;
  };
  if (approx and approxInput) {
    sizes("A", X, bx);
    absorb("A", X, bx);
    sizes("A", X, bx);
  }
  memMark("load");

  for (int p = 2; p <= P; p *= 2) {
    memMark("A^" + std::to_string(p) + " before");
    Matrix* R = nullptr;
    Biclique* B = nullptr;
    AnchoredStats st;
    auto t0 = std::chrono::steady_clock::now();
    multAnchored(X, bx, X, bx, R, B, minArea, minSide, &st);
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    memMark("A^" + std::to_string(p) + " product");

    std::cout << "A^" << p << ": time " << s << " s, anchors " << st.anchors << ", cells after (a) "
              << st.cellsA << ", work (a) " << st.opsA << ", pieces " << st.pieces << ", fused "
              << st.fused << std::endl;
    std::string tag = "A^" + std::to_string(p);
    sizes(tag, R, B);
    if (approx) {
      absorb(tag, R, B);
      memMark(tag + " approx");
      sizes(tag, R, B);
    }
    if (K) check(F, R, B, p, K);
    if (save) {
      R->saveBin(utils::modify_path(pathM, "_anch" + std::to_string(p) + "_cm.bin"));
      B->saveBin(utils::modify_path(pathB, "_anch" + std::to_string(p) + "_cb.bin"));
    }
    delete X;  // the result owns its arrays: the factors are not needed
    delete bx;
    X = R;
    bx = B;
  }
  delete X;
  delete bx;
  delete F;
  return 0;
}
