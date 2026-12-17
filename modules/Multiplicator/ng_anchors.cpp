// Row-anchored matrix squaring (A^2, A^4, ..., A^P) without repeated edges,
// built on top of portable-opts-main.
//
// Usage:
//   ./ng_anchors <compressed.bin> <bicliques.bin> [P] [options]
//     --power P       target power of 2 by squaring: 2, 4, 8, ... (default 2)
//     --expand        expand final A^P to full CSR and save *_Full.bin
//     --no-expand     do not expand final A^P (default)
//     --no-save       do not write *_cm.bin / *_cb.bin (nor *_Full.bin)
//     --min-area A    minimum rows*cols for output bicliques (default 100)
//     --min-side S    output bicliques require > S rows and cols (default 1)
//     --check K       verify K random rows against P-step walk on input

#include "AnchorMatrix.hpp"
#include "Utils.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace
{

void usage(const char* prog)
{
  std::cerr << "Usage: " << prog << " <compressed.bin> <bicliques.bin> [P] [options]\n"
            << "  --power P       compute A^2, A^4, ... up to A^P by squaring (default 2)\n"
            << "  --expand        also expand final A^P to full CSR (*_Full.bin)\n"
            << "  --no-expand     skip full CSR expansion (default)\n"
            << "  --no-save       do not save output files\n"
            << "  --min-area N    minimum rows*cols for output biclique (default 100)\n"
            << "  --min-side N    output bicliques need > N rows and cols (default 1)\n"
            << "  --check K       spot-check K random rows against direct P-step product\n";
  std::exit(1);
}

void csrRow(const csr_matrix* M, uint32_t i, std::vector<uint32_t>& out)
{
  auto it = std::lower_bound(M->row_id.begin(), M->row_id.end(), i);
  if (it == M->row_id.end() or *it != i) return;
  size_t r = static_cast<size_t>(it - M->row_id.begin());
  out.insert(out.end(), M->col_ind.begin() + M->row_ptr[r], M->col_ind.begin() + M->row_ptr[r + 1]);
}

void anchorRow(const anchorspp::AnchorMatrix& M, uint32_t i, std::vector<uint32_t>& out)
{
  out.clear();
  for (uint32_t k = 0; k < M.size(); k++) {
    const uint32_t* sk = M.S(k);
    uint32_t ns = M.nS(k);
    if (std::binary_search(sk, sk + ns, i))
      out.insert(out.end(), M.C(k), M.C(k) + M.nC(k));
  }
}

void checkRows(const csr_matrix* F, const anchorspp::AnchorMatrix& R, int p, int K)
{
  if (F->row_id.empty()) return;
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
    anchorRow(R, i, got);
    stored += got.size();
    std::sort(got.begin(), got.end());
    got.erase(std::unique(got.begin(), got.end()), got.end());
    distinct += got.size();
    if (got != cur) bad++;
  }
  std::cout << "A^" << p << " check " << K << " rows: " << (bad ? "MISMATCH " : "ok ") << bad
            << ", stored " << stored << ", distinct " << distinct
            << ", repeated " << (stored - distinct) << std::endl;
}

}  // namespace

int main(int argc, char const* argv[])
{
  if (argc < 3) usage(argv[0]);

  std::string pathM = argv[1];
  std::string pathB = argv[2];
  int power = 2;
  int checkK = 0;
  uint64_t minArea = 100;
  uint32_t minSide = 1;
  bool expand = false;
  bool save = true;

  int argi = 3;
  if (argi < argc and argv[argi][0] != '-') {
    power = std::stoi(argv[argi++]);
  }
  for (; argi < argc; argi++) {
    if (!std::strcmp(argv[argi], "--power") and argi + 1 < argc)
      power = std::stoi(argv[++argi]);
    else if (!std::strcmp(argv[argi], "--expand"))
      expand = true;
    else if (!std::strcmp(argv[argi], "--no-expand"))
      expand = false;
    else if (!std::strcmp(argv[argi], "--no-save"))
      save = false;
    else if (!std::strcmp(argv[argi], "--min-area") and argi + 1 < argc)
      minArea = std::stoull(argv[++argi]);
    else if (!std::strcmp(argv[argi], "--min-side") and argi + 1 < argc)
      minSide = std::stoul(argv[++argi]);
    else if (!std::strcmp(argv[argi], "--check") and argi + 1 < argc)
      checkK = std::stoi(argv[++argi]);
    else
      usage(argv[0]);
  }

  if (power < 2 or (power & (power - 1)) != 0) {
    std::cerr << "Error: --power P must be a power of 2 >= 2 (got " << power << ")\n";
    return 1;
  }

  auto tLoad0 = std::chrono::steady_clock::now();
  anchorspp::AnchorMatrix X = anchorspp::AnchorMatrix::fromFiles(pathM, pathB);
  double tLoad = std::chrono::duration<double>(std::chrono::steady_clock::now() - tLoad0).count();
  anchorspp::CompactStats inSt = X.stats();
  std::cout << "# elapsed time (LOAD_ANCHORS): " << tLoad << "s\n";
  std::cout << "A: residual edges " << inSt.residualEdges << ", bicliques " << inSt.bicliques
            << ", biclique cells " << inSt.bicliqueCells << ", words " << inSt.words() << std::endl;

  csr_matrix* Fcheck = checkK ? X.toFullCsr() : nullptr;

  double totalMultTime = 0.0;
  anchorspp::CompactStats lastSt{};

  for (int p = 2; p <= power; p *= 2) {
    anchorspp::MultiplyStats mst{};
    auto t0 = std::chrono::steady_clock::now();
    {
      anchorspp::AnchorMatrix R = anchorspp::multiply(X, X, &mst);
      X = anchorspp::AnchorMatrix(0, 0);  // release previous power before compacting
      X = std::move(R);
    }
    lastSt = X.compact(minArea, minSide);
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    totalMultTime += dt;

    std::cout << "anchors " << mst.anchors << ", cells after (a) " << mst.cellsAfterA
              << ", work (a) " << mst.workA << ", pieces " << mst.pieces
              << ", fused " << mst.fused << ", cells " << mst.cells << std::endl;
    std::cout << "# elapsed time (ANCHORS_A^" << p << "): " << dt << "s" << std::endl;
    std::cout << "A^" << p << ": residual edges " << lastSt.residualEdges
              << ", bicliques " << lastSt.bicliques
              << ", biclique cells " << lastSt.bicliqueCells
              << ", edges " << lastSt.totalEdges()
              << ", repeated 0"
              << ", words " << lastSt.words()
              << ", file bytes cm " << lastSt.cmFileBytes()
              << " cb " << lastSt.cbFileBytes()
              << ", bpe (cm+cb) " << lastSt.bpeFile()
              << ", bpe (words) " << lastSt.bpeWords() << std::endl;

    if (checkK) checkRows(Fcheck, X, p, checkK);
  }

  std::cout << "# elapsed time (TOTAL): " << totalMultTime << "s" << std::endl;

  std::string suffix = "_anch" + std::to_string(power);
  std::string outCm = utils::modify_path(pathM, suffix + "_cm.bin");
  std::string outCb = utils::modify_path(pathB, suffix + "_cb.bin");

  if (save) {
    X.saveBins(outCm, outCb);
  }

  if (expand) {
    auto tExp0 = std::chrono::steady_clock::now();
    csr_matrix* fullCsr = X.toFullCsr();
    double dtExp = std::chrono::duration<double>(std::chrono::steady_clock::now() - tExp0).count();
    std::cout << "# elapsed time (EXPAND): " << dtExp << "s" << std::endl;

    Matrix fullMat;
    fullMat.set_csr(fullCsr);
    size_t nEdgesFull = fullCsr->nEdges();

    std::string outFull = utils::modify_path(pathM, suffix + "_Full.bin");
    if (save) {
      fullMat.saveBin(outFull);
    }

    if (nEdgesFull > 0) {
      double bpeCmCb = (double(lastSt.totalFileBytes()) * 8.0) / double(nEdgesFull);
      std::cout << "Bits per edge (cm+cb): " << bpeCmCb << std::endl;
      if (save) {
        std::ifstream fileFull(outFull, std::ios::binary | std::ios::ate);
        if (fileFull) {
          double bpeFull = (double(fileFull.tellg()) * 8.0) / double(nEdgesFull);
          std::cout << "Bits per edge (Full.bin): " << bpeFull << std::endl;
        }
      }
    }
  } else {
    std::cout << "Bits per edge (cm+cb): " << lastSt.bpeFile() << std::endl;
  }

  delete Fcheck;
  return 0;
}
