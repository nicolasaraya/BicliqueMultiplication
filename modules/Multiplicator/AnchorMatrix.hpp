#ifndef INCLUDED_AnchorMatrix_hpp
#define INCLUDED_AnchorMatrix_hpp

// Flat row-anchored representation and deduplicated boolean matrix product
// built on top of BicliqueMultiplication (portable-opts-main).
//
// An anchor is a block S x C: every row of S has every column of C.
// Both bicliques (S, C) and residual rows ({i}, R(i)) are stored uniformly in
// four flat arrays:
//
//     S_k = rows_[spos_[k] .. spos_[k+1])   (sorted)
//     C_k = cols_[cpos_[k] .. cpos_[k+1])   (sorted)
//
// After multiply() + compact(), anchors 0 .. nbics()-1 are the output
// bicliques and anchors nbics() .. size()-1 are the 1-row CSR residual entries
// ({r}, R(r)) in increasing row order, with zero repeated cells anywhere.

#include "biclique_boolean.hpp"
#include "matrix_boolean.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace anchorspp
{

struct MultiplyStats
{
  uint32_t anchors = 0;
  uint64_t cellsAfterA = 0;
  uint64_t workA = 0;
  size_t pieces = 0;
  size_t fused = 0;
  uint64_t cells = 0;
};

struct CompactStats
{
  uint64_t residualRows = 0;
  uint64_t residualEdges = 0;
  uint64_t bicliques = 0;
  uint64_t bicliqueCells = 0;
  uint64_t sumS = 0;
  uint64_t sumC = 0;

  uint64_t sumSC() const { return sumS + sumC; }
  uint64_t totalEdges() const { return residualEdges + bicliqueCells; }
  uint64_t words() const { return 2ULL * residualEdges + sumSC(); }
  uint64_t cmFileBytes() const { return 4ULL + 8ULL * residualRows + 4ULL * residualEdges; }
  uint64_t cbFileBytes() const { return 9ULL * bicliques + 4ULL * sumSC(); }
  uint64_t totalFileBytes() const { return cmFileBytes() + cbFileBytes(); }
  double bpeFile() const
  {
    return totalEdges() ? (8.0 * double(totalFileBytes())) / double(totalEdges()) : 0.0;
  }
  double bpeWords() const
  {
    return totalEdges() ? (32.0 * double(words())) / double(totalEdges()) : 0.0;
  }
};

class AnchorMatrix
{
public:
  AnchorMatrix(uint32_t height = 0, uint32_t width = 0);

  // Build from in-memory Matrix + Biclique objects
  static AnchorMatrix fromBicliqueMatrix(Matrix* M, Biclique* B);

  // Stream directly from _compressed.bin + _bicliques.bin (falls back to
  // fromBicliqueMatrix for .txt or delta16 inputs)
  static AnchorMatrix fromFiles(const std::string& cmPath, const std::string& cbPath);

  uint32_t height() const { return height_; }
  uint32_t width() const { return width_; }
  uint32_t size() const { return static_cast<uint32_t>(spos_.size() - 1); }
  uint32_t nbics() const { return nbics_; }

  const uint32_t* S(uint32_t k) const { return rows_.data() + spos_[k]; }
  uint32_t nS(uint32_t k) const { return static_cast<uint32_t>(spos_[k + 1] - spos_[k]); }
  const uint32_t* C(uint32_t k) const { return cols_.data() + cpos_[k]; }
  uint32_t nC(uint32_t k) const { return static_cast<uint32_t>(cpos_[k + 1] - cpos_[k]); }

  uint64_t rowEntries() const { return rows_.size(); }
  uint64_t colEntries() const { return cols_.size(); }

  void reserve(size_t anchors, uint64_t rowEntries, uint64_t colEntries);
  void addAnchor(const uint32_t* S, uint32_t nS, const uint32_t* C, uint32_t nC);

  // Partitions disjoint pieces into [0..nbics_) large bicliques and
  // [nbics_..size()) merged 1-row CSR residual anchors ({r}, R(r)).
  CompactStats compact(uint64_t minArea = 100, uint32_t minSide = 1);

  // Computes CompactStats on an already-compacted AnchorMatrix.
  CompactStats stats() const;

  // Writes _cm.bin and _cb.bin in the exact binary format of Matrix::saveBin
  // and Biclique::saveBin (requires compacted AnchorMatrix).
  void saveBins(const std::string& cmPath, const std::string& cbPath) const;

  // Materializes the full expanded CSR matrix (requires disjoint anchors).
  csr_matrix* toFullCsr() const;

  // Converts compacted AnchorMatrix back into Matrix* + Biclique* objects.
  void toBicliqueMatrix(Matrix*& outMatrix, Biclique*& outBiclique) const;

private:
  uint32_t height_ = 0;
  uint32_t width_ = 0;
  uint32_t nbics_ = 0;
  std::vector<uint64_t> spos_, cpos_;
  std::vector<uint32_t> rows_, cols_;
};

// Deduplicated row-anchored product A x B (output anchors are pairwise disjoint;
// call compact() afterwards to merge small pieces into CSR residual rows).
AnchorMatrix multiply(const AnchorMatrix& A, const AnchorMatrix& B, MultiplyStats* stats = nullptr);

// Drop-in C++ API matching powBicl signature on Matrix* and Biclique*.
void powBiclAnchors(Matrix* matrix, Biclique* biclique,
                    Matrix*& outMatrix, Biclique*& outBiclique,
                    uint64_t minArea = 100, uint32_t minSide = 1,
                    MultiplyStats* stats = nullptr);

}  // namespace anchorspp

#endif
