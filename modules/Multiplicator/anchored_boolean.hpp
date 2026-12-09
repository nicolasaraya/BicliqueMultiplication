#ifndef ANCHORED_BOOLEAN
#define ANCHORED_BOOLEAN

#include "matrix_boolean.hpp"
#include "biclique_boolean.hpp"

#include <cstdint>

// Row-anchored product with exact deduplication: every cell of X x Y is
// stored exactly once, either in the output residual or in one output biclique.
//
// (a) Anchors are the bicliques (S, C) of X plus every residual row i of X as a
//     star ({i}, Rx(i)). Each anchor yields ONE candidate S x D, with
//     D = union over t in C of Ry(t) and of the Cy of the bicliques in marks(Y)[t].
//     The four parts of Eq. (1) are computed together and S never changes.
// (b) Candidates are processed by decreasing |S|*|D|. The rows of each one are
//     grouped by signature (the candidates already processed that contain them)
//     and each group keeps D minus what its signature already covers.
// (c) Pieces with exactly the same columns are fused into one biclique.
// (d) A piece with |S|*|C| < minArea or min(|S|, |C|) <= minSide goes to the
//     output residual (CSR); the rest are output bicliques (own arrays + marks).
//
// X and Y need their CSR (make_csr) and their bicliques read (make_csr), with
// marks. X and Y may be the same objects (squaring). Inputs are not modified.

struct AnchoredStats
{
  uint64_t anchors = 0;  // bicliques of X + residual rows of X
  uint64_t cellsA = 0;   // cells of the candidates, before deduplication
  uint64_t opsA = 0;     // elements of Y read to build the candidates
  uint64_t pieces = 0;   // after subtracting what is covered
  uint64_t fused = 0;    // after fusing equal columns
  uint64_t cells = 0;    // cells of the result (= its edges, no repeats)
};

void multAnchored(Matrix* X, Biclique* bx, Matrix* Y, Biclique* by,
                  Matrix*& outMatrix, Biclique*& outBiclique,
                  uint64_t minArea = 100, uint32_t minSide = 1,
                  AnchoredStats* stats = nullptr);

#endif
