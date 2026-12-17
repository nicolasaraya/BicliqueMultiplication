#include "AnchorMatrix.hpp"
#include "SignatureTree.hpp"
#include "Utils.hpp"

#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace anchorspp
{

using Vec = std::vector<uint32_t>;

AnchorMatrix::AnchorMatrix(uint32_t height, uint32_t width)
  : height_(height), width_(width), nbics_(0), spos_{0}, cpos_{0}
{
}

void AnchorMatrix::reserve(size_t anchors, uint64_t rowEntries, uint64_t colEntries)
{
  spos_.reserve(anchors + 1);
  cpos_.reserve(anchors + 1);
  rows_.reserve(rowEntries);
  cols_.reserve(colEntries);
}

void AnchorMatrix::addAnchor(const uint32_t* S, uint32_t nS, const uint32_t* C, uint32_t nC)
{
  if (nS == 0 or nC == 0) return;
  rows_.insert(rows_.end(), S, S + nS);
  cols_.insert(cols_.end(), C, C + nC);
  spos_.push_back(rows_.size());
  cpos_.push_back(cols_.size());
}

AnchorMatrix AnchorMatrix::fromBicliqueMatrix(Matrix* M, Biclique* B)
{
  csr_matrix* R = M->make_csr();
  B->make_csr();
  auto& bics = *B->get_csr();

  uint32_t maxId = 0;
  uint64_t ns = R->row_id.size(), nc = R->col_ind.size();
  for (uint32_t r : R->row_id)
    if (r > maxId) maxId = r;
  for (uint32_t c : R->col_ind)
    if (c > maxId) maxId = c;
  for (auto* b : bics) {
    ns += b->row_id->size();
    nc += b->col_ind->size();
    for (uint32_t r : *b->row_id)
      if (r > maxId) maxId = r;
    for (uint32_t c : *b->col_ind)
      if (c > maxId) maxId = c;
  }

  uint32_t dim = (ns > 0 or nc > 0) ? (maxId + 1) : 0;
  AnchorMatrix A(dim, dim);
  A.reserve(bics.size() + R->row_id.size(), ns, nc);

  for (auto* b : bics) {
    if (b->row_id->empty() or b->col_ind->empty()) continue;
    size_t s0 = A.rows_.size(), c0 = A.cols_.size();
    A.addAnchor(b->row_id->data(), b->row_id->size(), b->col_ind->data(), b->col_ind->size());
    if (not std::is_sorted(A.rows_.begin() + s0, A.rows_.end()))
      std::sort(A.rows_.begin() + s0, A.rows_.end());
    if (not std::is_sorted(A.cols_.begin() + c0, A.cols_.end()))
      std::sort(A.cols_.begin() + c0, A.cols_.end());
  }
  A.nbics_ = A.size();

  for (size_t i = 0; i < R->row_id.size(); i++) {
    uint32_t len = static_cast<uint32_t>(R->row_ptr[i + 1] - R->row_ptr[i]);
    if (len == 0) continue;
    size_t c0 = A.cols_.size();
    A.addAnchor(&R->row_id[i], 1, R->col_ind.data() + R->row_ptr[i], len);
    if (not std::is_sorted(A.cols_.begin() + c0, A.cols_.end()))
      std::sort(A.cols_.begin() + c0, A.cols_.end());
  }
  return A;
}

AnchorMatrix AnchorMatrix::fromFiles(const std::string& cmPath, const std::string& cbPath)
{
  if (cmPath.find("delta16") != std::string::npos or
      utils::validateExtension(cmPath, "txt") or
      utils::validateExtension(cbPath, "txt")) {
    Matrix m(cmPath);
    Biclique b(cbPath);
    return fromBicliqueMatrix(&m, &b);
  }

  AnchorMatrix A(0, 0);
  uint32_t maxId = 0;

  // 1. Stream bicliques from cbPath
  {
    FILE* fb = std::fopen(cbPath.c_str(), "rb");
    if (not fb) throw std::runtime_error("Cannot open bicliques file: " + cbPath);
    std::vector<char> vbuf(1 << 18);
    std::setvbuf(fb, vbuf.data(), _IOFBF, vbuf.size());

    uint32_t ss = 0;
    while (std::fread(&ss, sizeof(uint32_t), 1, fb) == 1) {
      size_t s0 = A.rows_.size();
      A.rows_.resize(s0 + ss);
      if (ss > 0 and std::fread(A.rows_.data() + s0, sizeof(uint32_t), ss, fb) != ss) {
        std::fclose(fb);
        throw std::runtime_error("Truncated bicliques file (S): " + cbPath);
      }
      uint32_t cs = 0;
      if (std::fread(&cs, sizeof(uint32_t), 1, fb) != 1) {
        std::fclose(fb);
        throw std::runtime_error("Truncated bicliques file (C len): " + cbPath);
      }
      size_t c0 = A.cols_.size();
      A.cols_.resize(c0 + cs);
      if (cs > 0 and std::fread(A.cols_.data() + c0, sizeof(uint32_t), cs, fb) != cs) {
        std::fclose(fb);
        throw std::runtime_error("Truncated bicliques file (C): " + cbPath);
      }
      if (ss == 0 or cs == 0) {
        A.rows_.resize(s0);
        A.cols_.resize(c0);
        continue;
      }
      for (size_t i = s0; i < s0 + ss; i++)
        if (A.rows_[i] > maxId) maxId = A.rows_[i];
      for (size_t i = c0; i < c0 + cs; i++)
        if (A.cols_[i] > maxId) maxId = A.cols_[i];
      if (not std::is_sorted(A.rows_.begin() + s0, A.rows_.end()))
        std::sort(A.rows_.begin() + s0, A.rows_.end());
      if (not std::is_sorted(A.cols_.begin() + c0, A.cols_.end()))
        std::sort(A.cols_.begin() + c0, A.cols_.end());
      A.spos_.push_back(A.rows_.size());
      A.cpos_.push_back(A.cols_.size());
    }
    std::fclose(fb);
  }
  A.nbics_ = A.size();

  // 2. Stream residual CSR from cmPath
  {
    FILE* fm = std::fopen(cmPath.c_str(), "rb");
    if (not fm) throw std::runtime_error("Cannot open matrix file: " + cmPath);
    std::vector<char> vbuf(1 << 18);
    std::setvbuf(fm, vbuf.data(), _IOFBF, vbuf.size());

    std::fseek(fm, 0, SEEK_END);
    long fsz = std::ftell(fm);
    std::fseek(fm, 0, SEEK_SET);

    uint32_t nrows = 0;
    if (fsz >= 4 and std::fread(&nrows, sizeof(uint32_t), 1, fm) == 1) {
      uint64_t estCols = (fsz > 4 + 8L * nrows) ? static_cast<uint64_t>((fsz - 4 - 8L * nrows) / 4) : 0;
      A.spos_.reserve(A.spos_.size() + nrows);
      A.cpos_.reserve(A.cpos_.size() + nrows);
      A.rows_.reserve(A.rows_.size() + nrows);
      A.cols_.reserve(A.cols_.size() + estCols);

      for (uint32_t i = 0; i < nrows; i++) {
        uint32_t hdr[2];
        if (std::fread(hdr, sizeof(uint32_t), 2, fm) != 2) {
          std::fclose(fm);
          throw std::runtime_error("Truncated matrix row header: " + cmPath);
        }
        uint32_t rid = hdr[0], sz = hdr[1];
        if (sz == 0) continue;
        if (rid > maxId) maxId = rid;
        size_t c0 = A.cols_.size();
        A.cols_.resize(c0 + sz);
        if (std::fread(A.cols_.data() + c0, sizeof(uint32_t), sz, fm) != sz) {
          std::fclose(fm);
          throw std::runtime_error("Truncated matrix row cols: " + cmPath);
        }
        for (size_t j = c0; j < c0 + sz; j++)
          if (A.cols_[j] > maxId) maxId = A.cols_[j];
        if (not std::is_sorted(A.cols_.begin() + c0, A.cols_.end()))
          std::sort(A.cols_.begin() + c0, A.cols_.end());
        A.rows_.push_back(rid);
        A.spos_.push_back(A.rows_.size());
        A.cpos_.push_back(A.cols_.size());
      }
    }
    std::fclose(fm);
  }

  uint32_t dim = (A.size() > 0) ? (maxId + 1) : 0;
  A.height_ = dim;
  A.width_ = dim;
  return A;
}

CompactStats AnchorMatrix::compact(uint64_t minArea, uint32_t minSide)
{
  auto isSmall = [&](uint32_t ns, uint32_t nc) -> bool {
    return (uint64_t(ns) * nc < minArea) or (ns <= minSide) or (nc <= minSide);
  };

  uint32_t nbics = 0;
  uint64_t bicRows = 0, bicCols = 0, bicCells = 0, resEdges = 0;
  std::vector<uint32_t> deg(height_, 0);
  const uint32_t nAnch = size();

  for (uint32_t k = 0; k < nAnch; k++) {
    uint32_t ns = nS(k), nc = nC(k);
    if (ns == 0 or nc == 0) continue;
    if (not isSmall(ns, nc)) {
      nbics++;
      bicRows += ns;
      bicCols += nc;
      bicCells += uint64_t(ns) * nc;
    } else {
      const uint32_t* sk = S(k);
      for (uint32_t x = 0; x < ns; x++) deg[sk[x]] += nc;
      resEdges += uint64_t(ns) * nc;
    }
  }

  uint32_t resRows = 0;
  for (uint32_t r = 0; r < height_; r++)
    if (deg[r] > 0) resRows++;

  std::vector<uint64_t> newSpos, newCpos;
  Vec newRows, newCols;
  newSpos.reserve(size_t(nbics) + resRows + 1);
  newCpos.reserve(size_t(nbics) + resRows + 1);
  newRows.reserve(bicRows + resRows);
  newCols.resize(bicCols + resEdges);
  newSpos.push_back(0);
  newCpos.push_back(0);

  uint64_t colOff = 0;
  for (uint32_t k = 0; k < nAnch; k++) {
    uint32_t ns = nS(k), nc = nC(k);
    if (ns == 0 or nc == 0) continue;
    if (not isSmall(ns, nc)) {
      newRows.insert(newRows.end(), S(k), S(k) + ns);
      std::memcpy(newCols.data() + colOff, C(k), nc * sizeof(uint32_t));
      colOff += nc;
      newSpos.push_back(newRows.size());
      newCpos.push_back(colOff);
    }
  }

  std::vector<uint64_t> cursor(height_, 0);
  for (uint32_t r = 0; r < height_; r++) {
    if (deg[r] > 0) {
      cursor[r] = colOff;
      colOff += deg[r];
      newRows.push_back(r);
      newSpos.push_back(newRows.size());
      newCpos.push_back(colOff);
    }
  }
  {
    std::vector<uint32_t>().swap(deg);
  }

  for (uint32_t k = 0; k < nAnch; k++) {
    uint32_t ns = nS(k), nc = nC(k);
    if (ns == 0 or nc == 0) continue;
    if (isSmall(ns, nc)) {
      const uint32_t* sk = S(k);
      const uint32_t* ck = C(k);
      for (uint32_t x = 0; x < ns; x++) {
        uint32_t r = sk[x];
        std::memcpy(newCols.data() + cursor[r], ck, nc * sizeof(uint32_t));
        cursor[r] += nc;
      }
    }
  }
  {
    std::vector<uint64_t>().swap(cursor);
  }

  const uint32_t totalAnch = nbics + resRows;
  for (uint32_t a = nbics; a < totalAnch; a++)
    std::sort(newCols.begin() + newCpos[a], newCols.begin() + newCpos[a + 1]);

  nbics_ = nbics;
  spos_.swap(newSpos);
  cpos_.swap(newCpos);
  rows_.swap(newRows);
  cols_.swap(newCols);

  return CompactStats{resRows, resEdges, nbics, bicCells, bicRows, bicCols};
}

CompactStats AnchorMatrix::stats() const
{
  CompactStats st{};
  st.bicliques = nbics_;
  for (uint32_t k = 0; k < nbics_; k++) {
    uint32_t ns = nS(k), nc = nC(k);
    st.sumS += ns;
    st.sumC += nc;
    st.bicliqueCells += uint64_t(ns) * nc;
  }
  const uint32_t totalAnch = size();
  st.residualRows = totalAnch - nbics_;
  for (uint32_t k = nbics_; k < totalAnch; k++)
    st.residualEdges += nC(k);
  return st;
}

void AnchorMatrix::saveBins(const std::string& cmPath, const std::string& cbPath) const
{
  const uint32_t totalAnch = size();
  const uint32_t resNodes = totalAnch - nbics_;
  uint64_t resEdges = 0;
  for (uint32_t k = nbics_; k < totalAnch; k++) resEdges += nC(k);

  std::cout << "Saving: " << cmPath << std::endl;
  std::cout << "Edges: " << resEdges << std::endl;
  std::cout << "Nodes: " << resNodes << std::endl;
  {
    FILE* fm = std::fopen(cmPath.c_str(), "wb");
    if (not fm) throw std::runtime_error("Cannot write matrix file: " + cmPath);
    std::vector<char> vbuf(1 << 18);
    std::setvbuf(fm, vbuf.data(), _IOFBF, vbuf.size());
    std::fwrite(&resNodes, sizeof(uint32_t), 1, fm);
    for (uint32_t k = nbics_; k < totalAnch; k++) {
      uint32_t id = S(k)[0];
      uint32_t sz = nC(k);
      std::fwrite(&id, sizeof(uint32_t), 1, fm);
      std::fwrite(&sz, sizeof(uint32_t), 1, fm);
      std::fwrite(C(k), sizeof(uint32_t), sz, fm);
    }
    std::fclose(fm);
  }

  std::cout << "Saving: " << cbPath << std::endl;
  uint64_t bicEdges = 0, bicNodes = 0;
  {
    FILE* fb = std::fopen(cbPath.c_str(), "wb");
    if (not fb) throw std::runtime_error("Cannot write bicliques file: " + cbPath);
    std::vector<char> vbuf(1 << 18);
    std::setvbuf(fb, vbuf.data(), _IOFBF, vbuf.size());
    const char nl = '\n';
    for (uint32_t k = 0; k < nbics_; k++) {
      uint32_t ss = nS(k), cs = nC(k);
      std::fwrite(&ss, sizeof(uint32_t), 1, fb);
      std::fwrite(S(k), sizeof(uint32_t), ss, fb);
      std::fwrite(&cs, sizeof(uint32_t), 1, fb);
      std::fwrite(C(k), sizeof(uint32_t), cs, fb);
      std::fwrite(&nl, 1, 1, fb);
      bicEdges += uint64_t(ss) * cs;
      bicNodes += ss;
    }
    std::fclose(fb);
  }
  std::cout << "Edges: " << bicEdges << std::endl;
  std::cout << "Nodes: " << bicNodes << std::endl;
  std::cout << "Bicliques: " << nbics_ << std::endl;
}

csr_matrix* AnchorMatrix::toFullCsr() const
{
  const uint32_t nAnch = size();
  std::vector<uint32_t> deg(height_, 0);
  uint64_t totalEdges = 0;
  for (uint32_t k = 0; k < nAnch; k++) {
    uint32_t ns = nS(k), nc = nC(k);
    const uint32_t* sk = S(k);
    for (uint32_t x = 0; x < ns; x++) deg[sk[x]] += nc;
    totalEdges += uint64_t(ns) * nc;
  }

  uint32_t nonEmpty = 0;
  for (uint32_t r = 0; r < height_; r++)
    if (deg[r] > 0) nonEmpty++;

  auto* csr = new csr_matrix();
  csr->row_id.reserve(nonEmpty);
  csr->row_ptr.reserve(size_t(nonEmpty) + 1);
  csr->row_ptr.push_back(0);
  csr->col_ind.resize(totalEdges);

  std::vector<uint64_t> cursor(height_, 0);
  uint64_t off = 0;
  for (uint32_t r = 0; r < height_; r++) {
    if (deg[r] > 0) {
      cursor[r] = off;
      off += deg[r];
      csr->row_id.push_back(r);
      csr->row_ptr.push_back(off);
      csr->max_row = r;
    }
  }
  {
    std::vector<uint32_t>().swap(deg);
  }

  for (uint32_t k = 0; k < nAnch; k++) {
    uint32_t ns = nS(k), nc = nC(k);
    const uint32_t* sk = S(k);
    const uint32_t* ck = C(k);
    for (uint32_t x = 0; x < ns; x++) {
      uint32_t r = sk[x];
      std::memcpy(csr->col_ind.data() + cursor[r], ck, nc * sizeof(uint32_t));
      cursor[r] += nc;
    }
  }
  {
    std::vector<uint64_t>().swap(cursor);
  }

  for (size_t i = 0; i < csr->row_id.size(); i++)
    std::sort(csr->col_ind.begin() + csr->row_ptr[i], csr->col_ind.begin() + csr->row_ptr[i + 1]);

  return csr;
}

void AnchorMatrix::toBicliqueMatrix(Matrix*& outMatrix, Biclique*& outBiclique) const
{
  const uint32_t totalAnch = size();
  const uint32_t resNodes = totalAnch - nbics_;
  uint64_t resEdges = 0;
  for (uint32_t k = nbics_; k < totalAnch; k++) resEdges += nC(k);

  auto* csr = new csr_matrix();
  csr->row_id.reserve(resNodes);
  csr->row_ptr.reserve(size_t(resNodes) + 1);
  csr->row_ptr.push_back(0);
  csr->col_ind.reserve(resEdges);
  for (uint32_t k = nbics_; k < totalAnch; k++) {
    uint32_t r = S(k)[0];
    csr->row_id.push_back(r);
    csr->col_ind.insert(csr->col_ind.end(), C(k), C(k) + nC(k));
    csr->row_ptr.push_back(csr->col_ind.size());
    csr->max_row = r;
  }
  outMatrix = new Matrix();
  outMatrix->set_csr(csr);

  auto* inters = new std::vector<Inters_Bicl>();
  inters->reserve(nbics_);
  for (uint32_t k = 0; k < nbics_; k++) {
    Inters_Bicl p;
    p.S.assign(S(k), S(k) + nS(k));
    p.C.assign(C(k), C(k) + nC(k));
    inters->push_back(std::move(p));
  }
  outBiclique = new Biclique(inters);
}

// ---- Core row-anchored deduplicated multiplication ---------------------------

namespace
{

uint32_t gallop(uint32_t key, const uint32_t* r, uint32_t lo, uint32_t n)
{
  uint32_t hi = lo, step = 1;
  while (hi < n and r[hi] < key) {
    lo = hi + 1;
    hi += step;
    step <<= 1;
  }
  if (hi > n) hi = n;
  return static_cast<uint32_t>(std::lower_bound(r + lo, r + hi, key) - r);
}

uint32_t setMinus(const uint32_t* a, uint32_t na, const uint32_t* b, uint32_t nb, uint32_t* out)
{
  uint32_t j = 0, k = 0;
  bool gal = nb > 30 * uint64_t(na);
  for (uint32_t i = 0; i < na; i++) {
    if (gal)
      j = gallop(a[i], b, j, nb);
    else
      while (j < nb and b[j] < a[i]) j++;
    if (j < nb and b[j] == a[i])
      j++;
    else
      out[k++] = a[i];
  }
  return k;
}

struct RowIndex
{
  std::vector<uint64_t> pos;
  Vec items;
};

RowIndex anchorsOfRow(const AnchorMatrix& M)
{
  RowIndex I;
  uint32_t height = M.height();
  I.pos.assign(size_t(height) + 1, 0);
  for (uint32_t k = 0; k < M.size(); k++)
    for (uint32_t x = 0; x < M.nS(k); x++)
      I.pos[M.S(k)[x] + 1]++;
  for (uint32_t t = 0; t < height; t++)
    I.pos[t + 1] += I.pos[t];
  I.items.resize(I.pos[height]);
  std::vector<uint64_t> fill(I.pos);
  for (uint32_t k = 0; k < M.size(); k++)
    for (uint32_t x = 0; x < M.nS(k); x++)
      I.items[fill[M.S(k)[x]]++] = k;
  return I;
}

struct Candidates
{
  Vec D;
  std::vector<uint64_t> dpos;
  uint64_t cells = 0;
  uint64_t work = 0;

  uint32_t len(uint32_t k) const { return static_cast<uint32_t>(dpos[k + 1] - dpos[k]); }
  const uint32_t* cols(uint32_t k) const { return D.data() + dpos[k]; }
};

Candidates candidates(const AnchorMatrix& A, const AnchorMatrix& B, const RowIndex& BofRow)
{
  Candidates cd;
  cd.dpos.resize(size_t(A.size()) + 1);
  Vec colSeen(B.width(), 0), anchorSeen(B.size(), 0);
  cd.dpos[0] = 0;
  for (uint32_t k = 0; k < A.size(); k++) {
    uint32_t stamp = k + 1;
    const uint32_t* C = A.C(k);
    for (uint32_t q = 0; q < A.nC(k); q++) {
      uint32_t t = C[q];
      if (t >= B.height()) continue;
      for (uint64_t x = BofRow.pos[t]; x < BofRow.pos[t + 1]; x++) {
        uint32_t b = BofRow.items[x];
        if (anchorSeen[b] == stamp) continue;
        anchorSeen[b] = stamp;
        cd.work += B.nC(b);
        const uint32_t* Cb = B.C(b);
        for (uint32_t y = 0; y < B.nC(b); y++)
          if (colSeen[Cb[y]] != stamp)
            colSeen[Cb[y]] = stamp, cd.D.push_back(Cb[y]);
      }
    }
    std::sort(cd.D.begin() + cd.dpos[k], cd.D.end());
    cd.dpos[k + 1] = cd.D.size();
    cd.cells += uint64_t(A.nS(k)) * cd.len(k);
  }
  return cd;
}

struct AnchorOrder
{
  uint64_t cells;
  uint32_t anchor;
};

std::vector<AnchorOrder> orderAnchors(const AnchorMatrix& A, const Candidates& cd)
{
  std::vector<AnchorOrder> ord;
  ord.reserve(A.size());
  for (uint32_t k = 0; k < A.size(); k++)
    if (cd.len(k) > 0)
      ord.push_back({uint64_t(A.nS(k)) * cd.len(k), k});
  std::sort(ord.begin(), ord.end(), [](const AnchorOrder& a, const AnchorOrder& b) {
    return a.cells != b.cells ? a.cells > b.cells : a.anchor < b.anchor;
  });
  return ord;
}

struct Piece
{
  uint64_t roff;
  uint64_t coff;
  uint64_t hash;
  const uint32_t* c;
  uint32_t nr, nc;
  bool inD;
};

struct Pieces
{
  std::vector<Piece> p;
  Vec rows;
  Vec cols;
};

uint32_t trimBySignature(const Candidates& cd, uint32_t k, const SignatureTree& T,
                         SignatureTree::NodeId h, uint32_t* out)
{
  const uint32_t* src = cd.cols(k);
  uint32_t n = cd.len(k);
  T.forEachAnchor(h, [&](uint32_t prev) {
    n = setMinus(src, n, cd.cols(prev), cd.len(prev), out);
    src = out;
    return n > 0;
  });
  return n;
}

Pieces disjointPieces(const AnchorMatrix& A, const Candidates& cd, const std::vector<AnchorOrder>& ord)
{
  Pieces P;
  SignatureTree T(A.height());
  SignatureTree::Groups G;

  for (const AnchorOrder& o : ord) {
    uint32_t k = o.anchor;
    T.group(A.S(k), A.nS(k), G);
    for (size_t g = 0; g < G.size(); g++) {
      SignatureTree::NodeId h = G.node[g];
      Piece pc{};
      pc.nr = G.count(g);
      if (h == SignatureTree::kRoot) {
        pc.inD = true;
        pc.coff = cd.dpos[k];
        pc.nc = cd.len(k);
      } else {
        size_t base = P.cols.size();
        P.cols.resize(base + cd.len(k));
        pc.inD = false;
        pc.coff = base;
        pc.nc = trimBySignature(cd, k, T, h, P.cols.data() + base);
        P.cols.resize(base + pc.nc);
      }
      if (pc.nc > 0) {
        const uint32_t* R = G.rowsOf(g);
        pc.roff = P.rows.size();
        P.rows.insert(P.rows.end(), R, R + pc.nr);
        P.p.push_back(pc);
      }
      T.advance(G, g, k);
    }
  }
  for (Piece& pc : P.p)
    pc.c = (pc.inD ? cd.D.data() : P.cols.data()) + pc.coff;
  return P;
}

bool pieceLess(const Piece& a, const Piece& b)
{
  if (a.nc != b.nc) return a.nc < b.nc;
  if (a.hash != b.hash) return a.hash < b.hash;
  int c = std::memcmp(a.c, b.c, a.nc * sizeof(uint32_t));
  if (c) return c < 0;
  return a.roff < b.roff;
}

bool sameCols(const Piece& a, const Piece& b)
{
  return a.nc == b.nc and a.hash == b.hash and !std::memcmp(a.c, b.c, a.nc * sizeof(uint32_t));
}

uint64_t fusePieces(Pieces& P)
{
  for (Piece& pc : P.p) {
    uint64_t h = 1469598103934665603ULL;
    for (uint32_t j = 0; j < pc.nc; j++)
      h = (h ^ pc.c[j]) * 1099511628211ULL;
    pc.hash = h;
  }
  std::sort(P.p.begin(), P.p.end(), pieceLess);
  Vec fused;
  fused.reserve(P.rows.size());
  size_t nf = 0, q;
  uint64_t cells = 0;
  for (size_t i = 0; i < P.p.size(); i = q) {
    size_t start = fused.size();
    for (q = i; q < P.p.size() and sameCols(P.p[q], P.p[i]); q++)
      fused.insert(fused.end(), P.rows.begin() + P.p[q].roff, P.rows.begin() + P.p[q].roff + P.p[q].nr);
    if (q > i + 1)
      std::sort(fused.begin() + start, fused.end());
    Piece f = P.p[i];
    f.roff = start;
    f.nr = static_cast<uint32_t>(fused.size() - start);
    P.p[nf++] = f;
    cells += uint64_t(f.nr) * f.nc;
  }
  P.p.resize(nf);
  P.rows.swap(fused);
  return cells;
}

}  // namespace

AnchorMatrix multiply(const AnchorMatrix& A, const AnchorMatrix& B, MultiplyStats* stats)
{
  Candidates cd;
  {
    RowIndex BofRow = anchorsOfRow(B);
    cd = candidates(A, B, BofRow);
  }
  Pieces P;
  {
    std::vector<AnchorOrder> ord = orderAnchors(A, cd);
    P = disjointPieces(A, cd, ord);
  }
  size_t np = P.p.size();
  uint64_t cells = fusePieces(P);

  uint64_t ncols = 0;
  for (const Piece& pc : P.p) ncols += pc.nc;
  AnchorMatrix R(A.height(), B.width());
  R.reserve(P.p.size(), P.rows.size(), ncols);
  for (const Piece& pc : P.p)
    R.addAnchor(P.rows.data() + pc.roff, pc.nr, pc.c, pc.nc);

  if (stats) {
    stats->anchors = A.size();
    stats->cellsAfterA = cd.cells;
    stats->workA = cd.work;
    stats->pieces = np;
    stats->fused = P.p.size();
    stats->cells = cells;
  }
  return R;
}

void powBiclAnchors(Matrix* matrix, Biclique* biclique,
                    Matrix*& outMatrix, Biclique*& outBiclique,
                    uint64_t minArea, uint32_t minSide, MultiplyStats* stats)
{
  AnchorMatrix A = AnchorMatrix::fromBicliqueMatrix(matrix, biclique);
  AnchorMatrix R = multiply(A, A, stats);
  A = AnchorMatrix();
  R.compact(minArea, minSide);
  R.toBicliqueMatrix(outMatrix, outBiclique);
}

}  // namespace anchorspp
