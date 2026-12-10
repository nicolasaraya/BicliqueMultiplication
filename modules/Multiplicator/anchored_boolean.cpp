#include "anchored_boolean.hpp"
#include "Utils.hpp"

#include <algorithm>
#include <cstring>
#include <vector>

namespace {

const uint32_t NONE = UINT32_MAX;

// first position >= j in b[0..nb) with b[pos] >= x (exponential search)
inline uint32_t gallop(uint32_t x, const uint32_t* b, uint32_t j, uint32_t nb)
{
  uint32_t step = 1, hi = j;
  while (hi < nb && b[hi] < x) {
    j = hi + 1;
    hi += step;
    step <<= 1;
  }
  if (hi > nb) hi = nb;
  return static_cast<uint32_t>(std::lower_bound(b + j, b + hi, x) - b);
}

// out = a \ b (both sorted); out may be a. Returns its length
uint32_t setMinus(const uint32_t* a, uint32_t na, const uint32_t* b, uint32_t nb, uint32_t* out)
{
  uint32_t j = 0, k = 0;
  bool gal = nb > 30 * static_cast<uint64_t>(na);
  for (uint32_t i = 0; i < na; i++) {
    if (gal) {
      j = gallop(a[i], b, j, nb);
    } else {
      while (j < nb and b[j] < a[i]) j++;
    }
    if (j < nb and b[j] == a[i]) {
      j++;
    } else {
      out[k++] = a[i];
    }
  }
  return k;
}

struct Piece
{
  uint64_t roff, coff, hash;  // rows in PR, cols in D (inD) or PC
  uint32_t nr, nc;
  bool inD;
};

}  // namespace

void multAnchored(Matrix* X, Biclique* bx, Matrix* Y, Biclique* by,
                  Matrix*& outMatrix, Biclique*& outBiclique,
                  uint64_t minArea, uint32_t minSide, AnchoredStats* stats)
{
  TIMERSTART(ANCHORED_TOTAL);
  csr_matrix* RX = X->get_csr();
  csr_matrix* RY = Y->get_csr();
  auto& BX = *bx->get_csr();
  auto& BY = *by->get_csr();
  auto& MY = *by->get_marks();
  const uint32_t nbx = BX.size(), nby = BY.size();

  // ids are used to index dense arrays: n = 1 + largest id seen
  uint32_t n = 0;
  auto upd = [&n](const uint32_t* v, size_t len) {
    for (size_t i = 0; i < len; i++)
      if (v[i] >= n) n = v[i] + 1;
  };
  upd(RX->row_id.data(), RX->row_id.size());
  upd(RX->col_ind.data(), RX->col_ind.size());
  upd(RY->row_id.data(), RY->row_id.size());
  upd(RY->col_ind.data(), RY->col_ind.size());
  for (auto* b : BX) { upd(b->row_id->data(), b->row_id->size()); upd(b->col_ind->data(), b->col_ind->size()); }
  for (auto* b : BY) { upd(b->row_id->data(), b->row_id->size()); upd(b->col_ind->data(), b->col_ind->size()); }

  // residual row of Y by id, and marks(Y) as a dense CSR: id -> bicliques of Y
  std::vector<uint32_t> ridx(n, NONE);
  for (uint32_t q = 0; q < RY->row_id.size(); q++)
    if (RY->row_ptr[q + 1] > RY->row_ptr[q]) ridx[RY->row_id[q]] = q;
  std::vector<uint64_t> kpos(n + 1, 0);
  for (auto& m : MY) kpos[m.first + 1] = m.second.size();
  for (uint32_t t = 0; t < n; t++) kpos[t + 1] += kpos[t];
  std::vector<uint32_t> mk(kpos[n]);
  for (auto& m : MY) std::copy(m.second.begin(), m.second.end(), mk.begin() + kpos[m.first]);

  // anchor k: bicliques of X first, then residual rows of X
  const uint32_t nA = nbx + RX->row_id.size();
  auto anchor = [&](uint32_t k, const uint32_t*& S, uint32_t& nS, const uint32_t*& C, uint32_t& nC) {
    if (k < nbx) {
      S = BX[k]->row_id->data(), nS = BX[k]->row_id->size();
      C = BX[k]->col_ind->data(), nC = BX[k]->col_ind->size();
    } else {
      uint32_t r = k - nbx;
      S = RX->row_id.data() + r, nS = 1;
      C = RX->col_ind.data() + RX->row_ptr[r];
      nC = RX->row_ptr[r + 1] - RX->row_ptr[r];
    }
  };

  // (a) D_k = N_Y(C_k): every column and every biclique of Y used once per anchor
  TIMERSTART(ANCHORED_CANDIDATES);
  std::vector<uint32_t> D;
  std::vector<uint64_t> dpos(nA + 1, 0);
  uint64_t cellsA = 0, opsA = 0;
  {
    std::vector<uint32_t> cmark(n, 0), bmark(nby, 0);
    for (uint32_t k = 0; k < nA; k++) {
      const uint32_t *S, *C;
      uint32_t nS, nC, stamp = k + 1;
      anchor(k, S, nS, C, nC);
      for (uint32_t q = 0; q < nC; q++) {
        uint32_t t = C[q];
        if (ridx[t] != NONE) {
          uint64_t x = RY->row_ptr[ridx[t]], y = RY->row_ptr[ridx[t] + 1];
          opsA += y - x;
          for (; x < y; x++) {
            uint32_t c = RY->col_ind[x];
            if (cmark[c] != stamp) cmark[c] = stamp, D.push_back(c);
          }
        }
        for (uint64_t x = kpos[t]; x < kpos[t + 1]; x++) {
          uint32_t l = mk[x];
          if (bmark[l] == stamp) continue;
          bmark[l] = stamp;
          const auto& Cy = *BY[l]->col_ind;
          opsA += Cy.size();
          for (uint32_t c : Cy)
            if (cmark[c] != stamp) cmark[c] = stamp, D.push_back(c);
        }
      }
      std::sort(D.begin() + dpos[k], D.end());
      dpos[k + 1] = D.size();
      cellsA += static_cast<uint64_t>(nS) * (D.size() - dpos[k]);
    }
  }
  std::vector<uint32_t>().swap(ridx);
  std::vector<uint64_t>().swap(kpos);
  std::vector<uint32_t>().swap(mk);
  TIMERSTOP(ANCHORED_CANDIDATES);

  // (b) order by decreasing |S|*|D| (ties: anchor id); membership id -> anchors
  TIMERSTART(ANCHORED_SUBTRACT);
  std::vector<std::pair<uint64_t, uint32_t>> ord;
  ord.reserve(nA);
  for (uint32_t k = 0; k < nA; k++)
    if (dpos[k + 1] > dpos[k]) {
      const uint32_t *S, *C;
      uint32_t nS, nC;
      anchor(k, S, nS, C, nC);
      ord.emplace_back(static_cast<uint64_t>(nS) * (dpos[k + 1] - dpos[k]), k);
    }
  std::sort(ord.begin(), ord.end(), [](const auto& a, const auto& b) {
    return a.first != b.first ? a.first > b.first : a.second < b.second;
  });
  std::vector<uint64_t> mpos(n + 1, 0);
  for (auto& o : ord) {
    const uint32_t *S, *C;
    uint32_t nS, nC;
    anchor(o.second, S, nS, C, nC);
    for (uint32_t j = 0; j < nS; j++) mpos[S[j] + 1]++;
  }
  for (uint32_t t = 0; t < n; t++) mpos[t + 1] += mpos[t];
  std::vector<uint32_t> memb(mpos[n]), cur(n, 0);
  for (auto& o : ord) {  // in processing order: each list sorted by rank
    const uint32_t *S, *C;
    uint32_t nS, nC;
    anchor(o.second, S, nS, C, nC);
    for (uint32_t j = 0; j < nS; j++) memb[mpos[S[j]] + cur[S[j]]++] = o.second;
  }
  std::fill(cur.begin(), cur.end(), 0);  // now: anchors already processed per id

  auto sameSig = [&](uint32_t a, uint32_t b) {
    return cur[a] == cur[b] and
           std::equal(memb.begin() + mpos[a], memb.begin() + mpos[a] + cur[a], memb.begin() + mpos[b]);
  };
  auto lessSig = [&](uint32_t a, uint32_t b) {
    if (cur[a] != cur[b]) return cur[a] < cur[b];
    for (uint32_t k = 0; k < cur[a]; k++)
      if (memb[mpos[a] + k] != memb[mpos[b] + k]) return memb[mpos[a] + k] < memb[mpos[b] + k];
    return a < b;
  };

  std::vector<uint32_t> PR, PC, G;
  std::vector<Piece> pc;
  for (auto& o : ord) {
    const uint32_t *S, *C;
    uint32_t nS, nC, k = o.second;
    anchor(k, S, nS, C, nC);
    uint32_t nD = dpos[k + 1] - dpos[k];
    G.assign(S, S + nS);
    std::sort(G.begin(), G.end(), lessSig);
    for (uint32_t j = 0, e; j < nS; j = e) {
      uint32_t r0 = G[j], ns = cur[r0];
      for (e = j + 1; e < nS and sameSig(G[e], r0); e++)
        ;  // same signature: same group
      Piece P;
      P.nr = e - j;
      if (ns == 0) {  // nothing covers these rows yet: all of D_k
        P.inD = true;
        P.coff = dpos[k];
        P.nc = nD;
      } else {
        uint64_t off = PC.size();
        PC.resize(off + nD);
        uint32_t* out = PC.data() + off;
        const uint32_t* src = D.data() + dpos[k];
        uint32_t len = nD;
        for (uint32_t m = 0; m < ns and len; m++) {
          uint32_t p = memb[mpos[r0] + m];
          len = setMinus(src, len, D.data() + dpos[p], dpos[p + 1] - dpos[p], out);
          src = out;
        }
        PC.resize(off + len);
        if (len == 0) continue;
        P.inD = false;
        P.coff = off;
        P.nc = len;
      }
      P.roff = PR.size();
      PR.insert(PR.end(), G.begin() + j, G.begin() + e);
      pc.push_back(P);
    }
    for (uint32_t j = 0; j < nS; j++) cur[S[j]]++;
  }
  std::vector<uint32_t>().swap(G);
  std::vector<uint32_t>().swap(memb);
  std::vector<uint64_t>().swap(mpos);
  std::vector<uint32_t>().swap(cur);
  std::vector<std::pair<uint64_t, uint32_t>>().swap(ord);
  TIMERSTOP(ANCHORED_SUBTRACT);

  // (c) fuse pieces with equal columns (their rows are disjoint)
  TIMERSTART(ANCHORED_FUSE);
  const uint64_t np = pc.size();
  auto cols = [&](const Piece& p) { return (p.inD ? D.data() : PC.data()) + p.coff; };
  for (auto& p : pc) {
    const uint32_t* c = cols(p);
    uint64_t h = 1469598103934665603ULL;
    for (uint32_t q = 0; q < p.nc; q++) h = (h ^ c[q]) * 1099511628211ULL;
    p.hash = h;
  }
  std::sort(pc.begin(), pc.end(), [&](const Piece& a, const Piece& b) {
    if (a.nc != b.nc) return a.nc < b.nc;
    if (a.hash != b.hash) return a.hash < b.hash;
    int c = std::memcmp(cols(a), cols(b), a.nc * sizeof(uint32_t));
    if (c) return c < 0;
    return a.roff < b.roff;
  });
  std::vector<uint32_t> FR;
  FR.reserve(PR.size());
  size_t nf = 0;
  uint64_t cells = 0;
  for (size_t pi = 0, q; pi < pc.size(); pi = q) {
    uint64_t start = FR.size();
    for (q = pi; q < pc.size() and pc[q].nc == pc[pi].nc and pc[q].hash == pc[pi].hash and
                 not std::memcmp(cols(pc[q]), cols(pc[pi]), pc[pi].nc * sizeof(uint32_t));
         q++)
      FR.insert(FR.end(), PR.begin() + pc[q].roff, PR.begin() + pc[q].roff + pc[q].nr);
    if (q > pi + 1) std::sort(FR.begin() + start, FR.end());
    Piece f = pc[pi];
    f.roff = start;
    f.nr = FR.size() - start;
    pc[nf++] = f;  // reuse pc for the fused pieces
    cells += static_cast<uint64_t>(f.nr) * f.nc;
  }
  pc.resize(nf);
  std::vector<uint32_t>().swap(PR);
  TIMERSTOP(ANCHORED_FUSE);

  // (d) small pieces -> residual CSR, the rest -> bicliques with their own arrays
  TIMERSTART(ANCHORED_OUTPUT);
  auto toResidual = [&](const Piece& p) {
    return static_cast<uint64_t>(p.nr) * p.nc < minArea or p.nr <= minSide or p.nc <= minSide;
  };
  std::vector<uint64_t> rpos(n + 1, 0);
  for (auto& p : pc)
    if (toResidual(p))
      for (uint32_t j = 0; j < p.nr; j++) rpos[FR[p.roff + j] + 1] += p.nc;
  for (uint32_t t = 0; t < n; t++) rpos[t + 1] += rpos[t];
  auto* R = new csr_matrix();
  R->col_ind.resize(rpos[n]);
  {
    std::vector<uint64_t> fill(rpos.begin(), rpos.end() - 1);
    for (auto& p : pc)
      if (toResidual(p)) {
        const uint32_t* c = cols(p);
        for (uint32_t j = 0; j < p.nr; j++) {
          uint32_t r = FR[p.roff + j];
          std::copy(c, c + p.nc, R->col_ind.begin() + fill[r]);
          fill[r] += p.nc;
        }
      }
  }
  R->row_ptr.push_back(0);
  for (uint32_t t = 0; t < n; t++)
    if (rpos[t + 1] > rpos[t]) {
      std::sort(R->col_ind.begin() + rpos[t], R->col_ind.begin() + rpos[t + 1]);
      R->row_id.push_back(t);
      R->row_ptr.push_back(rpos[t + 1]);
      R->max_row = t;
    }
  std::vector<uint64_t>().swap(rpos);

  outBiclique = new Biclique();
  std::vector<uint32_t> nmk(n, 0);
  for (auto& p : pc)
    if (not toResidual(p)) {
      auto* b = new csr_biclique();
      b->row_id->assign(FR.begin() + p.roff, FR.begin() + p.roff + p.nr);
      b->col_ind->assign(cols(p), cols(p) + p.nc);
      outBiclique->add_csr(b);
      for (uint32_t r : *b->row_id) nmk[r]++;
    }
  {  // marks: id -> output bicliques with that id in S, ids in increasing order
    auto* M = outBiclique->get_marks();
    std::vector<uint32_t> slot(n, NONE);
    for (uint32_t t = 0; t < n; t++)
      if (nmk[t]) {
        slot[t] = M->size();
        M->emplace_back(t, std::vector<uint32_t>());
        M->back().second.reserve(nmk[t]);
      }
    auto& out = *outBiclique->get_csr();
    for (uint32_t l = 0; l < out.size(); l++)
      for (uint32_t r : *out[l]->row_id) (*M)[slot[r]].second.push_back(l);
  }
  outMatrix = new Matrix();
  outMatrix->set_csr(R);
  outMatrix->setUseDelta16(X->getUseDelta16());
  TIMERSTOP(ANCHORED_OUTPUT);
  TIMERSTOP(ANCHORED_TOTAL);

  if (stats) {
    stats->anchors = nA;
    stats->cellsA = cellsA;
    stats->opsA = opsA;
    stats->pieces = np;
    stats->fused = nf;
    stats->cells = cells;
  }
}

// ---------------------------------------------------------------------------
// Approximate fusion of the residual (see anchored_boolean.hpp)
// ---------------------------------------------------------------------------
namespace {

inline uint64_t mix64(uint64_t x)
{
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

}  // namespace

void absorbResidual(Matrix* M, Biclique* B, int passes, uint64_t minArea, uint32_t maxCluster,
                    AbsorbStats* stats)
{
  TIMERSTART(ABSORB_TOTAL);
  csr_matrix* R = M->get_csr();
  const uint32_t nr = R->row_id.size();
  uint32_t n = 0;  // 1 + largest column
  for (uint32_t c : R->col_ind)
    if (c >= n) n = c + 1;
  // row q lives in col_ind[row_ptr[q] .. row_ptr[q] + len[q]); removals compact it in place
  std::vector<uint32_t> len(nr);
  for (uint32_t q = 0; q < nr; q++) len[q] = R->row_ptr[q + 1] - R->row_ptr[q];
  auto row = [&](uint32_t q) { return R->col_ind.data() + R->row_ptr[q]; };

  AbsorbStats st;
  st.cellsBefore = R->nEdges();
  std::vector<uint32_t> inC(n, 0), inR(n, 0);  // stamps: column in current C / in row r
  uint32_t epoch = 0;
  std::vector<std::pair<uint64_t, uint32_t>> key;
  std::vector<std::pair<uint32_t, uint32_t>> cand;  // (overlap with seed, row)
  std::vector<uint32_t> C, bestC, S, Q;
  std::vector<char> used(nr, 0);

  for (int pass = 0; pass < passes; pass++) {
    // MinHash key of every row with >= 2 columns
    key.clear();
    uint64_t s1 = mix64(2 * pass + 1), s2 = mix64(2 * pass + 2);
    for (uint32_t q = 0; q < nr; q++) {
      if (len[q] < 2) continue;
      uint64_t m1 = UINT64_MAX, m2 = UINT64_MAX;
      const uint32_t* r = row(q);
      for (uint32_t x = 0; x < len[q]; x++) {
        m1 = std::min(m1, mix64(r[x] ^ s1));
        m2 = std::min(m2, mix64(r[x] ^ s2));
      }
      key.emplace_back(mix64(m1 ^ (m2 * 0x9e3779b97f4a7c15ULL)), q);
    }
    std::sort(key.begin(), key.end());
    std::fill(used.begin(), used.end(), 0);

    for (size_t a = 0, e; a < key.size(); a = e) {
      for (e = a + 1; e < key.size() and key[e].first == key[a].first and e - a < maxCluster; e++)
        ;
      if (e - a < 2) continue;
      st.clusters++;
      Q.clear();
      for (size_t x = a; x < e; x++) Q.push_back(key[x].second);
      std::sort(Q.begin(), Q.end(), [&](uint32_t x, uint32_t y) { return len[x] > len[y]; });
      int fails = 0;
      for (uint32_t seed : Q) {
        if (used[seed] or len[seed] < 2) continue;
        // overlap of every other row with the seed
        ++epoch;
        const uint32_t* sr = row(seed);
        for (uint32_t x = 0; x < len[seed]; x++) inC[sr[x]] = epoch;
        cand.clear();
        for (uint32_t q : Q) {
          if (q == seed or used[q] or len[q] < 2) continue;
          uint32_t ov = 0;
          const uint32_t* r = row(q);
          for (uint32_t x = 0; x < len[q]; x++) ov += inC[r[x]] == epoch;
          if (ov >= 2) cand.emplace_back(ov, q);
        }
        std::sort(cand.begin(), cand.end(), [](const auto& x, const auto& y) {
          return x.first != y.first ? x.first > y.first : x.second < y.second;
        });
        // grow S x C greedily, keep the prefix with the largest saving
        C.assign(sr, sr + len[seed]);
        S.assign(1, seed);
        int64_t bestGain = 0;
        size_t bestS = 0;
        for (auto& cr : cand) {
          ++epoch;
          const uint32_t* r = row(cr.second);
          for (uint32_t x = 0; x < len[cr.second]; x++) inR[r[x]] = epoch;
          size_t k = 0;
          for (uint32_t c : C)
            if (inR[c] == epoch) C[k++] = c;
          if (k < 2) break;
          C.resize(k);
          S.push_back(cr.second);
          int64_t gain = (int64_t)S.size() * C.size() - S.size() - C.size();
          if (gain > bestGain) bestGain = gain, bestS = S.size(), bestC = C;
        }
        if (bestS >= 2 and (uint64_t)bestS * bestC.size() >= minArea) {
          S.resize(bestS);
          std::sort(S.begin(), S.end());
          auto* b = new csr_biclique();
          for (uint32_t q : S) b->row_id->push_back(R->row_id[q]);
          b->col_ind->assign(bestC.begin(), bestC.end());
          B->add_csr(b);
          st.bicliques++;
          ++epoch;
          for (uint32_t c : bestC) inC[c] = epoch;
          for (uint32_t q : S) {  // remove C from the row, keeping it sorted
            uint32_t* r = R->col_ind.data() + R->row_ptr[q];
            uint32_t k = 0;
            for (uint32_t x = 0; x < len[q]; x++)
              if (inC[r[x]] != epoch) r[k++] = r[x];
            len[q] = k;
            used[q] = 1;
          }
          fails = 0;
        } else {
          used[seed] = 1;
          if (++fails >= 3) break;  // this cluster does not pay off
        }
      }
    }
  }

  // compact the residual
  {
    std::vector<uint32_t> ci, ri;
    std::vector<size_t> rp;
    uint64_t tot = 0;
    for (uint32_t q = 0; q < nr; q++) tot += len[q];
    ci.reserve(tot);
    rp.push_back(0);
    for (uint32_t q = 0; q < nr; q++)
      if (len[q]) {
        ci.insert(ci.end(), row(q), row(q) + len[q]);
        ri.push_back(R->row_id[q]);
        rp.push_back(ci.size());
      }
    R->col_ind.swap(ci);
    R->row_id.swap(ri);
    R->row_ptr.swap(rp);
    R->max_row = R->row_id.empty() ? 0 : R->row_id.back();
  }
  st.cellsAfter = R->nEdges();

  // marks of B from scratch: id -> bicliques with that id in S
  {
    auto& bics = *B->get_csr();
    uint32_t m = 0;
    for (auto* b : bics)
      for (uint32_t r : *b->row_id)
        if (r >= m) m = r + 1;
    std::vector<uint32_t> cnt(m, 0), slot(m, NONE);
    for (auto* b : bics)
      for (uint32_t r : *b->row_id) cnt[r]++;
    auto* MK = B->get_marks();
    MK->clear();
    for (uint32_t t = 0; t < m; t++)
      if (cnt[t]) {
        slot[t] = MK->size();
        MK->emplace_back(t, std::vector<uint32_t>());
        MK->back().second.reserve(cnt[t]);
      }
    for (uint32_t l = 0; l < bics.size(); l++)
      for (uint32_t r : *bics[l]->row_id) (*MK)[slot[r]].second.push_back(l);
  }
  TIMERSTOP(ABSORB_TOTAL);
  if (stats) *stats = st;
}
