#ifndef INCLUDED_SignatureTree_hpp
#define INCLUDED_SignatureTree_hpp

// Signature tree of phase (c) of the anchored product (see AnchorMatrix.cpp).
//
// The signature of a row is the list of anchors already processed that
// contain it. Signatures form a tree: node 0 is the empty signature, and node
// h = (parent, anchor) is the signature of its parent plus that anchor, so the
// signature of a node is the path from it to the root. Every row points to
// the node of its signature: rows with the same signature share the node.

#include <cstddef>
#include <cstdint>
#include <vector>

namespace anchorspp
{

class SignatureTree
{
public:
  using NodeId = uint32_t;
  using AnchorId = uint32_t;
  static constexpr NodeId kRoot = 0;

  // Rows of one anchor grouped by signature: group g has signature node[g]
  // and rows rows[start[g] .. start[g+1]), in the order of S_k (sorted).
  struct Groups
  {
    std::vector<NodeId> node;
    std::vector<uint32_t> start;
    std::vector<uint32_t> rows;

    size_t size() const { return node.size(); }
    const uint32_t* rowsOf(size_t g) const { return rows.data() + start[g]; }
    uint32_t count(size_t g) const { return start[g + 1] - start[g]; }
  };

  // height = rows of the matrix; every row starts at the root (empty signature)
  explicit SignatureTree(uint32_t height) : nodeOf_(height, kRoot)
  {
    newNode(kRoot, 0);  // the root
  }

  NodeId nodeOf(uint32_t row) const { return nodeOf_[row]; }
  NodeId parent(NodeId h) const { return nodes_[h].parent; }
  AnchorId anchor(NodeId h) const { return nodes_[h].anchor; }
  size_t size() const { return nodes_.size(); }

  // Walks the anchors of the signature of h, from the most recent to the
  // oldest. f(AnchorId) returns false to stop early.
  template <class F>
  void forEachAnchor(NodeId h, F&& f) const
  {
    for (; h != kRoot; h = nodes_[h].parent)
      if (not f(nodes_[h].anchor))
        return;
  }

  // Step 1: groups the rows S[0 .. n) of the current anchor by signature.
  // Count, prefix sum, fill: stable, so each group keeps the order of S.
  void group(const uint32_t* S, uint32_t n, Groups& G)
  {
    ++stamp_;
    G.node.clear();
    gid_.resize(n);
    cnt_.clear();
    for (uint32_t j = 0; j < n; j++) {
      NodeId h = nodeOf_[S[j]];
      if (seen_[h] != stamp_) {
        seen_[h] = stamp_;
        groupOf_[h] = static_cast<uint32_t>(G.node.size());
        G.node.push_back(h);
        cnt_.push_back(0);
      }
      gid_[j] = groupOf_[h];
      cnt_[gid_[j]]++;
    }
    G.start.resize(G.node.size() + 1);
    uint32_t x = 0;
    for (size_t g = 0; g < G.node.size(); g++) {
      G.start[g] = x;
      x += cnt_[g];
      cnt_[g] = G.start[g];
    }
    G.start.back() = x;
    G.rows.resize(n);
    for (uint32_t j = 0; j < n; j++)
      G.rows[cnt_[gid_[j]]++] = S[j];
  }

  // Step 3: anchor k joins the signature of group g; its rows move to child (node[g], k).
  NodeId advance(const Groups& G, size_t g, AnchorId k)
  {
    NodeId child = newNode(G.node[g], k);
    const uint32_t* r = G.rowsOf(g);
    for (uint32_t x = 0; x < G.count(g); x++)
      nodeOf_[r[x]] = child;
    return child;
  }

private:
  struct Node
  {
    NodeId parent;
    AnchorId anchor;
  };

  std::vector<Node> nodes_;
  std::vector<NodeId> nodeOf_;
  std::vector<uint32_t> seen_;
  std::vector<uint32_t> groupOf_;
  uint32_t stamp_ = 0;
  std::vector<uint32_t> gid_, cnt_;

  NodeId newNode(NodeId parent, AnchorId a)
  {
    nodes_.push_back({parent, a});
    seen_.push_back(0);
    groupOf_.push_back(0);
    return static_cast<NodeId>(nodes_.size() - 1);
  }
};

}  // namespace anchorspp

#endif
