// The broad phase: finding which pairs of boxes overlap without testing every pair.
#pragma once

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <utility>
#include <vector>

#include "collide/shapes.hpp"

namespace collide {

// A box with its sides along the world axes.
struct Aabb {
  Vec3 lo, hi;
};

inline bool overlaps(const Aabb& a, const Aabb& b) {
  return a.lo.x <= b.hi.x && b.lo.x <= a.hi.x && a.lo.y <= b.hi.y && b.lo.y <= a.hi.y && a.lo.z <= b.hi.z && b.lo.z <= a.hi.z;
}

inline Aabb merged(const Aabb& a, const Aabb& b) {
  return {{std::min(a.lo.x, b.lo.x), std::min(a.lo.y, b.lo.y), std::min(a.lo.z, b.lo.z)},
          {std::max(a.hi.x, b.hi.x), std::max(a.hi.y, b.hi.y), std::max(a.hi.z, b.hi.z)}};
}

// The tightest such box round a body: six questions to its support function.
inline Aabb bounds(const Body& body) {
  return {{support(body, {-1, 0, 0}, true).x, support(body, {0, -1, 0}, true).y, support(body, {0, 0, -1}, true).z},
          {support(body, {1, 0, 0}, true).x, support(body, {0, 1, 0}, true).y, support(body, {0, 0, 1}, true).z}};
}

using Pairs = std::vector<std::pair<int, int>>;

// Every pair, tested. Returns the overlapping ones (first index below second) and counts the tests.
inline Pairs pairs_brute_force(const std::vector<Aabb>& boxes, std::size_t* tests = nullptr) {
  Pairs out;
  std::size_t count = 0;
  for (std::size_t i = 0; i < boxes.size(); ++i)
    for (std::size_t j = i + 1; j < boxes.size(); ++j) {
      ++count;
      if (overlaps(boxes[i], boxes[j])) out.emplace_back(static_cast<int>(i), static_cast<int>(j));
    }
  if (tests != nullptr) *tests = count;
  return out;
}

// Sort and sweep: order the boxes by where they start along x, and test each only against those that start
// before it ends.
inline Pairs pairs_sweep(const std::vector<Aabb>& boxes, std::size_t* tests = nullptr) {
  std::vector<int> order(boxes.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&boxes](int a, int b) {
    return boxes[static_cast<std::size_t>(a)].lo.x < boxes[static_cast<std::size_t>(b)].lo.x;
  });
  Pairs out;
  std::size_t count = 0;
  for (std::size_t i = 0; i < order.size(); ++i) {
    const Aabb& first = boxes[static_cast<std::size_t>(order[i])];
    for (std::size_t j = i + 1; j < order.size(); ++j) {
      const Aabb& second = boxes[static_cast<std::size_t>(order[j])];
      if (second.lo.x > first.hi.x) break;
      ++count;
      if (first.lo.y <= second.hi.y && second.lo.y <= first.hi.y && first.lo.z <= second.hi.z && second.lo.z <= first.hi.z)
        out.emplace_back(std::min(order[i], order[j]), std::max(order[i], order[j]));
    }
  }
  if (tests != nullptr) *tests = count;
  return out;
}

// A tree of boxes: each node's box holds everything below it, and each leaf is one of the boxes given.
class Tree {
 public:
  Tree() = default;

  // Built from the top down: split the boxes at the median of their centres along the axis they spread most on.
  explicit Tree(const std::vector<Aabb>& boxes) {
    if (boxes.empty()) return;
    std::vector<int> items(boxes.size());
    std::iota(items.begin(), items.end(), 0);
    nodes_.reserve(2 * boxes.size());
    build(boxes, items, 0, items.size());
  }

  bool empty() const { return nodes_.empty(); }
  std::size_t size() const { return nodes_.size(); }
  std::size_t tests() const { return tests_; }                // box tests made by the last query

  int depth() const { return nodes_.empty() ? 0 : depth(0); }

  // Calls visit(i) for every box i that overlaps `box`.
  template <class Visit>
  void query(const Aabb& box, Visit&& visit) const {
    tests_ = 0;
    if (nodes_.empty()) return;
    std::vector<int> stack{0};
    while (!stack.empty()) {
      const Node& node = nodes_[static_cast<std::size_t>(stack.back())];
      stack.pop_back();
      ++tests_;
      if (!overlaps(node.box, box)) continue;
      if (node.item >= 0) {
        visit(node.item);
      } else {
        stack.push_back(node.left);
        stack.push_back(node.right);
      }
    }
  }

  // Every overlapping pair of boxes in the tree, first index below second.
  Pairs pairs() const {
    Pairs out;
    tests_ = 0;
    if (!nodes_.empty()) within(0, out);
    return out;
  }

  // After the boxes have moved a little: make every node's box fit again, keeping the tree's shape.
  void refit(const std::vector<Aabb>& boxes) {
    for (std::size_t i = nodes_.size(); i-- > 0;) {
      Node& node = nodes_[i];
      node.box = node.item >= 0 ? boxes[static_cast<std::size_t>(node.item)]
                                : merged(nodes_[static_cast<std::size_t>(node.left)].box, nodes_[static_cast<std::size_t>(node.right)].box);
    }
  }

 private:
  struct Node {
    Aabb box;
    int left = -1, right = -1;
    int item = -1;            // the box held, for a leaf
    int count = 1;            // leaves below
  };

  int build(const std::vector<Aabb>& boxes, std::vector<int>& items, std::size_t begin, std::size_t end) {
    const int index = static_cast<int>(nodes_.size());
    nodes_.emplace_back();
    Aabb all = boxes[static_cast<std::size_t>(items[begin])];
    for (std::size_t i = begin + 1; i < end; ++i) all = merged(all, boxes[static_cast<std::size_t>(items[i])]);
    nodes_[static_cast<std::size_t>(index)].box = all;
    nodes_[static_cast<std::size_t>(index)].count = static_cast<int>(end - begin);
    if (end - begin == 1) {
      nodes_[static_cast<std::size_t>(index)].item = items[begin];
      return index;
    }
    Vec3 lo = boxes[static_cast<std::size_t>(items[begin])].lo + boxes[static_cast<std::size_t>(items[begin])].hi, hi = lo;
    for (std::size_t i = begin + 1; i < end; ++i) {
      const Vec3 centre = boxes[static_cast<std::size_t>(items[i])].lo + boxes[static_cast<std::size_t>(items[i])].hi;
      for (int axis = 0; axis < 3; ++axis) {
        lo[axis] = std::min(lo[axis], centre[axis]);
        hi[axis] = std::max(hi[axis], centre[axis]);
      }
    }
    const Vec3 spread = hi - lo;
    const int axis = spread.x >= spread.y && spread.x >= spread.z ? 0 : (spread.y >= spread.z ? 1 : 2);
    const std::size_t middle = begin + (end - begin) / 2;
    std::nth_element(items.begin() + static_cast<std::ptrdiff_t>(begin), items.begin() + static_cast<std::ptrdiff_t>(middle),
                     items.begin() + static_cast<std::ptrdiff_t>(end), [&boxes, axis](int a, int b) {
                       const Aabb& first = boxes[static_cast<std::size_t>(a)];
                       const Aabb& second = boxes[static_cast<std::size_t>(b)];
                       return first.lo[axis] + first.hi[axis] < second.lo[axis] + second.hi[axis];
                     });
    const int left = build(boxes, items, begin, middle);
    const int right = build(boxes, items, middle, end);
    nodes_[static_cast<std::size_t>(index)].left = left;
    nodes_[static_cast<std::size_t>(index)].right = right;
    return index;
  }

  int depth(int index) const {
    const Node& node = nodes_[static_cast<std::size_t>(index)];
    return node.item >= 0 ? 1 : 1 + std::max(depth(node.left), depth(node.right));
  }

  void within(int index, Pairs& out) const {
    const Node& node = nodes_[static_cast<std::size_t>(index)];
    if (node.item >= 0) return;
    between(node.left, node.right, out);
    within(node.left, out);
    within(node.right, out);
  }

  void between(int first, int second, Pairs& out) const {
    const Node& a = nodes_[static_cast<std::size_t>(first)];
    const Node& b = nodes_[static_cast<std::size_t>(second)];
    ++tests_;
    if (!overlaps(a.box, b.box)) return;
    if (a.item >= 0 && b.item >= 0) {
      out.emplace_back(std::min(a.item, b.item), std::max(a.item, b.item));
    } else if (a.item >= 0 || (b.item < 0 && b.count > a.count)) {   // open the bigger of the two
      between(first, b.left, out);
      between(first, b.right, out);
    } else {
      between(a.left, second, out);
      between(a.right, second, out);
    }
  }

  std::vector<Node> nodes_;
  mutable std::size_t tests_ = 0;
};

}  // namespace collide
