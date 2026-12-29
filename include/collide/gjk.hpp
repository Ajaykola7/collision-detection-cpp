// The Gilbert-Johnson-Keerthi algorithm: the distance between two convex shapes, from their support functions alone.
//
// The shapes A and B overlap exactly when the set of differences {a - b} holds the origin, and their distance is
// the distance from the origin to that set. GJK walks towards the origin through that set, holding the corners
// of a point, segment, triangle or tetrahedron inside it and asking only for the farthest point in a direction.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "collide/shapes.hpp"

namespace collide {

// A point of the difference set, with the two points it came from.
struct SupportPoint {
  Vec3 w, a, b;
};

inline SupportPoint support(const Body& a, const Body& b, const Vec3& d, bool with_margin) {
  SupportPoint out;
  out.a = support(a, d, with_margin);
  out.b = support(b, -d, with_margin);
  out.w = out.a - out.b;
  return out;
}

struct Simplex {
  std::array<SupportPoint, 4> p;
  std::array<double, 4> weight{};   // the closest point to the origin is the sum of weight[i] * p[i].w
  int size = 0;
};

struct Settings {
  double tolerance = 1e-10;       // stop when the distance is known to this fraction of itself
  int max_iterations = 100;
  bool margins = true;            // work on the cores and subtract the margins; false treats a sphere as a smooth shape
  double epa_tolerance = 1e-9;    // stop the penetration search at this fraction of the shapes' size
  int epa_max_iterations = 256;
};

namespace detail {

// Weights of the point of segment ab nearest the origin.
inline void nearest_on_segment(const Vec3& a, const Vec3& b, double& wa, double& wb) {
  const Vec3 ab = b - a;
  const double along = -dot(a, ab), length2 = dot(ab, ab);
  if (length2 <= 0.0 || along <= 0.0) {
    wa = 1.0;
    wb = 0.0;
  } else if (along >= length2) {
    wa = 0.0;
    wb = 1.0;
  } else {
    wb = along / length2;
    wa = 1.0 - wb;
  }
}

// Weights of the point of triangle abc nearest the origin (Ericson, Real-Time Collision Detection, 5.1.5).
inline void nearest_on_triangle(const Vec3& a, const Vec3& b, const Vec3& c, double& wa, double& wb, double& wc) {
  const Vec3 ab = b - a, ac = c - a;
  const double d1 = -dot(ab, a), d2 = -dot(ac, a);
  wa = wb = wc = 0.0;
  if (d1 <= 0.0 && d2 <= 0.0) {
    wa = 1.0;
    return;
  }
  const double d3 = -dot(ab, b), d4 = -dot(ac, b);
  if (d3 >= 0.0 && d4 <= d3) {
    wb = 1.0;
    return;
  }
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
    wb = d1 - d3 > 0.0 ? d1 / (d1 - d3) : 0.0;
    wa = 1.0 - wb;
    return;
  }
  const double d5 = -dot(ab, c), d6 = -dot(ac, c);
  if (d6 >= 0.0 && d5 <= d6) {
    wc = 1.0;
    return;
  }
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
    wc = d2 - d6 > 0.0 ? d2 / (d2 - d6) : 0.0;
    wa = 1.0 - wc;
    return;
  }
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
    wc = (d4 - d3) + (d5 - d6) > 0.0 ? (d4 - d3) / ((d4 - d3) + (d5 - d6)) : 0.0;
    wb = 1.0 - wc;
    return;
  }
  const double sum = va + vb + vc;
  if (!(sum > 0.0)) {                 // a triangle with no area: fall back on its longest side
    nearest_on_segment(a, b, wa, wb);
    return;
  }
  wb = vb / sum;
  wc = vc / sum;
  wa = 1.0 - wb - wc;
}

// Replaces the simplex by its smallest part that holds the point nearest the origin, and sets `nearest` to that
// point. Returns true when the simplex is a tetrahedron with the origin inside it.
inline bool reduce(Simplex& s, Vec3& nearest) {
  double w[4] = {0.0, 0.0, 0.0, 0.0};
  if (s.size == 1) {
    w[0] = 1.0;
  } else if (s.size == 2) {
    nearest_on_segment(s.p[0].w, s.p[1].w, w[0], w[1]);
  } else if (s.size == 3) {
    nearest_on_triangle(s.p[0].w, s.p[1].w, s.p[2].w, w[0], w[1], w[2]);
  } else {
    static const int faces[4][4] = {{0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}, {1, 3, 2, 0}};   // three corners, then the one opposite
    double best = -1.0;
    double reach = 0.0;
    for (const auto& corner : s.p) reach = std::max(reach, norm(corner.w));
    for (const auto& face : faces) {
      const Vec3& a = s.p[static_cast<std::size_t>(face[0])].w;
      const Vec3& b = s.p[static_cast<std::size_t>(face[1])].w;
      const Vec3& c = s.p[static_cast<std::size_t>(face[2])].w;
      const Vec3& d = s.p[static_cast<std::size_t>(face[3])].w;
      const Vec3 normal = cross(b - a, c - a);
      const double origin_side = -dot(a, normal), corner_side = dot(d - a, normal);
      // Both numbers are differences of nearly equal ones when the corners are close together, as they get on a
      // curved shape. Below these sizes their signs mean nothing, and the face is treated as one the origin may
      // be beyond: calling a thin tetrahedron "inside" by mistake would report an overlap that is not there.
      const double edges = norm(b - a) + norm(c - a);
      const double origin_noise = 1e-13 * reach * reach * edges, corner_noise = 1e-13 * reach * edges * norm(d - a);
      if (origin_side * corner_side < 0.0 || std::abs(origin_side) <= origin_noise || std::abs(corner_side) <= corner_noise) {
        double wa, wb, wc;
        nearest_on_triangle(a, b, c, wa, wb, wc);
        const double distance2 = norm2(a * wa + b * wb + c * wc);
        if (best < 0.0 || distance2 < best) {
          best = distance2;
          w[0] = w[1] = w[2] = w[3] = 0.0;
          w[face[0]] = wa;
          w[face[1]] = wb;
          w[face[2]] = wc;
        }
      }
    }
    if (best < 0.0) {                 // beyond no face: inside
      for (auto& weight : s.weight) weight = 0.25;
      nearest = {};
      return true;
    }
  }
  int kept = 0;
  nearest = {};
  for (int i = 0; i < s.size; ++i) {
    if (w[i] > 0.0) {
      const auto from = static_cast<std::size_t>(i), to = static_cast<std::size_t>(kept);
      s.p[to] = s.p[from];
      s.weight[to] = w[i];
      nearest = nearest + s.p[to].w * w[i];
      ++kept;
    }
  }
  if (kept == 0) {                    // rounding left nothing: fall back on the corner nearest the origin
    std::size_t nearest_corner = 0;
    for (std::size_t i = 1; i < static_cast<std::size_t>(s.size); ++i)
      if (norm2(s.p[i].w) < norm2(s.p[nearest_corner].w)) nearest_corner = i;
    s.p[0] = s.p[nearest_corner];
    s.weight[0] = 1.0;
    nearest = s.p[0].w;
    kept = 1;
  }
  s.size = kept;
  return false;
}

}  // namespace detail

// The simplex an earlier query on the same pair finished with, as points fixed to each body. Bodies that have
// moved only a little since will still have nearly the same nearest features, so the next query can start there.
struct Cache {
  int size = 0;
  std::array<Vec3, 4> on_a, on_b;     // in each body's own frame
};

// What GJK finds out about the two shapes it was run on (the cores when `margins` is set, else the whole shapes).
struct Gjk {
  bool overlap = false;     // the origin is inside the difference set
  double distance = 0.0;    // between the two, when they do not overlap
  Vec3 on_a, on_b;          // the nearest points
  Vec3 direction;           // from the origin's nearest point: a good first guess for the next query on the same pair
  int iterations = 0;
  int supports = 0;         // how many times each shape was asked for its farthest point: the work done
  bool converged = true;
  Simplex simplex;
  Cache cache;              // hand to the next query on the same pair
};

// Runs GJK. It starts from `cache` if one is given, else along `guess`, else along the line between the centres.
inline Gjk gjk(const Body& a, const Body& b, bool with_margin, const Settings& settings = {}, const Vec3* guess = nullptr,
               const Cache* cache = nullptr) {
  Gjk out;
  Vec3 v;
  Simplex& s = out.simplex;
  double size2 = 0.0;                                 // how big the difference set is, to judge "zero" against
  bool inside = false;
  if (cache != nullptr && cache->size > 0) {
    for (int i = 0; i < cache->size; ++i) {
      const auto k = static_cast<std::size_t>(i);
      s.p[k].a = a.pose.point(cache->on_a[k]);
      s.p[k].b = b.pose.point(cache->on_b[k]);
      s.p[k].w = s.p[k].a - s.p[k].b;
      size2 = std::max(size2, norm2(s.p[k].w));
    }
    s.size = cache->size;
    inside = detail::reduce(s, v);
  } else {
    v = guess != nullptr ? *guess : a.pose.position - b.pose.position;
    if (norm2(v) <= 0.0) v = {1.0, 0.0, 0.0};
    s.p[0] = support(a, b, -v, with_margin);
    ++out.supports;
    s.size = 1;
    detail::reduce(s, v);
    size2 = norm2(s.p[0].w);
  }
  out.overlap = inside;
  for (out.iterations = 1; !inside && out.iterations <= settings.max_iterations; ++out.iterations) {
    const double vv = norm2(v);
    if (vv <= 1e-24 * size2 || vv <= 1e-300) {        // touching: the origin is on the simplex
      out.overlap = true;
      break;
    }
    const SupportPoint next = support(a, b, -v, with_margin);
    ++out.supports;
    size2 = std::max(size2, norm2(next.w));
    // No point of the set is closer to the origin than v.next / |v|, so this gap bounds the error.
    if (vv - dot(v, next.w) <= settings.tolerance * vv) break;
    bool seen = false;
    for (int i = 0; i < s.size; ++i) seen = seen || norm2(s.p[static_cast<std::size_t>(i)].w - next.w) <= 1e-28 * size2;
    if (seen) break;
    const Simplex before = s;
    s.p[static_cast<std::size_t>(s.size)] = next;
    ++s.size;
    Vec3 closer;
    if (detail::reduce(s, closer)) {
      out.overlap = true;
      break;
    }
    if (!(norm2(closer) < vv)) {                      // rounding: no progress, so keep what we had
      s = before;
      break;
    }
    v = closer;
  }
  if (out.iterations > settings.max_iterations) {
    out.iterations = settings.max_iterations;
    out.converged = false;
  }
  out.direction = v;
  out.cache.size = s.size;
  for (int i = 0; i < s.size; ++i) {
    const auto k = static_cast<std::size_t>(i);
    out.cache.on_a[k] = a.pose.to_local(s.p[k].a);
    out.cache.on_b[k] = b.pose.to_local(s.p[k].b);
  }
  if (!out.overlap) {
    out.distance = norm(v);
    for (int i = 0; i < s.size; ++i) {
      const auto k = static_cast<std::size_t>(i);
      out.on_a = out.on_a + s.p[k].a * s.weight[k];
      out.on_b = out.on_b + s.p[k].b * s.weight[k];
    }
  }
  return out;
}

}  // namespace collide
