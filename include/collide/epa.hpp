// The expanding polytope algorithm, and the one query most callers want: how far apart, or how deep.
//
// When two shapes overlap, GJK ends with a tetrahedron round the origin inside the difference set. EPA grows that
// tetrahedron outwards, one support point at a time, until the face nearest the origin lies on the surface of the
// set. That face's distance is the penetration depth and its normal the direction to push the shapes apart.
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

#include "collide/gjk.hpp"

namespace collide {

struct Penetration {
  bool found = false;       // false when the difference set is flat: the shapes meet but have no volume in common
  double depth = 0.0;
  Vec3 normal;              // unit, from A towards B: moving B this way by `depth` just separates them
  Vec3 on_a, on_b;          // the deepest points: on A's surface inside B, and on B's surface inside A
  int iterations = 0;
  bool converged = false;
  double gap = 0.0;         // how far the true depth can be above `depth`
};

namespace detail {

struct Face {
  int a = 0, b = 0, c = 0;
  Vec3 normal;
  double distance = std::numeric_limits<double>::infinity();
  bool alive = true;
};

inline Face make_face(const std::vector<SupportPoint>& points, int a, int b, int c) {
  Face face;
  face.a = a;
  face.b = b;
  face.c = c;
  const Vec3& pa = points[static_cast<std::size_t>(a)].w;
  const Vec3 n = cross(points[static_cast<std::size_t>(b)].w - pa, points[static_cast<std::size_t>(c)].w - pa);
  const double area = norm(n);
  if (area > 1e-300) {                  // a face with no area keeps an infinite distance and is never chosen
    face.normal = n / area;
    face.distance = dot(face.normal, pa);
  }
  return face;
}

// Grows GJK's last simplex into a tetrahedron with some volume. Returns false if the difference set is flat.
inline bool to_tetrahedron(const Body& a, const Body& b, bool with_margin, Simplex& s, double size) {
  const double tiny = 1e-10 * size;
  if (s.size < 1) return false;
  if (s.size == 1) {
    static const Vec3 axes[6] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    for (const Vec3& axis : axes) {
      const SupportPoint next = support(a, b, axis, with_margin);
      if (norm(next.w - s.p[0].w) > tiny) {
        s.p[1] = next;
        s.size = 2;
        break;
      }
    }
    if (s.size == 1) return false;
  }
  if (s.size == 2) {
    const Vec3 line = normalised(s.p[1].w - s.p[0].w);
    Vec3 across = perpendicular(line);
    const Mat3 turn = Mat3::axis_angle(line, 1.0471975511965976);   // sixty degrees
    for (int k = 0; k < 6 && s.size == 2; ++k) {
      const SupportPoint next = support(a, b, across, with_margin);
      if (norm(cross(next.w - s.p[0].w, line)) > tiny) {
        s.p[2] = next;
        s.size = 3;
      }
      across = turn * across;
    }
    if (s.size == 2) return false;
  }
  if (s.size == 3) {
    const Vec3 normal = normalised(cross(s.p[1].w - s.p[0].w, s.p[2].w - s.p[0].w));
    for (const Vec3& way : {normal, -normal}) {
      const SupportPoint next = support(a, b, way, with_margin);
      if (std::abs(dot(next.w - s.p[0].w, normal)) > tiny) {
        s.p[3] = next;
        s.size = 4;
        break;
      }
    }
    if (s.size == 3) return false;
  }
  return true;
}

}  // namespace detail

// Penetration depth of two overlapping bodies (or of their cores), starting from the simplex GJK finished with.
inline Penetration penetration(const Body& a, const Body& b, bool with_margin, Simplex start, const Settings& settings = {}) {
  Penetration out;
  double size = 0.0;
  for (int i = 0; i < start.size; ++i) size = std::max(size, norm(start.p[static_cast<std::size_t>(i)].w));
  for (const Vec3& axis : {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}) size = std::max(size, norm(support(a, b, axis, with_margin).w));
  if (!detail::to_tetrahedron(a, b, with_margin, start, size)) {
    // A flat set with the origin on it: no depth, and any direction at right angles to it separates.
    if (start.size == 3) out.normal = normalised(cross(start.p[1].w - start.p[0].w, start.p[2].w - start.p[0].w));
    if (start.size == 2) out.normal = perpendicular(start.p[1].w - start.p[0].w);
    if (start.size == 1) out.normal = normalised(b.pose.position - a.pose.position);
    out.converged = true;
    return out;
  }

  std::vector<SupportPoint> points(start.p.begin(), start.p.end());
  const Vec3 inside = (points[0].w + points[1].w + points[2].w + points[3].w) * 0.25;
  std::vector<detail::Face> faces;
  static const int corners[4][3] = {{0, 1, 2}, {0, 3, 1}, {0, 2, 3}, {1, 3, 2}};
  for (const auto& corner : corners) {
    detail::Face face = detail::make_face(points, corner[0], corner[1], corner[2]);
    if (dot(face.normal, points[static_cast<std::size_t>(corner[0])].w - inside) < 0.0)   // make every normal point outwards
      face = detail::make_face(points, corner[0], corner[2], corner[1]);
    faces.push_back(face);
  }

  const double enough = settings.epa_tolerance * size;
  const double in_plane = 1e-12 * size;      // a point this close to a face's plane is in it: the face stays
  std::vector<std::pair<int, int>> rim;
  std::size_t nearest = 0;
  for (out.iterations = 1; out.iterations <= settings.epa_max_iterations; ++out.iterations) {
    nearest = faces.size();
    for (std::size_t i = 0; i < faces.size(); ++i)
      if (faces[i].alive && (nearest == faces.size() || faces[i].distance < faces[nearest].distance)) nearest = i;
    if (nearest == faces.size() || !std::isfinite(faces[nearest].distance)) return out;
    const detail::Face chosen = faces[nearest];
    const SupportPoint next = support(a, b, chosen.normal, with_margin);
    out.gap = dot(next.w, chosen.normal) - chosen.distance;
    if (out.gap <= enough) {
      out.converged = true;
      break;
    }
    // Remove every face the new point can see, and stitch the hole's rim to the new point.
    const int added = static_cast<int>(points.size());
    points.push_back(next);
    rim.clear();
    const auto edge = [&rim](int from, int to) {
      for (std::size_t i = 0; i < rim.size(); ++i) {
        if (rim[i].first == to && rim[i].second == from) {   // shared by two removed faces: not on the rim
          rim[i] = rim.back();
          rim.pop_back();
          return;
        }
      }
      rim.emplace_back(from, to);
    };
    for (auto& face : faces) {
      if (face.alive && dot(face.normal, next.w - points[static_cast<std::size_t>(face.a)].w) > in_plane) {
        face.alive = false;
        edge(face.a, face.b);
        edge(face.b, face.c);
        edge(face.c, face.a);
      }
    }
    if (rim.empty()) {            // rounding: the point is no further out than the face that asked for it
      points.pop_back();
      out.converged = true;
      break;
    }
    for (const auto& side : rim) faces.push_back(detail::make_face(points, side.first, side.second, added));
    if (faces.size() > 16 * points.size() + 64) break;      // rounding has torn the surface: stop, and say so
  }
  if (!out.converged) {             // out of iterations: answer with the nearest face there is, and say so
    out.iterations = std::min(out.iterations, settings.epa_max_iterations);
    nearest = faces.size();
    for (std::size_t i = 0; i < faces.size(); ++i)
      if (faces[i].alive && (nearest == faces.size() || faces[i].distance < faces[nearest].distance)) nearest = i;
    if (nearest == faces.size() || !std::isfinite(faces[nearest].distance)) return out;
  }

  const detail::Face& face = faces[nearest];
  out.found = true;
  out.depth = std::max(face.distance, 0.0);
  out.normal = face.normal;
  // Where the origin lands on the face, as weights of its three corners.
  const SupportPoint& pa = points[static_cast<std::size_t>(face.a)];
  const SupportPoint& pb = points[static_cast<std::size_t>(face.b)];
  const SupportPoint& pc = points[static_cast<std::size_t>(face.c)];
  const Vec3 foot = face.normal * face.distance;
  const Vec3 v0 = pb.w - pa.w, v1 = pc.w - pa.w, v2 = foot - pa.w;
  const double d00 = dot(v0, v0), d01 = dot(v0, v1), d11 = dot(v1, v1), d20 = dot(v2, v0), d21 = dot(v2, v1);
  const double bottom = d00 * d11 - d01 * d01;
  const double wb = bottom > 0.0 ? (d11 * d20 - d01 * d21) / bottom : 0.0;
  const double wc = bottom > 0.0 ? (d00 * d21 - d01 * d20) / bottom : 0.0;
  const double wa = 1.0 - wb - wc;
  out.on_a = pa.a * wa + pb.a * wb + pc.a * wc;
  out.on_b = pa.b * wa + pb.b * wb + pc.b * wc;
  return out;
}

// The answer to "how far apart are these two, or how deeply do they overlap?"
struct Contact {
  double distance = 0.0;    // above zero: the gap between them. Below zero: minus the penetration depth.
  Vec3 normal;              // unit, from A towards B
  Vec3 on_a, on_b;          // the nearest points, or the deepest ones when overlapping
  bool reliable = true;     // false if an iteration limit was hit
  int gjk_iterations = 0;
  int gjk_supports = 0;     // support-function calls GJK made
  int epa_iterations = 0;
  Vec3 direction;           // either of these can start the next query on the same pair: the direction between
  Cache cache;              // the nearest points, or (better) the simplex the search ended on
};

// Distance or penetration depth between two bodies. `guess` and `cache` may come from an earlier answer.
inline Contact contact(const Body& a, const Body& b, const Settings& settings = {}, const Vec3* guess = nullptr,
                       const Cache* cache = nullptr) {
  Contact out;
  const bool cores = settings.margins && (a.shape.margin > 0.0 || b.shape.margin > 0.0);
  const Gjk found = gjk(a, b, !cores, settings, guess, cache);
  out.gjk_iterations = found.iterations;
  out.gjk_supports = found.supports;
  out.direction = found.direction;
  out.cache = found.cache;
  out.reliable = found.converged;
  if (!found.overlap) {
    const double margins = cores ? a.shape.margin + b.shape.margin : 0.0;
    out.normal = normalised(found.on_b - found.on_a);
    out.distance = found.distance - margins;        // below zero when only the margins overlap: still exact
    out.on_a = found.on_a + out.normal * (cores ? a.shape.margin : 0.0);
    out.on_b = found.on_b - out.normal * (cores ? b.shape.margin : 0.0);
    return out;
  }
  // The cores overlap (or the whole shapes, when margins are not being used). The depth of the shapes is the
  // depth of what GJK ran on plus the margins left out, exactly.
  Penetration deep = penetration(a, b, !cores, found.simplex, settings);
  if (!deep.found) {
    for (int i = 0; i < found.simplex.size; ++i) {
      const auto k = static_cast<std::size_t>(i);
      deep.on_a = deep.on_a + found.simplex.p[k].a * found.simplex.weight[k];
      deep.on_b = deep.on_b + found.simplex.p[k].b * found.simplex.weight[k];
    }
  }
  out.epa_iterations = deep.iterations;
  out.reliable = out.reliable && deep.converged;
  out.normal = deep.normal;
  out.distance = -deep.depth - (cores ? a.shape.margin + b.shape.margin : 0.0);
  out.on_a = deep.on_a + out.normal * (cores ? a.shape.margin : 0.0);
  out.on_b = deep.on_b - out.normal * (cores ? b.shape.margin : 0.0);
  return out;
}

// Whether two bodies share a point: GJK alone, stopping as soon as it knows.
inline bool overlapping(const Body& a, const Body& b, const Settings& settings = {}) {
  const bool cores = settings.margins && (a.shape.margin > 0.0 || b.shape.margin > 0.0);
  const Gjk found = gjk(a, b, !cores, settings);
  return found.overlap || found.distance <= (cores ? a.shape.margin + b.shape.margin : 0.0);
}

}  // namespace collide
