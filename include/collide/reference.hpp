// Answers worked out a different way, for the pairs of shapes where that is possible. The tests and the study
// compare GJK and EPA against these. All return a signed distance: the gap, or minus the penetration depth.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "collide/shapes.hpp"

namespace collide {
namespace reference {

inline double clamp01(double value) { return std::min(1.0, std::max(0.0, value)); }

// Distance between segments p1-q1 and p2-q2 (Ericson, Real-Time Collision Detection, 5.1.9).
inline double segment_segment(const Vec3& p1, const Vec3& q1, const Vec3& p2, const Vec3& q2) {
  const Vec3 d1 = q1 - p1, d2 = q2 - p2, r = p1 - p2;
  const double a = dot(d1, d1), e = dot(d2, d2), f = dot(d2, r);
  double s = 0.0, t = 0.0;
  if (a <= 1e-300 && e <= 1e-300) return norm(r);
  if (a <= 1e-300) {
    t = clamp01(f / e);
  } else {
    const double c = dot(d1, r);
    if (e <= 1e-300) {
      s = clamp01(-c / a);
    } else {
      const double b = dot(d1, d2), bottom = a * e - b * b;
      s = bottom > 1e-300 ? clamp01((b * f - c * e) / bottom) : 0.0;
      t = (b * s + f) / e;
      if (t < 0.0) {
        t = 0.0;
        s = clamp01(-c / a);
      } else if (t > 1.0) {
        t = 1.0;
        s = clamp01((b - c) / a);
      }
    }
  }
  return norm((p1 + d1 * s) - (p2 + d2 * t));
}

inline double sphere_sphere(const Body& a, const Body& b) {
  return norm(a.pose.position - b.pose.position) - a.shape.margin - b.shape.margin;
}

inline double capsule_capsule(const Body& a, const Body& b) {
  const Vec3 up_a = a.pose.direction({0, 0, a.shape.half.z}), up_b = b.pose.direction({0, 0, b.shape.half.z});
  return segment_segment(a.pose.position - up_a, a.pose.position + up_a, b.pose.position - up_b, b.pose.position + up_b) -
         a.shape.margin - b.shape.margin;
}

// Distance from a point to a box with no rounding: above zero outside, below zero inside.
inline double point_box(const Vec3& world, const Body& box) {
  const Vec3 p = box.pose.to_local(world), h = box.shape.half;
  const Vec3 out{std::max(std::abs(p.x) - h.x, 0.0), std::max(std::abs(p.y) - h.y, 0.0), std::max(std::abs(p.z) - h.z, 0.0)};
  const double outside = norm(out);
  if (outside > 0.0) return outside;
  return -std::min({h.x - std::abs(p.x), h.y - std::abs(p.y), h.z - std::abs(p.z)});
}

inline double sphere_box(const Body& sphere, const Body& box) { return point_box(sphere.pose.position, box) - sphere.shape.margin; }

// Distance from a sphere to a cylinder.
inline double sphere_cylinder(const Body& sphere, const Body& cylinder) {
  const Vec3 p = cylinder.pose.to_local(sphere.pose.position);
  const double beside = std::sqrt(p.x * p.x + p.y * p.y) - cylinder.shape.half.x, beyond = std::abs(p.z) - cylinder.shape.half.z;
  const double outside = std::sqrt(std::max(beside, 0.0) * std::max(beside, 0.0) + std::max(beyond, 0.0) * std::max(beyond, 0.0));
  return (outside > 0.0 ? outside : std::max(beside, beyond)) - sphere.shape.margin;
}

inline std::array<Vec3, 8> corners(const Body& box) {
  std::array<Vec3, 8> out;
  for (std::size_t i = 0; i < 8; ++i)
    out[i] = box.pose.point({(i & 1U) ? box.shape.half.x : -box.shape.half.x, (i & 2U) ? box.shape.half.y : -box.shape.half.y,
                             (i & 4U) ? box.shape.half.z : -box.shape.half.z});
  return out;
}

// Two boxes by the separating axis test over their 15 candidate axes. Below zero, this is exactly minus the
// penetration depth. Above zero the boxes are apart, but the value is only a lower bound on the gap.
inline double box_box_axes(const Body& a, const Body& b) {
  std::array<Vec3, 15> axes;
  std::size_t count = 0;
  for (int i = 0; i < 3; ++i) axes[count++] = a.pose.rotation.column(i);
  for (int i = 0; i < 3; ++i) axes[count++] = b.pose.rotation.column(i);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      const Vec3 axis = cross(a.pose.rotation.column(i), b.pose.rotation.column(j));
      if (norm(axis) > 1e-9) axes[count++] = normalised(axis);
    }
  double best = -std::numeric_limits<double>::infinity();
  const Vec3 between = b.pose.position - a.pose.position;
  for (std::size_t k = 0; k < count; ++k) {
    double reach = 0.0;
    for (int i = 0; i < 3; ++i)
      reach += a.shape.half[i] * std::abs(dot(axes[k], a.pose.rotation.column(i))) + b.shape.half[i] * std::abs(dot(axes[k], b.pose.rotation.column(i)));
    best = std::max(best, std::abs(dot(axes[k], between)) - reach);
  }
  return best;
}

// The gap between two boxes that are apart, exactly: the least distance over every corner of one against the
// other, and every edge of one against every edge of the other.
inline double box_box_gap(const Body& a, const Body& b) {
  static const int edges[12][2] = {{0, 1}, {2, 3}, {4, 5}, {6, 7}, {0, 2}, {1, 3}, {4, 6}, {5, 7}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
  const auto ca = corners(a), cb = corners(b);
  double best = std::numeric_limits<double>::infinity();
  for (const Vec3& corner : ca) best = std::min(best, point_box(corner, b));
  for (const Vec3& corner : cb) best = std::min(best, point_box(corner, a));
  for (const auto& ea : edges)
    for (const auto& eb : edges)
      best = std::min(best, segment_segment(ca[static_cast<std::size_t>(ea[0])], ca[static_cast<std::size_t>(ea[1])],
                                            cb[static_cast<std::size_t>(eb[0])], cb[static_cast<std::size_t>(eb[1])]));
  return best;
}

// Two boxes: the exact gap when apart, the exact depth (as a negative number) when overlapping.
inline double box_box(const Body& a, const Body& b) {
  const double axes = box_box_axes(a, b);
  return axes > 0.0 ? box_box_gap(a, b) : axes;
}

}  // namespace reference
}  // namespace collide
