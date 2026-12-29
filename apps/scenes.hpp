// The random cases and scenes that the study and the benchmark share.
#pragma once

#include <cmath>
#include <string>
#include <vector>

#include "collide/bvh.hpp"
#include "collide/epa.hpp"
#include "collide/random.hpp"
#include "collide/reference.hpp"

namespace scenes {

using namespace collide;

struct Case {
  Body a, b;
  double truth = 0.0;       // the signed distance worked out another way
};

inline Body place(const Shape& shape, const Vec3& position, const Mat3& rotation) {
  Body out;
  out.shape = shape;
  out.pose.position = position;
  out.pose.rotation = rotation;
  return out;
}

inline Shape box_as_hull(const Vec3& half) {
  std::vector<Vec3> points;
  for (int i = 0; i < 8; ++i) points.push_back({(i & 1) ? half.x : -half.x, (i & 2) ? half.y : -half.y, (i & 4) ? half.z : -half.z});
  return Shape::hull(points);
}

// A rounded lump: the hull of `count` points on an ellipsoid.
inline Shape lump(Random& random, int count) {
  std::vector<Vec3> points;
  while (static_cast<int>(points.size()) < count) {
    const Vec3 p = random.point(1.0);
    if (norm2(p) > 1.0 || norm2(p) < 1e-4) continue;
    const Vec3 on = normalised(p);
    points.push_back({0.6 * on.x, 0.5 * on.y, 0.4 * on.z});
  }
  return Shape::hull(points);
}

inline const std::vector<std::string>& kinds() {
  static const std::vector<std::string> names{"sphere-sphere", "capsule-capsule", "sphere-box", "box-box", "sphere-cylinder", "hull-hull"};
  return names;
}

// One random pair of the given kind, about as likely to overlap as not. Every draw is on its own line because
// C++ does not fix the order in which a function's arguments are worked out.
inline Case make(Random& random, std::size_t kind) {
  Case out;
  const auto size = [&random] { return random.between(0.3, 1.0); };
  const double s1 = size(), s2 = size(), s3 = size(), s4 = size(), s5 = size(), s6 = size();
  const Mat3 turn_a = random.rotation();
  const Mat3 turn_b = random.rotation();
  const Vec3 near = random.point(1.2), far = random.point(1.5);
  switch (kind) {
    case 0:
      out.a = place(Shape::sphere(s1), {}, Mat3{});
      out.b = place(Shape::sphere(s2), near, Mat3{});
      out.truth = reference::sphere_sphere(out.a, out.b);
      break;
    case 1:
      out.a = place(Shape::capsule(0.5 * s1, s2), {}, turn_a);
      out.b = place(Shape::capsule(0.5 * s3, s4), near, turn_b);
      out.truth = reference::capsule_capsule(out.a, out.b);
      break;
    case 2:
      out.a = place(Shape::sphere(s1), near, Mat3{});
      out.b = place(Shape::box({s2, s3, s4}), {}, turn_b);
      out.truth = reference::sphere_box(out.a, out.b);
      break;
    case 3:
      out.a = place(Shape::box({s1, s2, s3}), {}, turn_a);
      out.b = place(Shape::box({s4, s5, s6}), far, turn_b);
      out.truth = reference::box_box(out.a, out.b);
      break;
    case 4:
      out.a = place(Shape::sphere(s1), near, Mat3{});
      out.b = place(Shape::cylinder(s2, s3), {}, turn_b);
      out.truth = reference::sphere_cylinder(out.a, out.b);
      break;
    default:
      out.a = place(box_as_hull({s1, s2, s3}), {}, turn_a);
      out.b = place(box_as_hull({s4, s5, s6}), far, turn_b);
      out.truth = reference::box_box(place(Shape::box({s1, s2, s3}), {}, turn_a), place(Shape::box({s4, s5, s6}), far, turn_b));
      break;
  }
  return out;
}

// Boxes of side 0.2 to 1.0 with about two units of room each. "scattered" fills a cube. "slab" fills a thin
// sheet across the x axis, so that nearly every box shares its x range with every other.
inline std::vector<Aabb> boxes(Random& random, int count, bool slab) {
  const double room = 2.0 * static_cast<double>(count);
  const double side = slab ? std::sqrt(room / 2.0) / 2.0 : std::cbrt(room) / 2.0;
  std::vector<Aabb> out;
  for (int i = 0; i < count; ++i) {
    const double x = slab ? random.between(-1.0, 1.0) : random.between(-side, side);
    const double y = random.between(-side, side);
    const double z = random.between(-side, side);
    const double hx = random.between(0.1, 0.5), hy = random.between(0.1, 0.5), hz = random.between(0.1, 0.5);
    out.push_back({{x - hx, y - hy, z - hz}, {x + hx, y + hy, z + hz}});
  }
  return out;
}

// B circling A at a fixed distance and turning as it goes, `step` degrees at a time: the pair stays apart.
struct Orbit {
  Body a, b;
  Vec3 axis, arm;

  Orbit(Random& random, const Shape& first, const Shape& second) {
    a = place(first, {}, random.rotation());
    b = place(second, {}, Mat3{});
    Vec3 p = random.point(1.0);
    while (norm2(p) > 1.0 || norm2(p) < 1e-4) p = random.point(1.0);
    axis = normalised(p);
    arm = perpendicular(axis) * 2.5;
  }

  void move_to(double degrees) {
    const double angle = degrees * 0.017453292519943295;
    b.pose.position = Mat3::axis_angle(axis, angle) * arm;
    b.pose.rotation = Mat3::axis_angle(arm, 2.0 * angle) * Mat3::axis_angle(axis, angle);
  }
};

}  // namespace scenes
