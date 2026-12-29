// Convex shapes, each described by one function: the farthest point of the shape in a given direction.
//
// A shape is a core (a point, a segment, a box, a cylinder or the hull of some points) grown by a margin:
// every point within `margin` of the core belongs to the shape. A sphere is a point with a margin and a capsule
// is a segment with one, which lets a distance query work on the simple core and subtract the margins after.
#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "collide/vec.hpp"

namespace collide {

struct Shape {
  enum class Core { Point, Segment, Box, Cylinder, Hull };

  Core core = Core::Point;
  Vec3 half;                 // Box: half the side lengths. Segment and Cylinder: z is half the length, x the radius.
  double margin = 0.0;
  std::vector<Vec3> points;  // Hull only.

  static Shape sphere(double radius) {
    if (!(radius > 0.0)) throw std::invalid_argument("a sphere needs a radius above zero");
    Shape out;
    out.margin = radius;
    return out;
  }

  // A capsule along the local z axis: every point within `radius` of a segment of half length `half_length`.
  static Shape capsule(double radius, double half_length) {
    if (!(radius > 0.0) || !(half_length >= 0.0)) throw std::invalid_argument("a capsule needs a radius above zero and a length of zero or more");
    Shape out;
    out.core = Core::Segment;
    out.half = {0.0, 0.0, half_length};
    out.margin = radius;
    return out;
  }

  // A box; with `rounding`, a box whose edges and corners are rounded off by that radius on the outside.
  static Shape box(const Vec3& half_extents, double rounding = 0.0) {
    if (!(half_extents.x > 0.0) || !(half_extents.y > 0.0) || !(half_extents.z > 0.0) || !(rounding >= 0.0))
      throw std::invalid_argument("a box needs sides above zero and rounding of zero or more");
    Shape out;
    out.core = Core::Box;
    out.half = half_extents;
    out.margin = rounding;
    return out;
  }

  // A cylinder along the local z axis, with flat ends.
  static Shape cylinder(double radius, double half_length) {
    if (!(radius > 0.0) || !(half_length > 0.0)) throw std::invalid_argument("a cylinder needs a radius and a length above zero");
    Shape out;
    out.core = Core::Cylinder;
    out.half = {radius, radius, half_length};
    return out;
  }

  // The smallest convex shape holding all the points.
  static Shape hull(std::vector<Vec3> cloud) {
    if (cloud.empty()) throw std::invalid_argument("a hull needs at least one point");
    Shape out;
    out.core = Core::Hull;
    out.points = std::move(cloud);
    return out;
  }

  // The farthest point of the core along `d`, both in the shape's own frame. `d` need not be a unit vector.
  Vec3 core_support(const Vec3& d) const {
    switch (core) {
      case Core::Point:
        return {};
      case Core::Segment:
        return {0.0, 0.0, d.z >= 0.0 ? half.z : -half.z};
      case Core::Box:
        return {d.x >= 0.0 ? half.x : -half.x, d.y >= 0.0 ? half.y : -half.y, d.z >= 0.0 ? half.z : -half.z};
      case Core::Cylinder: {
        const double across = std::sqrt(d.x * d.x + d.y * d.y);
        const double scale = across > 0.0 ? half.x / across : 0.0;
        return {d.x * scale, d.y * scale, d.z >= 0.0 ? half.z : -half.z};
      }
      case Core::Hull: {
        std::size_t best = 0;
        double reach = dot(points[0], d);
        for (std::size_t i = 1; i < points.size(); ++i) {
          const double here = dot(points[i], d);
          if (here > reach) {
            reach = here;
            best = i;
          }
        }
        return points[best];
      }
    }
    return {};
  }
};

// A shape somewhere in the world.
struct Body {
  Shape shape;
  Transform pose;
};

// The farthest point of the body along the world direction `d`, with or without its margin.
inline Vec3 support(const Body& body, const Vec3& d, bool with_margin) {
  const Vec3 on_core = body.pose.point(body.shape.core_support(body.pose.direction_to_local(d)));
  if (!with_margin || body.shape.margin <= 0.0) return on_core;
  return on_core + normalised(d) * body.shape.margin;
}

}  // namespace collide
