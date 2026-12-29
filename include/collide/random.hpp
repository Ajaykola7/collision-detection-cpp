// Random numbers that come out the same on every compiler: the standard library's distributions do not promise that.
#pragma once

#include <cstdint>
#include <random>

#include "collide/vec.hpp"

namespace collide {

class Random {
 public:
  explicit Random(std::uint64_t seed) : engine_(seed) {}

  // Evenly between 0 and 1.
  double unit() { return static_cast<double>(engine_() >> 11U) * (1.0 / 9007199254740992.0); }
  double between(double lo, double hi) { return lo + (hi - lo) * unit(); }

  // Evenly inside the cube of half side `reach` about the origin.
  Vec3 point(double reach) { return {between(-reach, reach), between(-reach, reach), between(-reach, reach)}; }

  // A rotation about a random axis by a random angle.
  Mat3 rotation() {
    Vec3 axis = point(1.0);
    while (norm2(axis) > 1.0 || norm2(axis) < 1e-6) axis = point(1.0);
    return Mat3::axis_angle(axis, between(-3.14159265358979323846, 3.14159265358979323846));
  }

 private:
  std::mt19937_64 engine_;
};

}  // namespace collide
