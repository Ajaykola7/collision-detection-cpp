// Vectors, rotations and poses: just enough linear algebra for collision queries.
#pragma once

#include <cmath>

namespace collide {

struct Vec3 {
  double x = 0.0, y = 0.0, z = 0.0;
  constexpr Vec3() = default;
  constexpr Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
  double operator[](int axis) const { return axis == 0 ? x : (axis == 1 ? y : z); }
  double& operator[](int axis) { return axis == 0 ? x : (axis == 1 ? y : z); }
};

inline Vec3 operator+(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator-(const Vec3& a) { return {-a.x, -a.y, -a.z}; }
inline Vec3 operator*(const Vec3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline Vec3 operator*(double s, const Vec3& a) { return a * s; }
inline Vec3 operator/(const Vec3& a, double s) { return {a.x / s, a.y / s, a.z / s}; }
inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm2(const Vec3& a) { return dot(a, a); }
inline double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }

// The unit vector along `a`, or the x axis when `a` has no length.
inline Vec3 normalised(const Vec3& a) {
  const double length = norm(a);
  return length > 0.0 ? a / length : Vec3{1.0, 0.0, 0.0};
}

// Any unit vector at right angles to `a`.
inline Vec3 perpendicular(const Vec3& a) {
  const Vec3 other = std::abs(a.x) <= std::abs(a.y) && std::abs(a.x) <= std::abs(a.z)
                         ? Vec3{1.0, 0.0, 0.0}
                         : (std::abs(a.y) <= std::abs(a.z) ? Vec3{0.0, 1.0, 0.0} : Vec3{0.0, 0.0, 1.0});
  return normalised(cross(a, other));
}

// A rotation, stored as a 3 by 3 matrix in row order.
struct Mat3 {
  double m[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

  Vec3 operator*(const Vec3& v) const {
    return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z, m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
            m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
  }
  // The transpose times `v`: for a rotation, the inverse rotation.
  Vec3 transposed_times(const Vec3& v) const {
    return {m[0][0] * v.x + m[1][0] * v.y + m[2][0] * v.z, m[0][1] * v.x + m[1][1] * v.y + m[2][1] * v.z,
            m[0][2] * v.x + m[1][2] * v.y + m[2][2] * v.z};
  }
  Mat3 operator*(const Mat3& other) const {
    Mat3 out;
    for (int r = 0; r < 3; ++r)
      for (int c = 0; c < 3; ++c)
        out.m[r][c] = m[r][0] * other.m[0][c] + m[r][1] * other.m[1][c] + m[r][2] * other.m[2][c];
    return out;
  }
  Vec3 column(int c) const { return {m[0][c], m[1][c], m[2][c]}; }

  // A turn of `angle` radians about `axis` (Rodrigues' formula).
  static Mat3 axis_angle(const Vec3& axis, double angle) {
    const Vec3 u = normalised(axis);
    const double c = std::cos(angle), s = std::sin(angle), t = 1.0 - c;
    Mat3 out;
    out.m[0][0] = c + u.x * u.x * t;
    out.m[0][1] = u.x * u.y * t - u.z * s;
    out.m[0][2] = u.x * u.z * t + u.y * s;
    out.m[1][0] = u.y * u.x * t + u.z * s;
    out.m[1][1] = c + u.y * u.y * t;
    out.m[1][2] = u.y * u.z * t - u.x * s;
    out.m[2][0] = u.z * u.x * t - u.y * s;
    out.m[2][1] = u.z * u.y * t + u.x * s;
    out.m[2][2] = c + u.z * u.z * t;
    return out;
  }
};

// Where a shape is: its own frame's rotation and origin, in the world.
struct Transform {
  Mat3 rotation;
  Vec3 position;

  Vec3 point(const Vec3& local) const { return rotation * local + position; }
  Vec3 to_local(const Vec3& world) const { return rotation.transposed_times(world - position); }
  Vec3 direction(const Vec3& local) const { return rotation * local; }
  Vec3 direction_to_local(const Vec3& world) const { return rotation.transposed_times(world); }
};

}  // namespace collide
