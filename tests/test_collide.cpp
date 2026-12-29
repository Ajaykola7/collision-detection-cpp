#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "check.hpp"
#include "collide/bvh.hpp"
#include "collide/epa.hpp"
#include "collide/random.hpp"
#include "collide/reference.hpp"

using namespace collide;

namespace {

const double kPi = 3.14159265358979323846;

Body at(const Shape& shape, const Vec3& position, const Mat3& rotation = Mat3{}) {
  Body out;
  out.shape = shape;
  out.pose.position = position;
  out.pose.rotation = rotation;
  return out;
}

Shape box_as_hull(const Vec3& half) {
  std::vector<Vec3> points;
  for (int i = 0; i < 8; ++i) points.push_back({(i & 1) ? half.x : -half.x, (i & 2) ? half.y : -half.y, (i & 4) ? half.z : -half.z});
  return Shape::hull(points);
}

std::vector<Aabb> random_boxes(Random& random, int count, double room) {
  std::vector<Aabb> boxes;
  for (int i = 0; i < count; ++i) {
    const Vec3 centre{random.between(-room, room), random.between(-room, room), random.between(-room, room)};
    const Vec3 half{random.between(0.1, 0.5), random.between(0.1, 0.5), random.between(0.1, 0.5)};
    boxes.push_back({centre - half, centre + half});
  }
  return boxes;
}

Pairs sorted(Pairs pairs) {
  std::sort(pairs.begin(), pairs.end());
  return pairs;
}

}  // namespace

// ---------------------------------------------------------------------------------------------- vectors

TEST(vectors_dot_cross_and_length) {
  const Vec3 a{1, 2, 3}, b{4, 5, 6};
  CHECK_NEAR(dot(a, b), 32.0, 1e-12);
  const Vec3 c = cross(a, b);
  CHECK_NEAR(c.x, -3.0, 1e-12);
  CHECK_NEAR(c.y, 6.0, 1e-12);
  CHECK_NEAR(c.z, -3.0, 1e-12);
  CHECK_NEAR(norm(Vec3{3, 4, 12}), 13.0, 1e-12);
  CHECK_NEAR(norm(normalised(Vec3{0, 0, 0})), 1.0, 1e-12);        // no length: still a unit vector
  for (const Vec3& v : {Vec3{1, 0, 0}, Vec3{0, 2, 0}, Vec3{0, 0, -3}, Vec3{1, 1, 1}, Vec3{-2, 5, 0.1}}) {
    CHECK_NEAR(dot(perpendicular(v), v), 0.0, 1e-12);
    CHECK_NEAR(norm(perpendicular(v)), 1.0, 1e-12);
  }
}

TEST(rotations_turn_the_right_way_and_keep_lengths) {
  const Mat3 quarter = Mat3::axis_angle({0, 0, 1}, kPi / 2);
  const Vec3 turned = quarter * Vec3{1, 0, 0};
  CHECK_NEAR(turned.x, 0.0, 1e-12);
  CHECK_NEAR(turned.y, 1.0, 1e-12);
  Random random(1);
  for (int k = 0; k < 100; ++k) {
    const Mat3 r = random.rotation();
    const Vec3 v{random.between(-1, 1), random.between(-1, 1), random.between(-1, 1)};
    CHECK_NEAR(norm(r * v), norm(v), 1e-12);
    const Vec3 back = r.transposed_times(r * v);
    CHECK_NEAR(norm(back - v), 0.0, 1e-12);
    const Vec3 twice = (r * r) * v, one_by_one = r * (r * v);
    CHECK_NEAR(norm(twice - one_by_one), 0.0, 1e-12);
  }
}

TEST(poses_go_there_and_back) {
  Random random(2);
  Transform pose;
  pose.rotation = random.rotation();
  pose.position = {1, -2, 3};
  const Vec3 local{0.3, 0.4, -0.5};
  CHECK_NEAR(norm(pose.to_local(pose.point(local)) - local), 0.0, 1e-12);
  CHECK_NEAR(norm(pose.direction_to_local(pose.direction(local)) - local), 0.0, 1e-12);
}

// ---------------------------------------------------------------------------------------------- shapes

TEST(support_points_of_each_shape) {
  const Vec3 d{1, -2, 0.5};
  CHECK_NEAR(norm(Shape::sphere(2).core_support(d)), 0.0, 1e-12);                   // a sphere's core is a point
  CHECK_NEAR(Shape::capsule(0.2, 1.5).core_support(d).z, 1.5, 1e-12);
  CHECK_NEAR(Shape::capsule(0.2, 1.5).core_support(-d).z, -1.5, 1e-12);
  const Vec3 corner = Shape::box({1, 2, 3}).core_support(d);
  CHECK_NEAR(norm(corner - Vec3{1, -2, 3}), 0.0, 1e-12);
  const Vec3 rim = Shape::cylinder(2, 1).core_support({3, 4, -1});
  CHECK_NEAR(norm(rim - Vec3{1.2, 1.6, -1}), 0.0, 1e-12);
  CHECK_NEAR(norm(Shape::cylinder(2, 1).core_support({0, 0, 1}) - Vec3{0, 0, 1}), 0.0, 1e-12);   // straight along the axis
  const Shape hull = Shape::hull({{0, 0, 0}, {1, 0, 0}, {0, 3, 0}, {0, 0, -2}});
  CHECK_NEAR(norm(hull.core_support({0, 1, 0}) - Vec3{0, 3, 0}), 0.0, 1e-12);
  CHECK_NEAR(norm(hull.core_support({0, 0, -1}) - Vec3{0, 0, -2}), 0.0, 1e-12);
}

TEST(support_is_the_farthest_point_of_a_placed_body) {
  Random random(3);
  for (int k = 0; k < 200; ++k) {
    const Body body = at(Shape::box({0.5, 1.0, 1.5}, 0.2), {random.between(-1, 1), 2, 3}, random.rotation());
    const Vec3 d = normalised({random.between(-1, 1), random.between(-1, 1), random.between(-1, 1)});
    const double reach = dot(support(body, d, true), d);
    CHECK_NEAR(reach - dot(support(body, d, false), d), 0.2, 1e-12);              // the margin adds its radius, whatever the direction
    for (int i = 0; i < 20; ++i) {                                                // no other point of the body reaches further
      const Vec3 inside{random.between(-0.5, 0.5), random.between(-1, 1), random.between(-1.5, 1.5)};
      CHECK(dot(body.pose.point(inside), d) <= reach + 1e-12);
    }
  }
}

TEST(impossible_shapes_are_refused) {
  CHECK_THROWS(Shape::sphere(0.0));
  CHECK_THROWS(Shape::sphere(-1.0));
  CHECK_THROWS(Shape::capsule(0.0, 1.0));
  CHECK_THROWS(Shape::capsule(0.5, -1.0));
  CHECK_THROWS(Shape::box({1, 0, 1}));
  CHECK_THROWS(Shape::box({1, 1, 1}, -0.1));
  CHECK_THROWS(Shape::cylinder(1.0, 0.0));
  CHECK_THROWS(Shape::hull({}));
}

// ---------------------------------------------------------------------------------------------- distance

TEST(two_spheres_apart) {
  const Body a = at(Shape::sphere(1.0), {0, 0, 0}), b = at(Shape::sphere(0.5), {4, 0, 0});
  const Contact c = contact(a, b);
  CHECK_NEAR(c.distance, 2.5, 1e-12);
  CHECK_NEAR(norm(c.normal - Vec3{1, 0, 0}), 0.0, 1e-12);
  CHECK_NEAR(norm(c.on_a - Vec3{1, 0, 0}), 0.0, 1e-12);
  CHECK_NEAR(norm(c.on_b - Vec3{3.5, 0, 0}), 0.0, 1e-12);
  CHECK(c.reliable);
  CHECK(!overlapping(a, b));
}

TEST(two_boxes_face_to_face_edge_to_edge_and_corner_to_corner) {
  const Shape cube = Shape::box({1, 1, 1});
  CHECK_NEAR(contact(at(cube, {0, 0, 0}), at(cube, {3, 0, 0})).distance, 1.0, 1e-12);                 // parallel faces
  CHECK_NEAR(contact(at(cube, {0, 0, 0}), at(cube, {3, 3, 0})).distance, std::sqrt(2.0), 1e-12);      // parallel edges
  CHECK_NEAR(contact(at(cube, {0, 0, 0}), at(cube, {3, 3, 3})).distance, std::sqrt(3.0), 1e-12);      // corners
  const Body tipped = at(cube, {0, 0, 3}, Mat3::axis_angle({1, 1, 0}, std::atan(std::sqrt(2.0))));    // standing on a corner
  CHECK_NEAR(contact(at(cube, {0, 0, 0}), tipped).distance, 2.0 - std::sqrt(3.0), 1e-12);
}

TEST(the_nearest_points_are_on_the_surfaces_and_the_right_distance_apart) {
  Random random(4);
  for (int k = 0; k < 500; ++k) {
    const Body a = at(Shape::box({0.4, 0.6, 0.8}), {0, 0, 0}, random.rotation());
    const Body b = at(Shape::cylinder(0.5, 0.7), normalised({random.between(-1, 1), random.between(-1, 1), random.between(-1, 1)}) * 3.0, random.rotation());
    const Contact c = contact(a, b);
    CHECK(c.distance > 0.0);
    CHECK_NEAR(norm(c.normal), 1.0, 1e-12);
    CHECK_NEAR(norm((c.on_b - c.on_a) - c.normal * c.distance), 0.0, 1e-9);
    CHECK_NEAR(reference::point_box(c.on_a, a), 0.0, 1e-9);                       // on the box's surface
    CHECK_NEAR(dot(support(a, c.normal, true), c.normal), dot(c.on_a, c.normal), 1e-9);   // and no part of A reaches further towards B
    CHECK_NEAR(dot(support(b, -c.normal, true), -c.normal), dot(c.on_b, -c.normal), 1e-9);
  }
}

TEST(swapping_the_two_bodies_gives_the_same_distance_and_the_opposite_normal) {
  Random random(5);
  for (int k = 0; k < 300; ++k) {
    const Body a = at(Shape::box({0.5, 0.7, 0.9}), {0, 0, 0}, random.rotation());
    const Body b = at(Shape::capsule(0.3, 0.8), {random.between(-2, 2), random.between(-2, 2), random.between(-2, 2)}, random.rotation());
    const Contact ab = contact(a, b), ba = contact(b, a);
    CHECK_NEAR(ab.distance, ba.distance, 1e-7);
    CHECK_NEAR(norm(ab.normal + ba.normal), 0.0, 1e-5);
  }
}

TEST(distances_match_the_closed_forms) {
  Random random(6);
  double worst = 0.0;
  for (int k = 0; k < 4000; ++k) {
    const Body s1 = at(Shape::sphere(random.between(0.3, 1.0)), {0, 0, 0});
    const Body s2 = at(Shape::sphere(random.between(0.3, 1.0)), random.point(1.5));
    const Body c1 = at(Shape::capsule(random.between(0.15, 0.5), random.between(0.3, 1.0)), {0, 0, 0}, random.rotation());
    const Body c2 = at(Shape::capsule(random.between(0.15, 0.5), random.between(0.3, 1.0)), random.point(1.5), random.rotation());
    const Body b1 = at(Shape::box({random.between(0.3, 1.0), random.between(0.3, 1.0), random.between(0.3, 1.0)}), {0, 0, 0}, random.rotation());
    const Body b2 = at(Shape::box({random.between(0.3, 1.0), random.between(0.3, 1.0), random.between(0.3, 1.0)}), random.point(1.8), random.rotation());
    const Body y = at(Shape::cylinder(random.between(0.3, 1.0), random.between(0.3, 1.0)), {0, 0, 0}, random.rotation());
    worst = std::max(worst, std::abs(contact(s1, s2).distance - reference::sphere_sphere(s1, s2)));
    worst = std::max(worst, std::abs(contact(c1, c2).distance - reference::capsule_capsule(c1, c2)));
    worst = std::max(worst, std::abs(contact(b1, b2).distance - reference::box_box(b1, b2)));
    worst = std::max(worst, std::abs(contact(s2, b1).distance - reference::sphere_box(s2, b1)));
    worst = std::max(worst, std::abs(contact(s2, y).distance - reference::sphere_cylinder(s2, y)));
  }
  CHECK(worst < 1e-7);
}

TEST(a_box_and_the_hull_of_its_corners_are_the_same_shape) {
  Random random(7);
  for (int k = 0; k < 500; ++k) {
    const Vec3 half{random.between(0.3, 1.0), random.between(0.3, 1.0), random.between(0.3, 1.0)};
    const Mat3 turn = random.rotation();
    const Vec3 where = random.point(2.0);
    const Body other = at(Shape::box({0.5, 0.6, 0.7}), {0, 0, 0}, random.rotation());
    CHECK_NEAR(contact(at(Shape::box(half), where, turn), other).distance, contact(at(box_as_hull(half), where, turn), other).distance, 1e-9);
  }
}

TEST(a_first_guess_changes_the_work_but_not_the_answer) {
  Random random(8);
  for (int k = 0; k < 300; ++k) {
    const Body a = at(Shape::box({0.5, 0.7, 0.9}), {0, 0, 0}, random.rotation());
    const Body b = at(Shape::box({0.4, 0.4, 1.2}), normalised(random.point(1.0)) * 4.0, random.rotation());
    const Contact plain = contact(a, b);
    const Vec3 odd = random.point(1.0);
    CHECK_NEAR(contact(a, b, {}, &odd).distance, plain.distance, 1e-10);
    CHECK_NEAR(contact(a, b, {}, &plain.direction).distance, plain.distance, 1e-10);
    const Contact again = contact(a, b, {}, nullptr, &plain.cache);              // starting from the simplex the answer ended on
    CHECK_NEAR(again.distance, plain.distance, 1e-10);
    CHECK(again.gjk_iterations == 1);
    CHECK_NEAR(norm(again.on_a - plain.on_a), 0.0, 1e-9);
  }
}

TEST(a_cached_simplex_still_gives_the_right_answer_after_the_bodies_move) {
  Random random(16);
  long cold = 0, warm = 0;
  for (int k = 0; k < 40; ++k) {
    const Body a = at(Shape::box({0.5, 0.7, 0.9}), {0, 0, 0}, random.rotation());
    Body b = at(box_as_hull({0.4, 0.6, 0.5}), {0, 0, 0}, random.rotation());
    const Vec3 axis = normalised(random.point(1.0));
    Cache cache;
    for (int step = 0; step < 100; ++step) {                                      // round and through A, a degree at a time
      const double angle = 0.0174533 * step;
      b.pose.position = Mat3::axis_angle(axis, angle) * (perpendicular(axis) * (0.4 + 0.02 * step));
      b.pose.rotation = Mat3::axis_angle(axis, 0.5 * angle);
      const Contact fresh = contact(a, b), reused = contact(a, b, {}, nullptr, &cache);
      CHECK_NEAR(reused.distance, fresh.distance, 1e-9);
      CHECK_NEAR(reused.distance, reference::box_box(a, at(Shape::box({0.4, 0.6, 0.5}), b.pose.position, b.pose.rotation)), 1e-9);
      cold += fresh.gjk_iterations;
      warm += reused.gjk_iterations;
      cache = reused.cache;
    }
  }
  CHECK(warm < cold);
}

TEST(overlap_through_the_margins_alone_is_exact_and_needs_no_polytope) {
  const Body a = at(Shape::sphere(1.0), {0, 0, 0}), b = at(Shape::sphere(1.0), {1.5, 0, 0});
  const Contact c = contact(a, b);
  CHECK_NEAR(c.distance, -0.5, 1e-12);
  CHECK_NEAR(norm(c.normal - Vec3{1, 0, 0}), 0.0, 1e-12);
  CHECK_NEAR(norm(c.on_a - Vec3{1, 0, 0}), 0.0, 1e-12);                           // A's deepest point inside B
  CHECK_NEAR(norm(c.on_b - Vec3{0.5, 0, 0}), 0.0, 1e-12);
  CHECK(c.epa_iterations == 0);
  CHECK(overlapping(a, b));
}

// ---------------------------------------------------------------------------------------------- penetration

TEST(two_overlapping_boxes) {
  const Shape cube = Shape::box({1, 1, 1});
  const Contact c = contact(at(cube, {0, 0, 0}), at(cube, {1.5, 0.2, -0.1}));
  CHECK_NEAR(c.distance, -0.5, 1e-10);
  CHECK_NEAR(norm(c.normal - Vec3{1, 0, 0}), 0.0, 1e-9);
  CHECK(c.reliable);
  CHECK(c.epa_iterations > 0);
}

TEST(a_small_box_deep_inside_a_big_one) {
  const Contact c = contact(at(Shape::box({5, 4, 3}), {0, 0, 0}), at(Shape::box({0.5, 0.5, 0.5}), {0.2, 0.1, 2.0}));
  CHECK_NEAR(c.distance, -1.5, 1e-10);                                            // out through the nearest face: 3 - 2 + 0.5
  CHECK_NEAR(norm(c.normal - Vec3{0, 0, 1}), 0.0, 1e-9);
}

TEST(depths_match_the_separating_axis_test) {
  Random random(9);
  double worst = 0.0;
  int deep = 0;
  for (int k = 0; k < 4000; ++k) {
    const Body a = at(Shape::box({random.between(0.3, 1.0), random.between(0.3, 1.0), random.between(0.3, 1.0)}), {0, 0, 0}, random.rotation());
    const Body b = at(Shape::box({random.between(0.3, 1.0), random.between(0.3, 1.0), random.between(0.3, 1.0)}), random.point(0.9), random.rotation());
    const double truth = reference::box_box_axes(a, b);
    if (truth >= 0.0) continue;
    ++deep;
    const Contact c = contact(a, b);
    CHECK(c.reliable);
    worst = std::max(worst, std::abs(c.distance - truth));
  }
  CHECK(deep > 3000);
  CHECK(worst < 1e-9);
}

TEST(moving_by_the_depth_along_the_normal_just_separates) {
  Random random(10);
  for (int k = 0; k < 500; ++k) {
    const Body a = at(Shape::box({0.6, 0.8, 1.0}), {0, 0, 0}, random.rotation());
    Body b = at(Shape::cylinder(0.5, 0.7), random.point(0.7), random.rotation());
    const Contact c = contact(a, b);
    if (c.distance >= 0.0) continue;
    CHECK_NEAR(norm(c.normal), 1.0, 1e-9);
    CHECK_NEAR(norm((c.on_a - c.on_b) - c.normal * (-c.distance)), 0.0, 1e-6);    // the deepest points are the depth apart
    const Vec3 start = b.pose.position;
    b.pose.position = start + c.normal * (-c.distance + 1e-4);
    CHECK(!overlapping(a, b));
    b.pose.position = start + c.normal * (-c.distance - 1e-4);
    CHECK(overlapping(a, b));
  }
}

TEST(a_sphere_treated_as_a_smooth_shape_gets_the_depth_to_the_tolerance) {
  Settings smooth;
  smooth.margins = false;
  smooth.epa_tolerance = 1e-6;
  const Body a = at(Shape::sphere(1.0), {0, 0, 0}), b = at(Shape::sphere(0.7), {0.9, 0.4, -0.3});
  const double truth = reference::sphere_sphere(a, b);
  const Contact c = contact(a, b, smooth);
  CHECK(c.reliable);
  CHECK(c.epa_iterations > 10);                                                   // many flat faces to follow a curved surface
  CHECK(c.distance >= truth - 1e-12);                                             // the depth found is never more than the true one
  CHECK_NEAR(c.distance, truth, 3.4e-6);                                          // 1e-6 of the shapes' size, 3.4
  CHECK_NEAR(contact(a, b).distance, truth, 1e-12);                               // with margins: exact
}

TEST(smooth_shapes_that_are_apart_are_never_called_overlapping) {
  // On a curved shape the search's corners bunch together into thin slivers, where "is the origin inside this
  // tetrahedron?" is decided by rounding. An early version answered yes and reported pairs 0.2 apart as touching.
  Settings smooth;
  smooth.margins = false;
  Random random(17);
  double worst = 0.0;
  int apart = 0;
  for (int k = 0; k < 20000; ++k) {
    const double r1 = random.between(0.15, 0.5), h1 = random.between(0.3, 1.0), r2 = random.between(0.15, 0.5), h2 = random.between(0.3, 1.0);
    const Mat3 turn1 = random.rotation();
    const Mat3 turn2 = random.rotation();
    const Body a = at(Shape::capsule(r1, h1), {0, 0, 0}, turn1), b = at(Shape::capsule(r2, h2), random.point(1.2), turn2);
    const double truth = reference::capsule_capsule(a, b);
    if (truth <= 0.0) continue;
    ++apart;
    worst = std::max(worst, std::abs(contact(a, b, smooth).distance - truth));
  }
  CHECK(apart > 8000);
  CHECK(worst < 1e-6);
}

TEST(awkward_overlaps) {
  const Shape ball = Shape::sphere(1.0), cube = Shape::box({1, 1, 1});
  const Contact same_centre = contact(at(ball, {0, 0, 0}), at(ball, {0, 0, 0}));  // every direction is as good as any other
  CHECK(same_centre.reliable);
  CHECK_NEAR(same_centre.distance, -2.0, 1e-6);
  const Contact same_box = contact(at(cube, {0, 0, 0}), at(cube, {0, 0, 0}));
  CHECK_NEAR(same_box.distance, -2.0, 1e-9);
  // Two capsules crossing through each other's axes: their cores meet in a single point.
  const Contact crossed = contact(at(Shape::capsule(0.3, 1.0), {0, 0, 0}), at(Shape::capsule(0.2, 1.0), {0, 0, 0}, Mat3::axis_angle({1, 0, 0}, kPi / 2)));
  CHECK(crossed.reliable);
  CHECK_NEAR(crossed.distance, -0.5, 1e-6);
  // Two boxes sharing a face exactly: touching, with no depth.
  const Contact touching = contact(at(cube, {0, 0, 0}), at(cube, {2, 0, 0}));
  CHECK_NEAR(touching.distance, 0.0, 1e-9);
}

TEST(running_out_of_iterations_is_reported) {
  Settings hurried;
  hurried.margins = false;
  hurried.epa_max_iterations = 5;
  const Contact c = contact(at(Shape::sphere(1.0), {0, 0, 0}), at(Shape::sphere(1.0), {0.5, 0.3, 0.2}), hurried);
  CHECK(!c.reliable);
  CHECK(c.distance < 0.0);
  CHECK(c.epa_iterations == 5);
  Settings one_step;
  one_step.margins = false;
  one_step.max_iterations = 1;
  CHECK(!contact(at(Shape::sphere(1.0), {0, 0, 0}), at(Shape::box({1, 1, 1}), {4, 3, 2}), one_step).reliable);
}

// ---------------------------------------------------------------------------------------------- broad phase

TEST(boxes_overlap_and_merge) {
  const Aabb a{{0, 0, 0}, {1, 1, 1}}, b{{0.5, 0.5, 0.5}, {2, 2, 2}}, c{{1.5, 0, 0}, {2, 1, 1}}, d{{1, 1, 1}, {3, 3, 3}};
  CHECK(overlaps(a, b));
  CHECK(!overlaps(a, c));
  CHECK(overlaps(a, d));                                                          // sharing one corner counts
  const Aabb all = merged(a, c);
  CHECK_NEAR(all.lo.x, 0.0, 1e-12);
  CHECK_NEAR(all.hi.x, 2.0, 1e-12);
}

TEST(the_box_round_a_body_is_tight) {
  Random random(11);
  for (int k = 0; k < 100; ++k) {
    const Body body = at(Shape::box({0.3, 0.6, 0.9}, 0.1), random.point(3.0), random.rotation());
    const Aabb box = bounds(body);
    Vec3 lo{1e9, 1e9, 1e9}, hi{-1e9, -1e9, -1e9};
    Body bare = body;
    bare.shape.margin = 0.0;
    for (const Vec3& corner : reference::corners(bare))
      for (int axis = 0; axis < 3; ++axis) {
        lo[axis] = std::min(lo[axis], corner[axis] - 0.1);
        hi[axis] = std::max(hi[axis], corner[axis] + 0.1);
      }
    CHECK_NEAR(norm(box.lo - lo), 0.0, 1e-12);
    CHECK_NEAR(norm(box.hi - hi), 0.0, 1e-12);
  }
  const Aabb ball = bounds(at(Shape::sphere(2.0), {1, 1, 1}));
  CHECK_NEAR(ball.lo.x, -1.0, 1e-12);
  CHECK_NEAR(ball.hi.z, 3.0, 1e-12);
}

TEST(all_three_broad_phases_find_the_same_pairs) {
  Random random(12);
  for (int count : {0, 1, 2, 3, 17, 200, 1500}) {
    const std::vector<Aabb> boxes = random_boxes(random, count, std::cbrt(static_cast<double>(count) + 1.0) * 0.6);
    std::size_t brute = 0, sweep = 0;
    const Pairs expected = sorted(pairs_brute_force(boxes, &brute));
    CHECK(brute == static_cast<std::size_t>(count) * static_cast<std::size_t>(std::max(count - 1, 0)) / 2);
    CHECK(sorted(pairs_sweep(boxes, &sweep)) == expected);
    const Tree tree(boxes);
    CHECK(sorted(tree.pairs()) == expected);
    if (count >= 200) {
      CHECK(!expected.empty());
      CHECK(sweep < brute);
    }
    if (count >= 1500) CHECK(tree.tests() < sweep);
  }
}

TEST(a_tree_query_finds_what_a_scan_finds) {
  Random random(13);
  const std::vector<Aabb> boxes = random_boxes(random, 800, 5.0);
  const Tree tree(boxes);
  for (int k = 0; k < 200; ++k) {
    const Aabb probe = random_boxes(random, 1, 5.0)[0];
    std::vector<int> found, expected;
    tree.query(probe, [&found](int item) { found.push_back(item); });
    for (std::size_t i = 0; i < boxes.size(); ++i)
      if (overlaps(boxes[i], probe)) expected.push_back(static_cast<int>(i));
    std::sort(found.begin(), found.end());
    CHECK(found == expected);
    CHECK(tree.tests() < boxes.size());                                           // far fewer tests than a scan
  }
}

TEST(the_tree_is_balanced_even_when_every_box_is_the_same) {
  CHECK(Tree(std::vector<Aabb>{}).empty());
  CHECK(Tree(std::vector<Aabb>{}).depth() == 0);
  Random random(14);
  CHECK(Tree(random_boxes(random, 1024, 8.0)).depth() == 11);                     // 1,024 leaves: ten splits
  CHECK(Tree(random_boxes(random, 1000, 8.0)).size() == 1999);
  const std::vector<Aabb> same(300, Aabb{{0, 0, 0}, {1, 1, 1}});
  const Tree tree(same);
  CHECK(tree.depth() == 10);
  CHECK(tree.pairs().size() == 300 * 299 / 2);
}

TEST(refitting_after_the_boxes_move_still_finds_every_pair) {
  Random random(15);
  std::vector<Aabb> boxes = random_boxes(random, 600, 4.0);
  Tree tree(boxes);
  for (int round = 0; round < 5; ++round) {
    for (Aabb& box : boxes) {
      const Vec3 step = random.point(0.5);
      box.lo = box.lo + step;
      box.hi = box.hi + step;
    }
    tree.refit(boxes);
    CHECK(sorted(tree.pairs()) == sorted(pairs_brute_force(boxes)));
  }
}

// ---------------------------------------------------------------------------------------------- the references themselves

TEST(reference_answers_on_cases_done_by_hand) {
  CHECK_NEAR(reference::segment_segment({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}), 1.0, 1e-12);         // parallel
  CHECK_NEAR(reference::segment_segment({0, 0, 0}, {1, 0, 0}, {0.5, -1, 2}, {0.5, 1, 2}), 2.0, 1e-12);    // crossing, apart in z
  CHECK_NEAR(reference::segment_segment({0, 0, 0}, {1, 0, 0}, {3, 4, 0}, {3, 9, 0}), std::sqrt(20.0), 1e-12);   // end to end
  CHECK_NEAR(reference::segment_segment({0, 0, 0}, {0, 0, 0}, {3, 4, 0}, {3, 4, 0}), 5.0, 1e-12);         // two points
  const Body cube = at(Shape::box({1, 2, 3}), {0, 0, 0});
  CHECK_NEAR(reference::point_box({2, 0, 0}, cube), 1.0, 1e-12);
  CHECK_NEAR(reference::point_box({2, 3, 0}, cube), std::sqrt(2.0), 1e-12);
  CHECK_NEAR(reference::point_box({0.5, 0, 0}, cube), -0.5, 1e-12);
  CHECK_NEAR(reference::box_box_axes(cube, at(Shape::box({1, 1, 1}), {1.5, 0, 0})), -0.5, 1e-12);
  CHECK_NEAR(reference::box_box(cube, at(Shape::box({1, 1, 1}), {4, 5, 0})), std::sqrt(8.0), 1e-12);      // edge to edge
  CHECK(reference::box_box_axes(cube, at(Shape::box({1, 1, 1}), {4, 5, 6})) < reference::box_box(cube, at(Shape::box({1, 1, 1}), {4, 5, 6})));
  CHECK_NEAR(reference::sphere_cylinder(at(Shape::sphere(0.5), {3, 0, 0}), at(Shape::cylinder(1, 2), {0, 0, 0})), 1.5, 1e-12);
  CHECK_NEAR(reference::sphere_cylinder(at(Shape::sphere(0.5), {0, 0, 1.5}), at(Shape::cylinder(1, 2), {0, 0, 0})), -1.0, 1e-12);
}

int main() { return check::run_all(); }
