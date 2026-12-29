# collision-detection-cpp

The geometry underneath a physics engine or a motion planner, in C++17 with no dependencies: how far apart two
convex shapes are (GJK), how deeply they overlap (EPA), and which pairs out of thousands are worth asking about
(a bounding-box tree, against sort-and-sweep and brute force). Every answer is checked against one worked out a
different way.

On 1.2 million random pairs of spheres, capsules, boxes, cylinders and convex hulls, the distance or depth agrees
with the closed-form answer to 2e-15 for every pair but one kind, and to 1e-9 for the depth of a sphere in a
cylinder, where the answer is only as exact as the tolerance asked for. No query ran out of iterations. The
experiments then measure three decisions that a textbook description leaves open: how to treat round shapes, what
to remember between queries, and which broad phase survives a badly arranged scene.

## Results

![Box tests against the number of boxes for three broad phases in two scenes; a refitted tree going stale; support
calls with and without a remembered simplex; and the cost of treating spheres as smooth shapes](docs/overview.png)

**Against closed-form answers** (200,000 random pairs of each kind, sizes 0.3 to 1, 40 to 76% of them overlapping)

| Pair | Largest error, apart | Largest error, overlapping | GJK rounds, mean (most) | Polytope rounds, mean (most) |
|---|---|---|---|---|
| Sphere and sphere | 2e-16 | 2e-16 | 1.0 (1) | never needed |
| Capsule and capsule | 7e-16 | 4e-16 | 2.4 (4) | never needed |
| Sphere and box | 2e-15 | 2e-15 | 2.6 (4) | 2.5 (5) |
| Box and box | 1e-15 | 2e-15 | 3.6 (10) | 5.7 (22) |
| Sphere and cylinder | 2e-15 | 1e-9 | 1.9 (5) | 24.2 (170) |
| Hull and hull | 2e-15 | 1e-15 | 3.6 (10) | 5.7 (20) |

**Remembering the last answer** (support-function calls per distance query, one body circling the other)

| Pair | Step | From scratch | From the last direction | From the last simplex |
|---|---|---|---|---|
| Box and box | 0.1° | 3.30 | 3.21 | 1.01 |
| | 1° | 3.30 | 3.24 | 1.09 |
| | 5° | 3.30 | 3.33 | 1.43 |
| | 20° | 3.25 | 3.64 | 2.56 |
| Two 60-point hulls | 1° | 3.26 | 3.08 | 1.25 |
| | 20° | 3.26 | 4.59 | 3.74 |
| Cylinder and box | 1° | 11.43 | 10.35 | 8.18 |
| | 20° | 11.42 | 12.31 | 11.47 |

**The broad phase** (box-against-box tests to find every overlapping pair)

| Boxes | Every pair | Sort and sweep | Tree | Sort and sweep, slab | Tree, slab |
|---|---|---|---|---|---|
| 100 | 4,950 | 959 | 637 | 2,393 | 579 |
| 1,000 | 499,500 | 46,924 | 9,579 | 248,845 | 6,609 |
| 10,000 | 49,995,000 | 2,183,469 | 120,923 | 25,200,246 | 69,611 |
| 30,000 | 449,985,000 | 13,666,669 | 387,741 | 227,070,649 | 213,773 |

- **A sphere is a point with a radius.** Every shape here is a core grown by a margin, so a sphere is a point and
  a capsule a segment. GJK runs on the cores and the margins are subtracted afterwards, and when the cores
  overlap the polytope search runs on them too and the margins are added to its depth. Sphere and capsule pairs
  then never need the polytope search at all, and a sphere inside a box needs 2.5 rounds of it.
- **Treated as smooth shapes, the same spheres are expensive and inexact.** The polytope search has to cover a
  curved surface with flat faces. Asked for a ten-thousandth of the shapes' size, it takes 49.8 rounds on average
  and 3 pairs in 12,353 give up at the limit of 256; at a millionth, 76.8 rounds and 17 give up. Two smooth
  capsules that are apart take GJK 14.3 rounds on average where their cores take 2.4.
- **A cylinder has no such escape,** which is why its row is the odd one out: its curved side is part of its
  core. Its depth takes 24.2 polytope rounds on average and is exact to the tolerance, 1e-9, not to rounding.
- **Remember the simplex, not the direction.** Starting GJK from the simplex the last query ended on, carried
  along with the bodies, takes one support call in place of 3.3 while the bodies move a degree or less between
  queries. Starting from the last answer's direction saves almost nothing, because the simplex still has to be
  rebuilt. Neither is free: at 20 degrees a step the remembered simplex is worse than starting afresh for the two
  hulls (3.74 calls against 3.26). All three starts give the same distance to 2e-10 or better.
- **A tree does a thirty-fifth of the work of sort-and-sweep at 30,000 boxes,** 387,741 box tests against 13.7
  million, and under a thousandth of brute force's.
- **Sort-and-sweep depends on the scene.** It sorts along one axis. With the same boxes arranged in a slab across
  that axis, nearly every box overlaps every other along it and the sweep does half of brute force's work: 227
  million tests at 30,000 boxes. The tree does not care, and all three methods find exactly the same pairs in
  every scene.
- **A tree that is only refitted goes stale.** After each move the old tree's boxes can be made to fit again
  without rebuilding it. With 10,000 boxes each drifting by up to half its size a round, the refitted tree makes
  1.5 times the tests of a new one after 8 rounds and 5.1 times after 64.

**Times** on one core of a laptop, the quickest of five runs:

| Query | Apart | Overlapping |
|---|---|---|
| Sphere and sphere | 62 ns | 62 ns |
| Capsule and capsule | 184 ns | 190 ns |
| Sphere and box | 202 ns | 356 ns |
| Box and box | 450 ns | 1,721 ns |
| Sphere and cylinder | 166 ns | 1,706 ns |
| Two spheres as smooth shapes, tolerance 1e-4 | 89 ns | 21,787 ns |

Two 60-point hulls a degree apart between queries take 504 ns from scratch and 224 ns from the last simplex. All
overlapping pairs among 10,000 scattered boxes take 207 ms by brute force (timed once), 10.9 ms by
sort-and-sweep, and 3.7 ms by the tree, of which 2.6 ms builds it and the rest walks it. Refitting it takes
0.05 ms.

## How it works

1. **Shapes are support functions** ([`shapes.hpp`](include/collide/shapes.hpp)). A convex shape is described by
   one function: the farthest point of the shape in a given direction. A box, a cylinder, a segment and the hull
   of a cloud of points each take a few lines, and nothing else in the library knows which shape it has.
2. **GJK** ([`gjk.hpp`](include/collide/gjk.hpp); Gilbert, Johnson and Keerthi, 1988). Two shapes overlap exactly
   when the set of differences between their points holds the origin, and their distance is the origin's distance
   to that set. GJK walks towards the origin holding a point, segment, triangle or tetrahedron inside the set,
   asking for one new support point a round, and stops when the distance is known to one part in 10 billion.
3. **EPA** ([`epa.hpp`](include/collide/epa.hpp); van den Bergen, 2001). When the shapes overlap, GJK ends with a
   tetrahedron round the origin. EPA grows it outwards, a support point at a time, until the face nearest the
   origin lies on the surface of the set. That face gives the depth, the direction to push, and the deepest points.
4. **The broad phase** ([`bvh.hpp`](include/collide/bvh.hpp)). The tree is built from the top down, splitting the
   boxes at the median of their centres along the axis they spread most on, and walked against itself to list
   overlapping pairs. Sort-and-sweep orders the boxes by where they start along x.
5. **The other way of working it out** ([`reference.hpp`](include/collide/reference.hpp)). Sphere, capsule and
   cylinder pairs have formulas. Two boxes apart are measured feature by feature, every corner against the other
   box and every edge against every edge; two boxes overlapping, by the separating-axis test over their 15 axes.

Two faults were found by comparing with those answers, and each now has a test. Faces of the growing polytope
that lie in one plane, as on a cylinder's flat end, were judged visible or not by rounding, which tore the
surface. And on curved shapes GJK's corners bunch into slivers, where rounding could say the origin was inside a
tetrahedron it was nowhere near.

## Limits

- **Convex shapes only.** A concave object has to be split into convex pieces first, and that is not done here.
- **No motion between queries.** Fast bodies can pass through each other between two queries. Sweeping a shape
  along its path (continuous collision detection) is not implemented.
- **One contact point per pair.** Two boxes resting face to face need several points to be stable in a physics
  engine, and building that patch is a further step.
- **Sort-and-sweep here always sorts along x.** Choosing the axis the boxes spread most on would rescue the slab,
  though not a pile that is crowded along every axis.
- **The tree is built by median split.** A surface-area heuristic gives better trees for uneven scenes, and
  rotating nodes during refits would slow the staleness measured above. Neither is here.
- **Double precision throughout.** In single precision the tolerances would need retuning.
- **Times are from one machine.** The counts above them are the same everywhere.

## Run it

A C++17 compiler and `make`. Python with matplotlib only for the figure.

```bash
make test          # 30 unit tests
make sanitize      # the same under AddressSanitizer and UndefinedBehaviorSanitizer
make study         # the counts: writes results/study.json, about 15 seconds
make bench         # the times: writes results/bench.json
python3 scripts/plot.py
```

```cpp
#include "collide/epa.hpp"
using namespace collide;

Body a{Shape::box({0.5, 0.5, 0.5}), {}};
Body b{Shape::capsule(0.2, 0.6), {Mat3::axis_angle({1, 0, 0}, 0.7), {1.5, 0.2, 0.0}}};
Contact c = contact(a, b);      // c.distance: the gap, or minus the depth; c.normal; c.on_a; c.on_b
```

## Tests

30 tests. Vectors, rotations and poses. Shapes: each support point; the farthest point of a placed body;
impossible shapes refused. Distance: spheres; boxes face to face, edge to edge and corner to corner; nearest
points on the surfaces; the bodies swapped; closed forms for five kinds of pair; a box against the hull of its
corners; a first guess and a remembered simplex changing the work but not the answer, on still and moving bodies;
overlap through the margins alone. Depth: boxes; a box deep inside another; the separating-axis test; moving by
the depth just separating; a smooth sphere to the tolerance; smooth shapes apart never called overlapping;
coincident centres, crossed capsules and touching faces; iteration limits reported. Broad phase: boxes overlapping
and merging; a tight box round a body; all three methods agreeing; tree queries against a scan; balance with
identical boxes; refitting after motion. And the reference answers themselves on cases done by hand.

## Where the numbers come from

Every number in this README comes from running the code in this repository.

## License

MIT, see [LICENSE](LICENSE). GJK is from Gilbert, Johnson and Keerthi, "A fast procedure for computing the distance
between complex objects in three-dimensional space" (1988); EPA from van den Bergen, "Proximity queries and
penetration depth computation on 3D game objects" (2001); the triangle, segment and box routines follow Ericson,
"Real-Time Collision Detection" (2005).
