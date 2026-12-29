// Every count in the README: how accurate the narrow phase is and how much work it does, what treating a sphere
// as a point with a radius saves, what remembering the last answer saves, and how the three broad phases scale.
// Nothing here is timed (see bench.cpp), so the output is the same on every machine.
//
//   ./build/study results        writes results/study.json

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "scenes.hpp"

using namespace collide;

namespace {

struct Accuracy {
  long apart = 0, overlapping = 0, polytope = 0, unreliable = 0, gjk_total = 0, epa_total = 0;
  int gjk_max = 0, epa_max = 0;
  double worst_apart = 0.0, worst_overlapping = 0.0;

  void add(const Contact& found, double truth) {
    const double error = std::abs(found.distance - truth);
    if (truth > 0.0) {
      ++apart;
      worst_apart = std::max(worst_apart, error);
    } else {
      ++overlapping;
      worst_overlapping = std::max(worst_overlapping, error);
    }
    polytope += found.epa_iterations > 0;
    unreliable += !found.reliable;
    gjk_total += found.gjk_iterations;
    epa_total += found.epa_iterations;
    gjk_max = std::max(gjk_max, found.gjk_iterations);
    epa_max = std::max(epa_max, found.epa_iterations);
  }

  std::string json() const {
    char text[512];
    std::snprintf(text, sizeof text,
                  "{\"apart\": %ld, \"overlapping\": %ld, \"worst_error_apart\": %.3e, \"worst_error_overlapping\": %.3e, "
                  "\"gjk_mean\": %.4f, \"gjk_max\": %d, \"needed_polytope\": %ld, \"epa_mean\": %.4f, \"epa_max\": %d, \"unreliable\": %ld}",
                  apart, overlapping, worst_apart, worst_overlapping, static_cast<double>(gjk_total) / static_cast<double>(std::max(1L, apart + overlapping)),
                  gjk_max, polytope, static_cast<double>(epa_total) / static_cast<double>(std::max(1L, polytope)), epa_max, unreliable);
    return text;
  }
};

}  // namespace

int main(int argc, char** argv) {
  const std::string folder = argc > 1 ? argv[1] : "results";
  const int cases = argc > 2 ? std::atoi(argv[2]) : 200000;
  if (cases < 10) {
    std::cerr << "the number of random pairs of each kind must be a whole number of 10 or more\n";
    return 1;
  }
  std::ofstream out(folder + "/study.json");
  if (!out) {
    std::cerr << "cannot write to " << folder << "/study.json: does the folder exist?\n";
    return 1;
  }
  out << "{\n \"cases\": " << cases << ",\n";

  // 1. Against answers worked out another way.
  out << " \"accuracy\": {\n";
  for (std::size_t kind = 0; kind < scenes::kinds().size(); ++kind) {
    Random random(100 + kind);
    Accuracy row;
    for (int k = 0; k < cases; ++k) {
      const scenes::Case made = scenes::make(random, kind);
      row.add(contact(made.a, made.b), made.truth);
    }
    out << "  \"" << scenes::kinds()[kind] << "\": " << row.json() << (kind + 1 < scenes::kinds().size() ? ",\n" : "\n");
    std::printf("%-16s apart %6ld worst error %.1e | overlapping %6ld worst error %.1e | GJK mean %.2f max %d | polytope %ld mean %.1f max %d | unreliable %ld\n",
                scenes::kinds()[kind].c_str(), row.apart, row.worst_apart, row.overlapping, row.worst_overlapping,
                static_cast<double>(row.gjk_total) / cases, row.gjk_max, row.polytope,
                static_cast<double>(row.epa_total) / static_cast<double>(std::max(1L, row.polytope)), row.epa_max, row.unreliable);
  }
  out << " },\n";

  // 2. The same round shapes without the trick: a sphere as a smooth shape, not a point with a radius.
  out << " \"smooth\": {\n";
  const int fewer = cases / 10;
  for (std::size_t kind = 0; kind < 2; ++kind) {
    out << "  \"" << scenes::kinds()[kind] << "\": {\n";
    const double tolerances[4] = {1e-2, 1e-3, 1e-4, 1e-6};
    for (int t = 0; t < 4; ++t) {
      Settings smooth;
      smooth.margins = false;
      smooth.epa_tolerance = tolerances[t];
      Random random(100 + kind);
      Accuracy row;
      for (int k = 0; k < fewer; ++k) {
        const scenes::Case made = scenes::make(random, kind);
        row.add(contact(made.a, made.b, smooth), made.truth);
      }
      out << "   \"polytope tolerance " << tolerances[t] << "\": " << row.json() << (t < 3 ? ",\n" : "\n");
      std::printf("smooth %-16s tolerance %.0e: apart worst %.1e, GJK mean %.2f max %d | overlapping worst %.1e, polytope mean %.1f max %d, unreliable %ld of %ld\n",
                  scenes::kinds()[kind].c_str(), tolerances[t], row.worst_apart, static_cast<double>(row.gjk_total) / fewer, row.gjk_max,
                  row.worst_overlapping, static_cast<double>(row.epa_total) / static_cast<double>(std::max(1L, row.polytope)), row.epa_max, row.unreliable, row.overlapping);
    }
    out << "  }" << (kind == 0 ? ",\n" : "\n");
  }
  out << " },\n";

  // 3. Starting each query from the last one's answer, for a pair in steady relative motion.
  out << " \"warm\": [\n";
  const char* pairs[3] = {"box-box", "lump-lump", "cylinder-box"};
  const double steps[4] = {0.1, 1.0, 5.0, 20.0};
  for (int pair = 0; pair < 3; ++pair) {
    for (int s = 0; s < 4; ++s) {
      Random random(200 + static_cast<std::uint64_t>(pair));
      long cold = 0, direction = 0, simplex = 0, queries = 0;
      double disagreement = 0.0;
      for (int run = 0; run < 50; ++run) {
        const Shape first = pair == 0 ? Shape::box({0.5, 0.4, 0.3}) : (pair == 1 ? scenes::lump(random, 60) : Shape::cylinder(0.4, 0.5));
        const Shape second = pair == 1 ? scenes::lump(random, 60) : Shape::box({0.3, 0.5, 0.4});
        scenes::Orbit orbit(random, first, second);
        Vec3 last_direction;
        Cache last_simplex;
        for (int k = 0; k < 1000; ++k) {
          orbit.move_to(steps[s] * k);
          const Contact fresh = contact(orbit.a, orbit.b);
          const Contact by_direction = contact(orbit.a, orbit.b, {}, k > 0 ? &last_direction : nullptr);
          const Contact by_simplex = contact(orbit.a, orbit.b, {}, nullptr, &last_simplex);
          disagreement = std::max({disagreement, std::abs(by_direction.distance - fresh.distance), std::abs(by_simplex.distance - fresh.distance)});
          cold += fresh.gjk_supports;
          direction += by_direction.gjk_supports;
          simplex += by_simplex.gjk_supports;
          ++queries;
          last_direction = by_direction.direction;
          last_simplex = by_simplex.cache;
        }
      }
      const double n = static_cast<double>(queries);
      char text[256];
      std::snprintf(text, sizeof text, "  {\"pair\": \"%s\", \"step_deg\": %.1f, \"cold\": %.4f, \"direction\": %.4f, \"simplex\": %.4f, \"largest_disagreement\": %.3e}",
                    pairs[pair], steps[s], static_cast<double>(cold) / n, static_cast<double>(direction) / n, static_cast<double>(simplex) / n, disagreement);
      out << text << (pair == 2 && s == 3 ? "\n" : ",\n");
      std::printf("warm %-12s step %4.1f deg: support calls cold %.2f, from the last direction %.2f, from the last simplex %.2f (answers differ by at most %.1e)\n",
                  pairs[pair], steps[s], static_cast<double>(cold) / n, static_cast<double>(direction) / n, static_cast<double>(simplex) / n, disagreement);
    }
  }
  out << " ],\n";

  // 4. The broad phase: how many box tests each method makes.
  out << " \"broad\": [\n";
  const int sizes[6] = {100, 300, 1000, 3000, 10000, 30000};
  for (int scene = 0; scene < 2; ++scene) {
    for (int n = 0; n < 6; ++n) {
      Random random(300 + static_cast<std::uint64_t>(scene));
      const std::vector<Aabb> boxes = scenes::boxes(random, sizes[n], scene == 1);
      std::size_t brute = 0, sweep = 0;
      Pairs a = pairs_brute_force(boxes, &brute), b = pairs_sweep(boxes, &sweep);
      const Tree tree(boxes);
      Pairs c = tree.pairs();
      std::sort(a.begin(), a.end());
      std::sort(b.begin(), b.end());
      std::sort(c.begin(), c.end());
      char text[256];
      std::snprintf(text, sizeof text, "  {\"scene\": \"%s\", \"boxes\": %d, \"pairs\": %zu, \"same_pairs\": %s, \"brute\": %zu, \"sweep\": %zu, \"tree\": %zu, \"depth\": %d}",
                    scene == 0 ? "scattered" : "slab", sizes[n], a.size(), a == b && a == c ? "true" : "false", brute, sweep, tree.tests(), tree.depth());
      out << text << (scene == 1 && n == 5 ? "\n" : ",\n");
      std::printf("broad %-9s %6d boxes, %6zu pairs (all agree: %s): tests brute %zu, sweep %zu, tree %zu\n", scene == 0 ? "scattered" : "slab", sizes[n], a.size(),
                  a == b && a == c ? "yes" : "NO", brute, sweep, tree.tests());
    }
  }
  out << " ],\n";

  // 5. A tree refitted as the boxes drift, against one built afresh.
  out << " \"refit\": [\n";
  {
    Random random(400);
    std::vector<Aabb> boxes = scenes::boxes(random, 10000, false);
    Tree kept(boxes);
    int moved = 0;
    const int rounds[8] = {0, 1, 2, 4, 8, 16, 32, 64};
    for (int r = 0; r < 8; ++r) {
      for (; moved < rounds[r]; ++moved) {
        for (Aabb& box : boxes) {
          const Vec3 step = random.point(0.3);
          box.lo = box.lo + step;
          box.hi = box.hi + step;
        }
      }
      kept.refit(boxes);
      const std::size_t found = kept.pairs().size(), refit_tests = kept.tests();
      const Tree fresh(boxes);
      const std::size_t expected = fresh.pairs().size();
      char text[256];
      std::snprintf(text, sizeof text, "  {\"rounds\": %d, \"pairs\": %zu, \"same_pairs\": %s, \"refitted\": %zu, \"rebuilt\": %zu}", rounds[r], expected,
                    found == expected ? "true" : "false", refit_tests, fresh.tests());
      out << text << (r == 7 ? "\n" : ",\n");
      std::printf("refit after %2d rounds of drift: %zu pairs, tests with the old tree refitted %zu, with a new tree %zu\n", rounds[r], expected, refit_tests, fresh.tests());
    }
  }
  out << " ]\n}\n";
  return 0;
}
