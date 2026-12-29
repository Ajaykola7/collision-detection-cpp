// Times for the README's timing table. Run it on a quiet machine: times depend on the computer and on what else
// it is doing, unlike the counts in study.cpp.
//
//   ./build/bench results        writes results/bench.json

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "scenes.hpp"

using namespace collide;

namespace {

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// The quickest of `runs` runs of `work`, in seconds.
template <class Work>
double quickest(Work&& work, int runs = 5) {
  double best = 1e30;
  for (int run = 0; run < runs; ++run) {
    const double begin = now();
    work();
    best = std::min(best, now() - begin);
  }
  return best;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string folder = argc > 1 ? argv[1] : "results";
  std::ofstream out(folder + "/bench.json");
  if (!out) {
    std::cerr << "cannot write to " << folder << "/bench.json: does the folder exist?\n";
    return 1;
  }
  double sink = 0.0;                                   // keeps the compiler from removing the work
  {                                                    // a second of untimed work first, so the processor is up to speed
    Random random(499);
    const double until = now() + 1.0;
    while (now() < until) {
      const scenes::Case made = scenes::make(random, 3);
      sink += contact(made.a, made.b).distance;
    }
  }
  out << "{\n \"narrow_ns_per_query\": {\n";
  for (std::size_t kind = 0; kind < scenes::kinds().size(); ++kind) {
    Random random(500 + kind);
    std::vector<scenes::Case> apart, deep;
    while (apart.size() < 5000 || deep.size() < 5000) {
      const scenes::Case made = scenes::make(random, kind);
      std::vector<scenes::Case>& into = made.truth > 0.0 ? apart : deep;
      if (into.size() < 5000) into.push_back(made);
    }
    const auto time_of = [&sink](const std::vector<scenes::Case>& cases, const Settings& settings) {
      return 1e9 * quickest([&] { for (const auto& made : cases) sink += contact(made.a, made.b, settings).distance; }) / static_cast<double>(cases.size());
    };
    const auto yes_no = [&sink](const std::vector<scenes::Case>& cases) {
      return 1e9 * quickest([&] { for (const auto& made : cases) sink += overlapping(made.a, made.b) ? 1.0 : 0.0; }) / static_cast<double>(cases.size());
    };
    Settings smooth;
    smooth.margins = false;
    smooth.epa_tolerance = 1e-4;
    const double a = time_of(apart, {}), d = time_of(deep, {}), q = 0.5 * (yes_no(apart) + yes_no(deep));
    const bool round = kind < 2;
    const double sa = round ? time_of(apart, smooth) : 0.0, sd = round ? time_of(deep, smooth) : 0.0;
    char text[256];
    std::snprintf(text, sizeof text, "  \"%s\": {\"apart\": %.1f, \"overlapping\": %.1f, \"yes_or_no\": %.1f, \"smooth_apart\": %.1f, \"smooth_overlapping\": %.1f}",
                  scenes::kinds()[kind].c_str(), a, d, q, sa, sd);
    out << text << (kind + 1 < scenes::kinds().size() ? ",\n" : "\n");
    std::printf("%-16s apart %7.1f ns, overlapping %8.1f ns, yes-or-no %7.1f ns", scenes::kinds()[kind].c_str(), a, d, q);
    if (round) std::printf(" | as smooth shapes: apart %7.1f ns, overlapping %9.1f ns", sa, sd);
    std::printf("\n");
  }
  out << " },\n \"warm_ns_per_query\": [\n";
  const double steps[3] = {0.1, 1.0, 5.0};
  for (int s = 0; s < 3; ++s) {
    Random random(600);
    scenes::Orbit orbit(random, scenes::lump(random, 60), scenes::lump(random, 60));
    std::vector<Body> poses;
    for (int k = 0; k < 5000; ++k) {
      orbit.move_to(steps[s] * k);
      poses.push_back(orbit.b);
    }
    const double cold = 1e9 * quickest([&] { for (const Body& b : poses) sink += contact(orbit.a, b).distance; }) / 5000.0;
    const double warm = 1e9 * quickest([&] {
      Cache cache;
      for (const Body& b : poses) {
        const Contact found = contact(orbit.a, b, {}, nullptr, &cache);
        cache = found.cache;
        sink += found.distance;
      }
    }) / 5000.0;
    char text[160];
    std::snprintf(text, sizeof text, "  {\"pair\": \"lump-lump\", \"step_deg\": %.1f, \"cold\": %.1f, \"simplex\": %.1f}", steps[s], cold, warm);
    out << text << (s < 2 ? ",\n" : "\n");
    std::printf("lump-lump step %.1f deg: cold %.1f ns, from the last simplex %.1f ns\n", steps[s], cold, warm);
  }
  out << " ],\n \"broad_microseconds\": [\n";
  const int sizes[6] = {100, 300, 1000, 3000, 10000, 30000};
  for (int scene = 0; scene < 2; ++scene) {
    for (int n = 0; n < 6; ++n) {
      Random random(300 + static_cast<std::uint64_t>(scene));
      const std::vector<Aabb> boxes = scenes::boxes(random, sizes[n], scene == 1);
      const double brute = 1e6 * quickest([&] { sink += static_cast<double>(pairs_brute_force(boxes).size()); }, sizes[n] >= 10000 ? 1 : 5);
      const double sweep = 1e6 * quickest([&] { sink += static_cast<double>(pairs_sweep(boxes).size()); });
      const double build = 1e6 * quickest([&] { sink += static_cast<double>(Tree(boxes).size()); });
      Tree tree(boxes);
      const double query = 1e6 * quickest([&] { sink += static_cast<double>(tree.pairs().size()); });
      const double refit = 1e6 * quickest([&] { tree.refit(boxes); });
      char text[256];
      std::snprintf(text, sizeof text, "  {\"scene\": \"%s\", \"boxes\": %d, \"brute\": %.1f, \"sweep\": %.1f, \"tree_build\": %.1f, \"tree_pairs\": %.1f, \"tree_refit\": %.1f}",
                    scene == 0 ? "scattered" : "slab", sizes[n], brute, sweep, build, query, refit);
      out << text << (scene == 1 && n == 5 ? "\n" : ",\n");
      std::printf("broad %-9s %6d boxes: brute %10.1f us, sweep %10.1f us, tree build %8.1f + pairs %8.1f us (refit %7.1f)\n", scene == 0 ? "scattered" : "slab", sizes[n],
                  brute, sweep, build, query, refit);
    }
  }
  out << " ]\n}\n";
  std::fprintf(stderr, "(checksum %.3f)\n", sink);
  return 0;
}
