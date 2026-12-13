/**
 * @file test_Microstructure.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests for the microstructure generator (PortableRandom, Box, Tessellation)
 * @version 0.1
 * @date 2026-12-12
 *
 * Copyright CEA (C) 2026
 *
 * This file is part of SLOTH.
 *
 * SLOTH is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * SLOTH is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <functional>
#include <limits>
#include <vector>

#include "PreProcessing/Microstructure.hpp"
#include "sloth_unit.hpp"

using Catch::Matchers::WithinAbs;

namespace {
/// Square box [0, l]^2, periodic or not
Box<2> square(const double l, const bool periodic) {
  Box<2> box;
  box.length = {l, l};
  box.periodic = {periodic, periodic};
  return box;
}

/// Signed distance of test2 (Studies/fissiongas): Voronoi, one seed per grain, periodic square
double test2_distance(const std::vector<Seed<2>>& seeds, const double l, const double x,
                      const double y, const int grain) {
  const auto& s = seeds[static_cast<std::size_t>(grain)].position;
  const double dx = std::remainder(x - s[0], l);
  const double dy = std::remainder(y - s[1], l);
  double distance = std::numeric_limits<double>::max();
  for (std::size_t i = 0; i < seeds.size(); ++i) {
    if (static_cast<int>(i) == grain) continue;
    for (int ix = -1; ix <= 1; ++ix) {
      for (int iy = -1; iy <= 1; ++iy) {
        const double sx = seeds[i].position[0] - s[0] + ix * l;
        const double sy = seeds[i].position[1] - s[1] + iy * l;
        const double length = std::hypot(sx, sy);
        distance = std::min(distance, 0.5 * length - (dx * sx + dy * sy) / length);
      }
    }
  }
  return distance;
}
}  // namespace

TEST_CASE("PortableRandom: values of the reference Mersenne Twister", "[PreProcessing]") {
  // numpy.random.RandomState(42).random_sample(2) (genrand_res53 of the reference implementation)
  PortableRandom rng(42);
  CHECK(rng.uniform() == 0.3745401188473625);
  CHECK(rng.uniform() == 0.9507143064099162);
  PortableRandom other(2026);
  CHECK(other.uniform() == 0.21934563492692294);
}

TEST_CASE("Box: minimum image and wrapping", "[PreProcessing]") {
  Box<2> box;
  box.origin = {-1., 0.};
  box.length = {4., 2.};
  box.periodic = {true, false};
  const auto d = box.difference({2.5, 1.5}, {-0.5, 0.});
  CHECK_THAT(d[0], WithinAbs(-1., 1.e-15));  // 3 -> 3 - 4
  CHECK_THAT(d[1], WithinAbs(1.5, 1.e-15));  // not periodic: unchanged
  const auto w = box.wrap({3.5, 5.});
  CHECK_THAT(w[0], WithinAbs(-0.5, 1.e-15));
  CHECK_THAT(w[1], WithinAbs(5., 1.e-15));  // not periodic: unchanged
}

TEST_CASE("Tessellation: Voronoi on a square lattice", "[PreProcessing]") {
  // Four cells of size 1 in the periodic box [0, 2]^2
  const std::vector<Seed<2>> seeds{
      {{0.5, 0.5}, 0., 0}, {{1.5, 0.5}, 0., 1}, {{0.5, 1.5}, 0., 2}, {{1.5, 1.5}, 0., 3}};
  const Tessellation<2> tess(square(2., true), seeds);
  CHECK(tess.nb_grains() == 4);
  CHECK(tess.nearest_seed({0.6, 0.5}) == 0);
  CHECK_THAT(tess.signed_distance({0.6, 0.5}, 0), WithinAbs(0.4, 1.e-14));
  CHECK_THAT(tess.signed_distance({0.6, 0.5}, 1), WithinAbs(-0.4, 1.e-14));
  // Across the periodic boundary x = 0 (image of the seed 1 at x = -0.5)
  CHECK_THAT(tess.signed_distance({0.1, 0.5}, 0), WithinAbs(0.1, 1.e-14));
  CHECK_THAT(tess.signed_distance({1.9, 0.5}, 0), WithinAbs(-0.1, 1.e-14));

  SECTION("periodicity") {
    for (const auto& x : std::vector<std::array<double, 2>>{{0.3, 0.7}, {1.2, 1.9}}) {
      for (int g = 0; g < 4; ++g) {
        const double d = tess.signed_distance(x, g);
        CHECK_THAT(tess.signed_distance({x[0] + 2., x[1]}, g), WithinAbs(d, 1.e-13));
        CHECK_THAT(tess.signed_distance({x[0], x[1] - 2.}, g), WithinAbs(d, 1.e-13));
      }
    }
  }
  SECTION("mfem::Vector") {
    mfem::Vector x(2);
    x[0] = 0.6;
    x[1] = 0.5;
    CHECK_THAT(tess.signed_distance(x, 0), WithinAbs(0.4, 1.e-14));
  }
}

TEST_CASE("Tessellation: same distance as test2 (periodic Voronoi)", "[PreProcessing]") {
  const double l = 20000.;
  const auto tess = Tessellation<2>::random(square(l, true), 5, 2019);
  PortableRandom rng(7);
  for (int n = 0; n < 50; ++n) {
    const double x = l * rng.uniform();
    const double y = l * rng.uniform();
    for (int g = 0; g < tess.nb_grains(); ++g) {
      CHECK_THAT(tess.signed_distance({x, y}, g),
                 WithinAbs(test2_distance(tess.seeds(), l, x, y, g), 1.e-9 * l));
    }
    // Positive only in the cell containing the point
    const int owner = tess.seeds()[static_cast<std::size_t>(tess.nearest_seed({x, y}))].grain;
    for (int g = 0; g < tess.nb_grains(); ++g) {
      CHECK((tess.signed_distance({x, y}, g) > 0.) == (g == owner));
    }
  }
}

TEST_CASE("Tessellation: Laguerre weights and grains of several seeds", "[PreProcessing]") {
  Box<2> box;
  box.length = {4., 2.};
  box.periodic = {false, false};

  SECTION("Laguerre: the plane moves towards the seed of smaller weight") {
    // |x - 1|^2 - 1 = |x - 3|^2: x = 2.25
    const Tessellation<2> tess(box, {{{1., 1.}, 1., 0}, {{3., 1.}, 0., 1}});
    CHECK_THAT(tess.signed_distance({1.5, 1.}, 0), WithinAbs(0.75, 1.e-14));
    CHECK_THAT(tess.signed_distance({1.5, 1.}, 1), WithinAbs(-0.75, 1.e-14));
    CHECK(tess.nearest_seed({2.1, 1.}) == 0);  // Voronoi: seed 1
  }
  SECTION("one grain: no boundary") {
    const Tessellation<2> tess(box, {{{1., 1.}, 0., 0}});
    CHECK(tess.signed_distance({2., 1.}, 0) == std::numeric_limits<double>::infinity());
  }
  SECTION("grain of two seeds (alternate stripes, periodic in x)") {
    box.periodic = {true, false};
    const Tessellation<2> tess(
        box, {{{0.5, 1.}, 0., 0}, {{1.5, 1.}, 0., 1}, {{2.5, 1.}, 0., 0}, {{3.5, 1.}, 0., 1}});
    CHECK(tess.nb_grains() == 2);
    CHECK_THAT(tess.signed_distance({2.6, 1.}, 0), WithinAbs(0.4, 1.e-14));
    CHECK_THAT(tess.signed_distance({0.1, 1.}, 0), WithinAbs(0.1, 1.e-14));
    CHECK_THAT(tess.signed_distance({3.9, 1.}, 0), WithinAbs(-0.1, 1.e-14));
  }
  SECTION("grains numbered without gap") {
    SLOTH_CHECK_MFEM_ERROR(Tessellation<2>(box, {{{1., 1.}, 0., 0}, {{3., 1.}, 0., 2}}));
  }
}

TEST_CASE("Tessellation: 3D cubic lattice", "[PreProcessing]") {
  Box<3> box;
  box.length = {2., 2., 2.};
  box.periodic = {true, true, true};
  std::vector<Seed<3>> seeds;
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      for (int k = 0; k < 2; ++k) {
        seeds.push_back({{0.5 + i, 0.5 + j, 0.5 + k}, 0., static_cast<int>(seeds.size())});
      }
    }
  }
  const Tessellation<3> tess(box, seeds);
  CHECK_THAT(tess.signed_distance({0.6, 0.5, 0.5}, 0), WithinAbs(0.4, 1.e-14));
  CHECK_THAT(tess.signed_distance({0.5, 0.5, 0.05}, 0), WithinAbs(0.05, 1.e-14));
  CHECK_THAT(tess.signed_distance({0.5, 0.5, 1.95}, 0), WithinAbs(-0.05, 1.e-14));
}

TEST_CASE("Tessellation: random seeds", "[PreProcessing]") {
  const auto box = square(10., true);
  const auto tess = Tessellation<2>::random(box, 20, 3, 1.);
  REQUIRE(tess.seeds().size() == 20);
  CHECK(tess.nb_grains() == 20);
  for (std::size_t i = 0; i < tess.seeds().size(); ++i) {
    const auto& p = tess.seeds()[i].position;
    CHECK((p[0] >= 0. && p[0] < 10. && p[1] >= 0. && p[1] < 10.));
    for (std::size_t j = 0; j < i; ++j) {
      const auto d = box.difference(p, tess.seeds()[j].position);
      CHECK(std::hypot(d[0], d[1]) >= 1.);
    }
  }
  // Same seeds for the same random seed
  const auto again = Tessellation<2>::random(box, 20, 3, 1.);
  CHECK(again.seeds()[7].position == tess.seeds()[7].position);
  // Impossible packing
  SLOTH_CHECK_MFEM_ERROR(Tessellation<2>::random(box, 200, 3, 2.));
}

TEST_CASE("Tessellation: seed files", "[PreProcessing]") {
  Box<2> box;
  box.length = {4., 2.};
  box.periodic = {false, false};

  SECTION("text file, without and with radii") {
    const sloth_unit::TemporaryFile plain("seeds.txt", "# x y\n\n1 1 7\n3 1 7\n");
    const auto voronoi = Tessellation<2>::from_file(plain.path(), box);
    CHECK(voronoi.nb_grains() == 2);
    CHECK_THAT(voronoi.signed_distance({1.5, 1.}, 0), WithinAbs(0.5, 1.e-14));  // plane x = 2

    const sloth_unit::TemporaryFile radii("seeds_r.txt", "1 1 1\n3 1 0\n");
    const auto laguerre = Tessellation<2>::from_file(radii.path(), box, true);
    CHECK_THAT(laguerre.signed_distance({1.5, 1.}, 0), WithinAbs(0.75, 1.e-14));  // x = 2.25
  }
  SECTION("external CSV file") {
    const sloth_unit::TemporaryFile csv("spheres.csv",
                                        "4 , 2\n1 , 1 , 0 , 1 , 0\n3 , 1 , 0 , 0 , 1\n");
    const auto tess = Tessellation<2>::from_external_csv(csv.path(), box);
    CHECK(tess.nb_grains() == 2);
    CHECK_THAT(tess.signed_distance({1.5, 1.}, 0), WithinAbs(0.75, 1.e-14));

    const sloth_unit::TemporaryFile other_box("spheres_box.csv", "5 , 2\n1 , 1 , 0 , 1 , 0\n");
    SLOTH_CHECK_MFEM_ERROR(Tessellation<2>::from_external_csv(other_box.path(), box));
  }
  SECTION("unreadable line") {
    const sloth_unit::TemporaryFile bad("bad.txt", "1 1\n3\n");
    SLOTH_CHECK_MFEM_ERROR(Tessellation<2>::from_file(bad.path(), box));
  }
  SECTION("write then read") {
    const Tessellation<2> tess(box, {{{1.25, 0.5}, 0.09, 0}, {{3., 1.5}, 0., 1}});
    const sloth_unit::TemporaryFile out("written.txt", "");
    tess.write(out.path());
    const auto read = Tessellation<2>::from_file(out.path(), box, true);
    REQUIRE(read.seeds().size() == 2);
    CHECK_THAT(read.seeds()[0].position[0], WithinAbs(1.25, 1.e-15));
    CHECK_THAT(read.seeds()[0].weight, WithinAbs(0.09, 1.e-15));
  }
}

TEST_CASE("RadiusLaw: constant, uniform and lognormal radii", "[PreProcessing]") {
  PortableRandom rng(11);
  CHECK(RadiusLaw::constant(2.).draw(rng) == 2.);

  const auto uniform = RadiusLaw::uniform(1., 3.);
  const auto lognormal = RadiusLaw::lognormal(2., 0.5);
  const int n = 20000;
  double sum_u = 0., sum = 0., sum2 = 0.;
  for (int i = 0; i < n; ++i) {
    const double r = uniform.draw(rng);
    CHECK((r >= 1. && r < 3.));
    sum_u += r;
    const double s = lognormal.draw(rng);
    CHECK(s > 0.);
    sum += s;
    sum2 += s * s;
  }
  CHECK_THAT(sum_u / n, WithinAbs(2., 0.02));
  const double mean = sum / n;
  CHECK_THAT(mean, WithinAbs(2., 0.02));
  CHECK_THAT(std::sqrt(sum2 / n - mean * mean), WithinAbs(0.5, 0.02));

  SLOTH_CHECK_MFEM_ERROR(RadiusLaw::uniform(2., 1.));
}

TEST_CASE("Bubbles: signed distance", "[PreProcessing]") {
  const Bubbles<2> bubbles(square(10., true), {{{0.5, 5.}, 1.}, {{6., 5.}, 2.}});
  CHECK_THAT(bubbles.signed_distance({0.5, 5.}), WithinAbs(-1., 1.e-14));
  CHECK_THAT(bubbles.signed_distance({3., 5.}), WithinAbs(1., 1.e-14));
  // Across the periodic boundary: (9.5, 5) is 1 from the center (0.5, 5)
  CHECK_THAT(bubbles.signed_distance({9.5, 5.}), WithinAbs(0., 1.e-14));
  const Bubbles<2> none(square(10., true), {});
  CHECK(none.signed_distance({1., 1.}) == std::numeric_limits<double>::infinity());
  SLOTH_CHECK_MFEM_ERROR(Bubbles<2>(square(10., true), {{{1., 1.}, 0.}}));
}

TEST_CASE("Bubbles: placement on sites", "[PreProcessing]") {
  const auto box = square(10., true);
  const auto no_overlap = [&box](const Bubbles<2>& b, const double gap) {
    const auto& v = b.bubbles();
    for (std::size_t i = 0; i < v.size(); ++i) {
      for (std::size_t j = 0; j < i; ++j) {
        const auto d = box.difference(v[i].center, v[j].center);
        if (std::hypot(d[0], d[1]) < v[i].radius + v[j].radius + gap - 1.e-12) return false;
      }
    }
    return true;
  };

  SECTION("discrete sites: drawn without replacement") {
    BubblePlacement<2> placement;
    placement.sites.points = {{1., 1.}, {5., 1.}, {1., 5.}, {5., 5.}};
    placement.count = 3;
    placement.radius = RadiusLaw::constant(1.);
    PlacementOptions<2> options;
    options.rng_seed = 5;
    const auto bubbles = Bubbles<2>::place(box, {placement}, options);
    REQUIRE(bubbles.bubbles().size() == 3);
    for (const auto& b : bubbles.bubbles()) {
      CHECK(std::ranges::find(placement.sites.points, b.center) != placement.sites.points.end());
    }
    CHECK(no_overlap(bubbles, 0.));
    // Same bubbles for the same seed
    const auto again = Bubbles<2>::place(box, {placement}, options);
    CHECK(again.bubbles()[1].center == bubbles.bubbles()[1].center);
    // More bubbles than sites
    placement.count = 5;
    SLOTH_CHECK_MFEM_ERROR(Bubbles<2>::place(box, {placement}, options));
  }
  SECTION("segments and triangles: uniform draws without overlap") {
    BubblePlacement<2> on_segments;
    on_segments.sites.simplices = {{{0., 2.}, {10., 2.}}, {{0., 8.}, {10., 8.}}};
    on_segments.count = 6;
    on_segments.radius = RadiusLaw::uniform(0.3, 0.6);
    BubblePlacement<2> in_triangle;
    in_triangle.sites.simplices = {{{2., 3.}, {8., 3.}, {5., 7.}}};
    in_triangle.count = 4;
    in_triangle.radius = RadiusLaw::constant(0.3);
    PlacementOptions<2> options;
    options.gap = 0.2;
    options.rng_seed = 9;
    const auto bubbles = Bubbles<2>::place(box, {on_segments, in_triangle}, options);
    REQUIRE(bubbles.bubbles().size() == 10);
    for (std::size_t i = 0; i < 6; ++i) {
      const double y = bubbles.bubbles()[i].center[1];
      CHECK((std::abs(y - 2.) < 1.e-12 || std::abs(y - 8.) < 1.e-12));
    }
    for (std::size_t i = 6; i < 10; ++i) {
      const auto& c = bubbles.bubbles()[i].center;
      // Inside the triangle (2, 3), (8, 3), (5, 7)
      CHECK(c[1] >= 3. - 1.e-12);
      CHECK(4. * (c[0] - 2.) - 3. * (c[1] - 3.) >= -1.e-12);
      CHECK(-4. * (c[0] - 8.) - 3. * (c[1] - 3.) >= -1.e-12);
    }
    CHECK(no_overlap(bubbles, 0.2));
  }
  SECTION("mirror plane: pairs of bubbles, one bubble on the plane") {
    BubblePlacement<2> placement;
    placement.sites.points = {{2., 5.}, {5., 1.}};
    placement.count = 2;
    placement.radius = RadiusLaw::constant(0.5);
    PlacementOptions<2> options;
    options.mirror_planes = {{0, 5.}};
    const auto bubbles = Bubbles<2>::place(box, {placement}, options);
    REQUIRE(bubbles.bubbles().size() == 3);  // (2, 5) and its image (8, 5); (5, 1) on the plane
    for (const auto& b : bubbles.bubbles()) {
      const std::array<double, 2> image{10. - b.center[0], b.center[1]};
      CHECK_THAT(bubbles.signed_distance(image), WithinAbs(-0.5, 1.e-12));
    }
  }
  SECTION("walls of a non-periodic box") {
    BubblePlacement<2> placement;
    placement.sites.points = {{0.2, 5.}, {5., 5.}};
    placement.count = 1;
    placement.radius = RadiusLaw::constant(0.5);
    PlacementOptions<2> options;
    options.wall_distance = 0.5;
    const auto bubbles = Bubbles<2>::place(square(10., false), {placement}, options);
    REQUIRE(bubbles.bubbles().size() == 1);
    CHECK(bubbles.bubbles()[0].center == std::array<double, 2>{5., 5.});
  }
}

TEST_CASE("Bubbles: files", "[PreProcessing]") {
  const auto box = square(10., true);
  const Bubbles<2> bubbles(box, {{{1.25, 2.5}, 0.75}, {{7., 3.}, 1.}});
  const sloth_unit::TemporaryFile out("bubbles.txt", "");
  bubbles.write(out.path());
  const auto read = Bubbles<2>::from_file(out.path(), box);
  REQUIRE(read.bubbles().size() == 2);
  CHECK_THAT(read.bubbles()[0].radius, WithinAbs(0.75, 1.e-15));

  const sloth_unit::TemporaryFile csv("bubbles.csv", "10 , 10\n1 , 2 , 0 , 0.5 , 0\n");
  const auto external = Bubbles<2>::from_external_csv(csv.path(), box);
  REQUIRE(external.bubbles().size() == 1);
  CHECK_THAT(external.signed_distance({1., 2.}), WithinAbs(-0.5, 1.e-15));
}

TEST_CASE("Microstructure: fields of the grains and of the bubbles", "[PreProcessing]") {
  // Two vertical stripes [0, 1) and [1, 2) in the periodic box [0, 2]^2, a bubble on the boundary
  // (radius 0.5: the tanh tails are below 1e-12 at the points checked)
  const auto box = square(2., true);
  const Tessellation<2> tess(box, {{{0.5, 1.}, 0., 0}, {{1.5, 1.}, 0., 1}});
  const Bubbles<2> bubbles(box, {{{1., 1.}, 0.5}});

  SECTION("diffuse profiles") {
    const double width = 0.05;
    const Microstructure<2> micro(tess, bubbles, width);
    CHECK(micro.nb_grains() == 2);
    // Deep in grain 0, far from the bubble
    CHECK_THAT(micro.grain({0.5, 0.2}, 0), WithinAbs(1., 1.e-12));
    CHECK_THAT(micro.grain({0.5, 0.2}, 1), WithinAbs(0., 1.e-12));
    CHECK_THAT(micro.bubble({0.5, 0.2}), WithinAbs(0., 1.e-12));
    // In the bubble
    CHECK_THAT(micro.bubble({1., 1.}), WithinAbs(1., 1.e-12));
    CHECK_THAT(micro.grain({1., 1.}, 0), WithinAbs(0., 1.e-12));
    // On the grain boundary, far from the bubble: 1/2 and 1/2
    CHECK_THAT(micro.grain({1., 0.05}, 0), WithinAbs(0.5, 1.e-12));
    CHECK_THAT(micro.grain({1., 0.05}, 1), WithinAbs(0.5, 1.e-12));
    // Profile across the boundary: 1/2 (1 + tanh(2 d / width))
    CHECK_THAT(micro.grain({0.99, 0.05}, 0), WithinAbs(0.5 * (1. + std::tanh(0.4)), 1.e-12));
    // Sum of the fields: 1 with two grains (d_1 = -d_0)
    for (const auto& x : std::vector<std::array<double, 2>>{{0.3, 0.6}, {1.2, 1.5}, {1., 1.1}}) {
      CHECK_THAT(micro.grain(x, 0) + micro.grain(x, 1) + micro.bubble(x), WithinAbs(1., 1.e-12));
    }
    // Initial conditions: same values, periodic
    const auto f0 = micro.grain_function(0).getFunction();
    const auto fb = micro.bubble_function().getFunction();
    mfem::Vector x(2);
    x[0] = 0.99;
    x[1] = 0.05;
    CHECK_THAT(f0(x, 0.), WithinAbs(micro.grain({0.99, 0.05}, 0), 1.e-15));
    x[0] = 2.99;
    CHECK_THAT(f0(x, 0.), WithinAbs(micro.grain({0.99, 0.05}, 0), 1.e-12));
    x[0] = 1.;
    x[1] = 1.;
    CHECK_THAT(fb(x, 0.), WithinAbs(1., 1.e-12));
    SLOTH_CHECK_MFEM_ERROR(micro.grain_function(2));
  }
  SECTION("step profiles (width 0)") {
    const Microstructure<2> micro(tess, bubbles, 0.);
    CHECK(micro.grain({0.9, 0.2}, 0) == 1.);
    CHECK(micro.grain({1.1, 0.2}, 0) == 0.);
    CHECK(micro.grain({1., 0.2}, 0) == 0.5);
    CHECK(micro.bubble({1.1, 1.}) == 1.);
  }
  SECTION("functions outlive the microstructure") {
    std::function<double(const mfem::Vector&, double)> f;
    {
      const Microstructure<2> micro(tess, bubbles, 0.05);
      f = micro.grain_function(1).getFunction();
    }
    mfem::Vector x(2);
    x[0] = 1.5;
    x[1] = 0.2;
    CHECK_THAT(f(x, 0.), WithinAbs(1., 1.e-12));
  }
}

TEST_CASE("Bubbles: several phases", "[PreProcessing]") {
  const auto box = square(10., true);

  SECTION("signed distance restricted to a phase") {
    const Bubbles<2> bubbles(box, {{{2., 5.}, 1., 0}, {{6., 5.}, 0.5, 1}});
    CHECK(bubbles.nb_phases() == 2);
    CHECK_THAT(bubbles.signed_distance({4., 5.}), WithinAbs(1., 1.e-14));     // both phases
    CHECK_THAT(bubbles.signed_distance({4., 5.}, 0), WithinAbs(1., 1.e-14));  // phase 0
    CHECK_THAT(bubbles.signed_distance({4., 5.}, 1), WithinAbs(1.5, 1.e-14));
    SLOTH_CHECK_MFEM_ERROR(bubbles.signed_distance({4., 5.}, 2));
    // Without bubble: one phase, infinite distance
    const Bubbles<2> none(box, {});
    CHECK(none.nb_phases() == 1);
    CHECK(none.signed_distance({1., 1.}, 0) == std::numeric_limits<double>::infinity());
  }
  SECTION("placement of two phases without overlap between them") {
    BubblePlacement<2> large;
    large.sites.points = {{2., 2.}, {7., 2.}, {2., 7.}, {7., 7.}};
    large.count = 4;
    large.radius = RadiusLaw::constant(1.);
    BubblePlacement<2> small;
    small.sites.simplices = {{{0., 2.}, {10., 2.}}, {{0., 7.}, {10., 7.}}};
    small.count = 6;
    small.radius = RadiusLaw::constant(0.3);
    small.phase = 1;
    PlacementOptions<2> options;
    options.gap = 0.1;
    options.rng_seed = 4;
    const auto bubbles = Bubbles<2>::place(box, {large, small}, options);
    REQUIRE(bubbles.bubbles().size() == 10);
    CHECK(bubbles.nb_phases() == 2);
    for (std::size_t i = 0; i < 10; ++i) CHECK(bubbles.bubbles()[i].phase == (i < 4 ? 0 : 1));
    // The small bubbles avoid the large ones
    for (std::size_t i = 4; i < 10; ++i) {
      CHECK(bubbles.signed_distance(bubbles.bubbles()[i].center, 0) >= 0.3 + 0.1 - 1.e-12);
    }
  }
  SECTION("files: phase column") {
    const Bubbles<2> bubbles(box, {{{1., 1.}, 0.5, 0}, {{5., 5.}, 1., 2}});
    const sloth_unit::TemporaryFile out("bubbles_phases.txt", "");
    bubbles.write(out.path());
    const auto read = Bubbles<2>::from_file(out.path(), box);
    REQUIRE(read.bubbles().size() == 2);
    CHECK(read.bubbles()[1].phase == 2);
    CHECK(read.nb_phases() == 3);

    const sloth_unit::TemporaryFile csv("bubbles_phases.csv",
                                        "10 , 10\n1 , 2 , 0 , 0.5 , 0\n5 , 5 , 0 , 1 , 1\n");
    CHECK(Bubbles<2>::from_external_csv(csv.path(), box).nb_phases() == 2);
  }
}

TEST_CASE("Tessellation: signed distances of all the grains with a cutoff", "[PreProcessing]") {
  const auto box = square(10., true);
  const auto tess = Tessellation<2>::random(box, 20, 11, 1.);
  PortableRandom rng(4);
  for (int n = 0; n < 200; ++n) {
    const std::array<double, 2> x{rng.uniform(0., 10.), rng.uniform(0., 10.)};
    const auto distances = tess.signed_distances(x, 0.5);
    for (int g = 0; g < tess.nb_grains(); ++g) {
      const double exact = tess.signed_distance(x, g);
      const double d = distances[static_cast<std::size_t>(g)];
      if (d == -std::numeric_limits<double>::infinity()) {
        CHECK(exact < -0.5);  // skipped only beyond the cutoff
      } else {
        CHECK(d == exact);
      }
    }
    // The grain of x and its neighbours within the cutoff are evaluated
    CHECK(distances[static_cast<std::size_t>(
              tess.seeds()[static_cast<std::size_t>(tess.nearest_seed(x))].grain)] >= 0.);
  }
}

TEST_CASE("Microstructure: partition of unity at the triple junctions", "[PreProcessing]") {
  // Random periodic Voronoi (triple junctions) with bubbles on random points, two phases
  const auto box = square(10., true);
  const auto tess = Tessellation<2>::random(box, 12, 5, 1.5);
  const Bubbles<2> bubbles(box, {{{2., 2.}, 0.4, 0}, {{6., 7.}, 0.6, 1}, {{6.5, 7.}, 0.3, 0}});
  const double width = GENERATE(0.3, 0.);
  const Microstructure<2> micro(tess, bubbles, width);
  PortableRandom rng(8);
  double largest_grain_sum = 0.;
  for (int n = 0; n < 500; ++n) {
    const std::array<double, 2> x{rng.uniform(0., 10.), rng.uniform(0., 10.)};
    double sum = micro.bubble(x, 0) + micro.bubble(x, 1);
    double grains = 0.;
    for (int g = 0; g < micro.nb_grains(); ++g) {
      const double eta = micro.grain(x, g);
      CHECK((eta >= 0. && eta <= 1.));
      grains += eta;
    }
    largest_grain_sum = std::max(largest_grain_sum, grains);
    CHECK_THAT(sum + grains, WithinAbs(1., 1.e-12));
  }
  CHECK(largest_grain_sum <= 1. + 1.e-12);
  // Overlapping bubbles of different phases (centers 0.5 apart, radii 0.6 and 0.3): the bubble
  // fields sum to 1 between them, no negative matrix
  CHECK_THAT(micro.bubble({6.3, 7.}, 0) + micro.bubble({6.3, 7.}, 1), WithinAbs(1., 1.e-12));
}

TEST_CASE("Microstructure: bubble phases and mixture", "[PreProcessing]") {
  // Two vertical stripes in the periodic box [0, 2]^2, a bubble of each phase
  const auto box = square(2., true);
  const Tessellation<2> tess(box, {{{0.5, 1.}, 0., 0}, {{1.5, 1.}, 0., 1}});
  const Bubbles<2> bubbles(box, {{{0.5, 1.}, 0.3, 0}, {{1.5, 1.}, 0.3, 1}});
  const double width = 0.02;
  const Microstructure<2> micro(tess, bubbles, width);
  REQUIRE(micro.nb_bubble_phases() == 2);

  // In the bubble of the phase 1, in the grain 1
  CHECK_THAT(micro.bubble({1.5, 1.}, 1), WithinAbs(1., 1.e-12));
  CHECK_THAT(micro.bubble({1.5, 1.}, 0), WithinAbs(0., 1.e-12));
  CHECK_THAT(micro.grain({1.5, 1.}, 1), WithinAbs(0., 1.e-12));
  // Grains and bubbles sum to 1 (two grains: d_1 = -d_0)
  for (const auto& x : std::vector<std::array<double, 2>>{{0.7, 1.1}, {1.29, 0.9}, {1., 0.2}}) {
    const double sum = micro.grain(x, 0) + micro.grain(x, 1) + micro.bubble(x, 0) +
                       micro.bubble(x, 1);
    CHECK_THAT(sum, WithinAbs(1., 1.e-12));
  }

  SECTION("mixture") {
    const std::vector<double> values{10., 20.};
    CHECK_THAT(micro.mixture({1., 0.2}, 1., values), WithinAbs(1., 1.e-12));   // matrix
    CHECK_THAT(micro.mixture({0.5, 1.}, 1., values), WithinAbs(10., 1.e-12));  // phase 0
    CHECK_THAT(micro.mixture({1.5, 1.}, 1., values), WithinAbs(20., 1.e-12));  // phase 1
    // Across the bubble surface of the phase 1: 1 + (20 - 1) eta_{b,1}
    const double eta = micro.bubble({1.81, 1.}, 1);
    CHECK_THAT(micro.mixture({1.81, 1.}, 1., values), WithinAbs(1. + 19. * eta, 1.e-12));
    const auto f = micro.mixture_function(1., values).getFunction();
    mfem::Vector x(2);
    x[0] = 1.81;
    x[1] = 1.;
    CHECK_THAT(f(x, 0.), WithinAbs(micro.mixture({1.81, 1.}, 1., values), 1.e-15));
    SLOTH_CHECK_MFEM_ERROR(micro.mixture_function(1., {10.}));
  }
  SECTION("functions of the phases") {
    const auto f1 = micro.bubble_function(1).getFunction();
    mfem::Vector x(2);
    x[0] = 1.5;
    x[1] = 1.;
    CHECK_THAT(f1(x, 0.), WithinAbs(1., 1.e-12));
    SLOTH_CHECK_MFEM_ERROR(micro.bubble_function(2));
  }
}
