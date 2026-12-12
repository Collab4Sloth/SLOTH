/**
 * @file test_GrainBoundaryTopology.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests for the topology of the grain boundaries (sites, VTK output, Voro++)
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
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "PreProcessing/GrainBoundaryTopology.hpp"
#include "sloth_unit.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

TEST_CASE("GrainBoundaryTopology: sites and VTK output (filled by hand)", "[PreProcessing]") {
  // One square face of side 2 in the plane z = 0, one triple line, one corner
  GrainBoundaryTopology<3> topology;
  topology.faces.push_back({{{0., 0., 0.}, {2., 0., 0.}, {2., 2., 0.}, {0., 2., 0.}}, {0, 1}});
  topology.triple_lines.push_back({{0., 0., 0.}, {0., 0., 3.}, {0, 1, 2}});
  topology.corners.push_back({{1., 1., 1.}, {0, 1, 2, 3}});

  CHECK_THAT(topology.face_measure(topology.faces[0]), WithinAbs(4., 1.e-14));
  const auto center = topology.face_center(topology.faces[0]);
  CHECK_THAT(center[0], WithinAbs(1., 1.e-14));
  CHECK_THAT(center[1], WithinAbs(1., 1.e-14));

  CHECK(topology.face_center_sites().points.size() == 1);
  const auto triangles = topology.face_sites().simplices;
  REQUIRE(triangles.size() == 2);  // fan of the square
  CHECK(triangles[0].size() == 3);
  const auto lines = topology.triple_line_center_sites().points;
  REQUIRE(lines.size() == 1);
  CHECK_THAT(lines[0][2], WithinAbs(1.5, 1.e-14));
  CHECK(topology.triple_line_sites().simplices[0].size() == 2);
  CHECK(topology.corner_sites().points.size() == 1);

  const sloth_unit::TemporaryFile vtk("topology.vtk", "");
  topology.write_vtk(vtk.path());
  std::ifstream in(vtk.path());
  std::stringstream content;
  content << in.rdbuf();
  CHECK(content.str().find("POLYGONS 1 5") != std::string::npos);
  CHECK(content.str().find("LINES 1 3") != std::string::npos);
  CHECK(content.str().find("VERTICES 1 2") != std::string::npos);
  CHECK(content.str().find("SCALARS kind int 1") != std::string::npos);

  SECTION("2D: faces are segments, no triple line") {
    GrainBoundaryTopology<2> flat;
    flat.faces.push_back({{{0., 0.}, {3., 4.}}, {0, 1}});
    CHECK_THAT(flat.face_measure(flat.faces[0]), WithinAbs(5., 1.e-14));
    CHECK(flat.face_sites().simplices[0].size() == 2);
    SLOTH_CHECK_MFEM_ERROR(flat.triple_line_sites());
  }
}

#ifdef SLOTH_USE_VORO
namespace {
/// The point is on a grain boundary of the tessellation: zero distance for its own grain
template <int DIM>
double boundary_gap(const Tessellation<DIM>& tess, const typename Box<DIM>::Point& x) {
  const int grain = tess.seeds()[static_cast<std::size_t>(tess.nearest_seed(x))].grain;
  return std::abs(tess.signed_distance(x, grain));
}
}  // namespace

TEST_CASE("compute_topology: random periodic Voronoi in 2D", "[PreProcessing]") {
  Box<2> box;
  box.length = {10., 10.};
  box.periodic = {true, true};
  const int n = 20;
  const auto tess = Tessellation<2>::random(box, n, 17, 0.5);
  const auto topology = compute_topology(tess);
  // Periodic plane, triple points only (generic seeds): E = 3 N edges, V = 2 N vertices
  CHECK(static_cast<int>(topology.faces.size()) == 3 * n);
  CHECK(static_cast<int>(topology.corners.size()) == 2 * n);
  CHECK(topology.triple_lines.empty());
  for (const auto& face : topology.faces) {
    CHECK(face.grains[0] != face.grains[1]);
    CHECK(boundary_gap(tess, topology.face_center(face)) < 1.e-8);
  }
  for (const auto& corner : topology.corners) CHECK(corner.grains.size() == 3);
}

TEST_CASE("compute_topology: Laguerre weights", "[PreProcessing]") {
  Box<2> box;
  box.length = {10., 10.};
  box.periodic = {true, true};
  auto seeds = Tessellation<2>::random(box, 15, 23, 1.5).seeds();
  PortableRandom rng(5);
  for (auto& seed : seeds) seed.weight = std::pow(rng.uniform(0., 0.3), 2);
  const Tessellation<2> tess(box, seeds);
  const auto topology = compute_topology(tess);
  // Same cells as Tessellation: the face centers are on its boundaries
  for (const auto& face : topology.faces) {
    CHECK(boundary_gap(tess, topology.face_center(face)) < 1.e-8);
  }
}

TEST_CASE("compute_topology: honeycomb prisms (test3 cell)", "[PreProcessing]") {
  // Hexagons of edge a in the periodic cell 3a x 2 sqrt(3) a x lz: 12 faces, 8 triple lines.
  // Unit edge, then the nm scale of test3 (a = 346.41, lz = 280): one cell per period in z, the
  // plane of the periodic image of a seed is the initial face of its Voro++ cell
  const auto [a, lz] = GENERATE(std::pair{1., 1.}, std::pair{346.41, 280.});
  const double s3 = std::sqrt(3.);
  Box<3> box;
  box.length = {3. * a, 2. * s3 * a, lz};
  box.periodic = {true, true, true};
  const Tessellation<3> tess(box, {{{0., 0., 0.5 * lz}, 0., 0},
                                   {{1.5 * a, 0.5 * s3 * a, 0.5 * lz}, 0., 1},
                                   {{0., s3 * a, 0.5 * lz}, 0., 2},
                                   {{1.5 * a, 1.5 * s3 * a, 0.5 * lz}, 0., 3}});
  const auto topology = compute_topology(tess);
  CHECK(topology.faces.size() == 12);
  CHECK(topology.triple_lines.size() == 8);
  CHECK(topology.corners.empty());  // the top and bottom faces are periodic images
  double area = 0.;
  for (const auto& face : topology.faces) area += topology.face_measure(face);
  CHECK_THAT(area, WithinRel(12. * a * lz, 1.e-12));
  for (const auto& line : topology.triple_lines) {
    CHECK_THAT(std::abs(line.b[2] - line.a[2]), WithinRel(lz, 1.e-12));
    CHECK(line.grains.size() == 3);
  }
}

TEST_CASE("compute_topology: random periodic Voronoi in 3D", "[PreProcessing]") {
  Box<3> box;
  box.length = {10., 10., 10.};
  box.periodic = {true, true, true};
  const int n = 30;
  const auto tess = Tessellation<3>::random(box, n, 29, 1.);
  const auto topology = compute_topology(tess);
  const auto nb_faces = static_cast<int>(topology.faces.size());
  const auto nb_lines = static_cast<int>(topology.triple_lines.size());
  const auto nb_corners = static_cast<int>(topology.corners.size());
  // Generic tessellation of the 3-torus: 4 triple lines per corner (E = 2 V) and Euler
  // V - E + F - N = 0
  CHECK(nb_lines == 2 * nb_corners);
  CHECK(nb_faces == nb_corners + n);
  for (const auto& corner : topology.corners) CHECK(corner.grains.size() == 4);
  for (const auto& face : topology.faces) {
    CHECK(boundary_gap(tess, topology.face_center(face)) < 1.e-8);
  }

  SECTION("bubbles drawn on the faces and on the triple lines lie on the boundaries") {
    BubblePlacement<3> on_faces;
    on_faces.sites = topology.face_sites();
    on_faces.count = 20;
    on_faces.radius = RadiusLaw::constant(0.3);
    BubblePlacement<3> on_lines;
    on_lines.sites = topology.triple_line_sites();
    on_lines.count = 10;
    on_lines.radius = RadiusLaw::constant(0.3);
    on_lines.phase = 1;
    PlacementOptions<3> options;
    options.rng_seed = 3;
    const auto bubbles = Bubbles<3>::place(box, {on_faces, on_lines}, options);
    REQUIRE(bubbles.bubbles().size() == 30);
    for (const auto& b : bubbles.bubbles()) CHECK(boundary_gap(tess, b.center) < 1.e-8);
  }
  SECTION("VTK output") {
    const sloth_unit::TemporaryFile vtk("topology3d.vtk", "");
    topology.write_vtk(vtk.path());
    std::ifstream in(vtk.path());
    CHECK(in.good());
  }
}

TEST_CASE("compute_topology: non-periodic box", "[PreProcessing]") {
  Box<2> box;
  box.length = {10., 10.};
  box.periodic = {false, false};
  const auto tess = Tessellation<2>::random(box, 12, 41, 1.);
  const auto topology = compute_topology(tess);
  CHECK(!topology.faces.empty());
  for (const auto& face : topology.faces) {
    CHECK(boundary_gap(tess, topology.face_center(face)) < 1.e-8);
  }
  // Seeds outside the box in a non-periodic direction
  const Tessellation<2> outside(box, {{{5., 5.}, 0., 0}, {{12., 5.}, 0., 1}});
  SLOTH_CHECK_MFEM_ERROR(compute_topology(outside));
}
#endif
