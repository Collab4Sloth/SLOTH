/**
 * @file test_ElementGeometry.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests of ElementGeometry: same weights and inverses of the Jacobian as MFEM
 * @version 0.1
 * @date 2026-12-27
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
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "Integrators/ElementGeometry.hpp"
#include "mfem.hpp"

using Catch::Matchers::WithinAbs;

namespace {
/// @brief Displacement of the nodes: neither parallel elements nor elements aligned with the axes
void deform(const mfem::Vector& from, mfem::Vector& to) {
  to = from;
  const int dim = from.Size();
  to(0) += 0.1 * from(0) * from(0);
  if (dim < 2) return;
  to(0) += 0.2 * from(1) + 0.1 * from(0) * from(1);
  to(1) += 0.15 * from(0);
  if (dim < 3) return;
  to(1) += 0.1 * from(2);
  to(2) += 0.1 * from(0) * from(1);
}

/// @brief Weights and inverses of geometry = those of the transformation, at the points of ir
void check_geometry(ElementGeometry& geometry, mfem::ElementTransformation& Tr,
                    const mfem::Geometry::Type geom) {
  const mfem::IntegrationRule& ir = mfem::IntRules.Get(geom, 4);
  geometry.compute(Tr, ir);
  REQUIRE(geometry.rule() == &ir);
  REQUIRE(geometry.space_dimension() == Tr.GetSpaceDim());
  for (int q = 0; q < ir.GetNPoints(); ++q) {
    CAPTURE(q);
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    CHECK_THAT(geometry.weight(q), WithinAbs(ip.weight * Tr.Weight(), 1.e-14));
    if (geom == mfem::Geometry::POINT) continue;
    const mfem::DenseMatrix& expected = Tr.InverseJacobian();
    const mfem::DenseMatrix& inverse = geometry.inverse_jacobian(q);
    REQUIRE(inverse.Height() == expected.Height());
    REQUIRE(inverse.Width() == expected.Width());
    for (int i = 0; i < expected.Height(); ++i) {
      for (int j = 0; j < expected.Width(); ++j) {
        CHECK_THAT(inverse(i, j), WithinAbs(expected(i, j), 1.e-12));
      }
    }
  }
}

/// @brief All the elements of the mesh and of its boundary, straight then curved. The same
/// ElementGeometry is used, as in an integrator whose mesh receives nodes
void check_mesh(mfem::Mesh mesh) {
  mesh.Transform(deform);
  ElementGeometry geometry;
  for (const int order : {1, 2}) {
    CAPTURE(order);
    if (order > 1) {
      mesh.SetCurvature(order);
      mesh.Transform(deform);
    }
    for (int e = 0; e < mesh.GetNE(); ++e) {
      CAPTURE(e);
      check_geometry(geometry, *mesh.GetElementTransformation(e), mesh.GetElementGeometry(e));
    }
    for (int e = 0; e < mesh.GetNBE(); ++e) {
      CAPTURE(e);
      check_geometry(geometry, *mesh.GetBdrElementTransformation(e), mesh.GetBdrElementGeometry(e));
    }
  }
}
}  // namespace

TEST_CASE("ElementGeometry: weights and inverses of the Jacobian of MFEM", "[Integrators]") {
  using mfem::Element;
  using mfem::Mesh;
  SECTION("Segments") { check_mesh(Mesh::MakeCartesian1D(3)); }
  SECTION("Triangles") { check_mesh(Mesh::MakeCartesian2D(2, 2, Element::TRIANGLE)); }
  SECTION("Quadrilaterals") { check_mesh(Mesh::MakeCartesian2D(2, 2, Element::QUADRILATERAL)); }
  SECTION("Tetrahedra") { check_mesh(Mesh::MakeCartesian3D(2, 2, 2, Element::TETRAHEDRON)); }
  SECTION("Hexahedra") { check_mesh(Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON)); }
}
