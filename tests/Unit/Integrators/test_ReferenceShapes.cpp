/**
 * @file test_ReferenceShapes.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests for ReferenceShapes
 * @version 0.1
 * @date 2026-12-26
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
#include <vector>

#include "Coefficients/FieldsAtPoints.hpp"
#include "Integrators/ElementGeometry.hpp"
#include "Integrators/ReferenceShapes.hpp"
#include "mfem.hpp"

using Catch::Matchers::WithinAbs;

namespace {
/// @brief Tables of the H1 element of order p on geom = values computed by the finite element
void check_reference_shapes(const mfem::Geometry::Type geom, const int dim, const int order,
                            const bool with_derivatives) {
  const mfem::H1_FECollection fec(order, dim);
  const mfem::FiniteElement& fe = *fec.FiniteElementForGeometry(geom);
  const mfem::IntegrationRule& ir = mfem::IntRules.Get(geom, 2 * order + 1);
  const ReferenceShapes tables(fe, ir, with_derivatives);

  mfem::Vector shape(fe.GetDof());
  mfem::DenseMatrix dshape(fe.GetDof(), fe.GetDim());
  for (int q = 0; q < ir.GetNPoints(); ++q) {
    CAPTURE(q);
    fe.CalcShape(ir.IntPoint(q), shape);
    for (int a = 0; a < fe.GetDof(); ++a) CHECK(tables.shape(q)[a] == shape(a));
    if (!with_derivatives) continue;
    fe.CalcDShape(ir.IntPoint(q), dshape);
    for (int a = 0; a < fe.GetDof(); ++a) {
      for (int d = 0; d < fe.GetDim(); ++d) CHECK(tables.dshape(q)(a, d) == dshape(a, d));
    }
  }

  const mfem::IntegrationRule& other_rule = mfem::IntRules.Get(geom, 2 * order + 3);
  CHECK(tables.is_for(fe, ir, with_derivatives));
  CHECK(tables.is_for(fe, ir, false));
  if (!with_derivatives) CHECK(!tables.is_for(fe, ir, true));
  if (&other_rule != &ir) CHECK(!tables.is_for(fe, other_rule, false));
}
}  // namespace

TEST_CASE("ReferenceShapes: values and derivatives of the finite element", "[Integrators]") {
  using mfem::Geometry;
  for (const int order : {1, 2}) {
    CAPTURE(order);
    check_reference_shapes(Geometry::SEGMENT, 1, order, true);
    check_reference_shapes(Geometry::TRIANGLE, 2, order, true);
    check_reference_shapes(Geometry::SQUARE, 2, order, true);
    check_reference_shapes(Geometry::TETRAHEDRON, 3, order, true);
    check_reference_shapes(Geometry::CUBE, 3, order, true);
    // Boundary of a 1D mesh: values only
    check_reference_shapes(Geometry::POINT, 1, order, false);
  }
}

TEST_CASE("ReferenceShapesTables: one table for each finite element and rule", "[Integrators]") {
  const mfem::H1_FECollection fec(1, 2);
  const mfem::FiniteElement& square = *fec.FiniteElementForGeometry(mfem::Geometry::SQUARE);
  const mfem::FiniteElement& triangle = *fec.FiniteElementForGeometry(mfem::Geometry::TRIANGLE);
  const mfem::IntegrationRule& ir_square = mfem::IntRules.Get(mfem::Geometry::SQUARE, 3);
  const mfem::IntegrationRule& ir_triangle = mfem::IntRules.Get(mfem::Geometry::TRIANGLE, 3);

  ReferenceShapesTables tables;
  const ReferenceShapes& values = tables.find(square, ir_square, false);
  CHECK(&tables.find(square, ir_square, false) == &values);
  // Derivatives not computed in the first table
  const ReferenceShapes& derivatives = tables.find(square, ir_square, true);
  CHECK(&derivatives != &values);
  CHECK(&tables.find(square, ir_square, true) == &derivatives);
  // Other finite element, the first tables stay at the same address
  CHECK(tables.find(triangle, ir_triangle, true).is_for(triangle, ir_triangle, true));
  CHECK(&tables.find(square, ir_square, false) == &values);
}

TEST_CASE("fields_at_points: values and gradients of the shape functions of the element",
          "[Integrators]") {
  // Elements which are neither rectangles nor aligned with the axes
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL, true, 1., 1.);
  mesh.Transform([](const mfem::Vector& from, mfem::Vector& to) {
    to = from;
    to(0) += 0.2 * from(1) + 0.1 * from(0) * from(1);
    to(1) += 0.15 * from(0);
  });
  const mfem::H1_FECollection fec(2, 2);
  const mfem::FiniteElement& fe = *fec.FiniteElementForGeometry(mfem::Geometry::SQUARE);
  const mfem::IntegrationRule& ir = mfem::IntRules.Get(mfem::Geometry::SQUARE, 5);
  const ReferenceShapes reference(fe, ir, true);
  const int nd = fe.GetDof();

  std::vector<mfem::Vector> dofs(2, mfem::Vector(nd));
  dofs[0].Randomize(3);
  dofs[1].Randomize(4);
  ElementGeometry geometry;
  mfem::Vector values, gradients, values_only;
  mfem::Vector shape(nd), gradient(2);
  mfem::DenseMatrix dshape(nd, 2);
  for (int e = 0; e < mesh.GetNE(); ++e) {
    CAPTURE(e);
    mfem::ElementTransformation& Tr = *mesh.GetElementTransformation(e);
    geometry.compute(Tr, ir);
    fields_at_points(reference, geometry, dofs, values, &gradients);
    fields_at_points(reference, geometry, dofs, values_only, nullptr);
    for (int q = 0; q < ir.GetNPoints(); ++q) {
      CAPTURE(q);
      Tr.SetIntPoint(&ir.IntPoint(q));
      fe.CalcPhysShape(Tr, shape);
      fe.CalcPhysDShape(Tr, dshape);
      for (int f = 0; f < 2; ++f) {
        CAPTURE(f);
        const mfem::Vector& u = dofs[static_cast<std::size_t>(f)];
        CHECK_THAT(values(q * 2 + f), WithinAbs(shape * u, 1.e-13));
        CHECK(values_only(q * 2 + f) == values(q * 2 + f));
        dshape.MultTranspose(u, gradient);
        for (int d = 0; d < 2; ++d) {
          CHECK_THAT(gradients((q * 2 + f) * 2 + d), WithinAbs(gradient(d), 1.e-12));
        }
      }
    }
  }
}
