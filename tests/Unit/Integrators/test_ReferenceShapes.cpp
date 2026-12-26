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

#include "Integrators/ReferenceShapes.hpp"
#include "mfem.hpp"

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
  CHECK(tables.is_for(fe, ir));
  if (&other_rule != &ir) CHECK(!tables.is_for(fe, other_rule));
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
