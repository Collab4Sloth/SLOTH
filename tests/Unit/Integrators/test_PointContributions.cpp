/**
 * @file test_PointContributions.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests for the contributions of an integration point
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

#include "Integrators/WeakForm/PointContributions.hpp"
#include "Integrators/WeakForm/WeakForm.hpp"
#include "mfem.hpp"

using Catch::Matchers::WithinAbs;

namespace {
/// @brief Derivative of a weak form whose components are all different
WeakFormDerivative full_derivative() {
  WeakFormDerivative dR;
  dR.psi.du = 1.3;
  for (int d = 0; d < 3; ++d) {
    dR.psi.grad_du[d] = 0.4 - 0.7 * d;
    dR.grad_psi.du[d] = -0.2 + 0.5 * d;
    for (int e = 0; e < 3; ++e) dR.grad_psi.grad_du(d, e) = 1. + 0.3 * d - 0.6 * e;
  }
  return dR;
}

/// @brief add_point_residual<DIM> = definition, term by term, added to a vector which is not zero
template <int DIM>
void check_point_residual() {
  CAPTURE(DIM);
  const int nd = 5;
  const double w = 0.37;
  WeakForm R;
  R.psi = 1.3;
  for (int d = 0; d < 3; ++d) R.grad_psi[d] = -0.2 + 0.5 * d;

  mfem::Vector shape(nd), dshape(nd * 3), elvect(nd);
  shape.Randomize(1);
  dshape.Randomize(2);
  elvect.Randomize(3);
  const mfem::Vector initial(elvect);

  weak_form::add_point_residual<DIM>(R, w, nd, shape.GetData(), dshape.GetData(), elvect.GetData());

  for (int i = 0; i < nd; ++i) {
    CAPTURE(i);
    double expected = shape(i) * R.psi;
    for (int d = 0; d < DIM; ++d) expected += dshape(i + nd * d) * R.grad_psi[d];
    CHECK_THAT(elvect(i), WithinAbs(initial(i) + w * expected, 1.e-13));
  }
}

/// @brief add_point_jacobian<DIM> = definition, term by term, added to a matrix which is not zero
template <int DIM>
void check_point_jacobian() {
  CAPTURE(DIM);
  const int nd_row = 5;
  const int nd_col = 3;
  const double w = 0.37;
  const WeakFormDerivative dR = full_derivative();

  mfem::Vector shape(nd_row), shape_col(nd_col);
  mfem::Vector dshape(nd_row * 3), dshape_col(nd_col * 3), elmat(nd_row * nd_col);
  shape.Randomize(1);
  shape_col.Randomize(2);
  dshape.Randomize(3);
  dshape_col.Randomize(4);
  elmat.Randomize(5);
  const mfem::Vector initial(elmat);

  weak_form::add_point_jacobian<DIM>(dR, w, nd_row, shape.GetData(), dshape.GetData(), nd_col,
                                     shape_col.GetData(), dshape_col.GetData(), elmat.GetData());

  for (int j = 0; j < nd_col; ++j) {
    for (int i = 0; i < nd_row; ++i) {
      CAPTURE(i, j);
      double expected = shape(i) * dR.psi.du * shape_col(j);
      for (int d = 0; d < DIM; ++d) {
        expected += shape(i) * dR.psi.grad_du[d] * dshape_col(j + nd_col * d);
        expected += dshape(i + nd_row * d) * dR.grad_psi.du[d] * shape_col(j);
        for (int e = 0; e < DIM; ++e) {
          expected +=
              dshape(i + nd_row * d) * dR.grad_psi.grad_du(d, e) * dshape_col(j + nd_col * e);
        }
      }
      CHECK_THAT(elmat(i + nd_row * j), WithinAbs(initial(i + nd_row * j) + w * expected, 1.e-13));
    }
  }
}
}  // namespace

TEST_CASE("add_point_residual: contribution of a point to an element vector", "[Integrators]") {
  check_point_residual<0>();  // values only
  check_point_residual<1>();
  check_point_residual<2>();
  check_point_residual<3>();
}

TEST_CASE("add_point_jacobian: contribution of a point to an element matrix", "[Integrators]") {
  check_point_jacobian<0>();  // values only
  check_point_jacobian<1>();
  check_point_jacobian<2>();
  check_point_jacobian<3>();
}
