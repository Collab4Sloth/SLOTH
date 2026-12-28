/**
 * @file PointGeometry.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Geometry of an element at an integration point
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
#pragma once

#include <cmath>

#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]
#include "mfem/linalg/kernels.hpp"  // NOLINT [CalcInverse, not included by mfem.hpp]

/**
 * @brief Transformation of an element at one integration point: inverse of the Jacobian
 * J(s, d) = sum_a x_a(s) dphi_a/dxi_d, and its determinant.
 *
 * On a boundary (DIM = SDIM - 1), left inverse of J and measure of the surface. The formulas are
 * those of MFEM (DenseMatrix::Weight, CalcInverse). The matrices are stored by columns.
 *
 * @remark The inverse is computed by mfem::kernels, except in 1D: CalcInverse<1> is not available.
 * Reasons for not using ElementTransformation or GeometricFactors: see ElementGeometry.
 *
 * @tparam SDIM Dimension of the space
 * @tparam DIM Dimension of the element: SDIM, or SDIM - 1 on a boundary
 * @param nd Number of nodes of the element
 * @param nodes Coordinates of the nodes: [s + SDIM a]
 * @param dshape Derivatives of the shape functions of the mesh on the reference element:
 *        [a + nd d]
 * @param inverse Inverse of the Jacobian (DIM x SDIM): [d + DIM s]
 * @return Determinant of the Jacobian, measure of the surface on a boundary
 */
template <int SDIM, int DIM>
MFEM_HOST_DEVICE inline double point_geometry(const int nd, const double* nodes,
                                              const double* dshape, double* inverse) {
  static_assert(SDIM >= 1 && SDIM <= 3 && DIM >= 1 && (DIM == SDIM || DIM == SDIM - 1),
                "point_geometry: element of the domain or of its boundary");
  double J[SDIM * DIM] = {};
  for (int d = 0; d < DIM; ++d) {
    for (int a = 0; a < nd; ++a) {
      for (int s = 0; s < SDIM; ++s) J[s + SDIM * d] += nodes[s + SDIM * a] * dshape[a + nd * d];
    }
  }

  if constexpr (DIM < SDIM) {
    mfem::kernels::CalcLeftInverse<SDIM, DIM>(J, inverse);
    if constexpr (DIM == 1) {
      return std::sqrt(J[0] * J[0] + J[1] * J[1]);
    } else {
      const double E = J[0] * J[0] + J[1] * J[1] + J[2] * J[2];
      const double G = J[3] * J[3] + J[4] * J[4] + J[5] * J[5];
      const double F = J[0] * J[3] + J[1] * J[4] + J[2] * J[5];
      return std::sqrt(E * G - F * F);
    }
  } else if constexpr (DIM == 1) {
    inverse[0] = 1. / J[0];
    return J[0];
  } else {
    mfem::kernels::CalcInverse<DIM>(J, inverse);
    if constexpr (DIM == 2) {
      return J[0] * J[3] - J[1] * J[2];
    } else {
      return J[0] * (J[4] * J[8] - J[5] * J[7]) + J[3] * (J[2] * J[7] - J[1] * J[8]) +
             J[6] * (J[1] * J[5] - J[2] * J[4]);
    }
  }
}
