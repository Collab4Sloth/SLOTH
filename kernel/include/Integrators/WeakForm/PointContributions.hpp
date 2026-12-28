/**
 * @file PointContributions.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Contributions of an integration point to the element vectors and matrices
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

#include "Integrators/WeakForm/WeakForm.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

namespace weak_form {

/**
 * @brief Add to an element vector the contribution of one integration point:
 * elvect(i) += w (R.psi psi_i + R.grad_psi . grad(psi_i)).
 *
 * The matrix dshape is stored by columns: dshape[i + nd d].
 *
 * @remark Why not Vector::Add and DenseMatrix::AddMult_a of MFEM: they read the element vector
 * 1 + DIM times for each point and cannot be called in a device kernel. Here the vector is read
 * once.
 *
 * @tparam DIM Dimension of the gradients, 0 for a physics without gradients (only R.psi is used)
 * @param R Weak form at the point
 * @param w Weight of the point
 * @param nd Number of dofs of the element
 * @param shape Shape functions psi of the element at the point
 * @param dshape Physical gradients of psi (not read if DIM = 0)
 * @param elvect Element vector (nd values)
 */
template <int DIM>
MFEM_HOST_DEVICE inline void add_point_residual(const WeakForm& R, const double w, const int nd,
                                                const double* shape, const double* dshape,
                                                double* elvect) {
  const double w_psi = w * R.psi;
  double w_grad_psi[DIM > 0 ? DIM : 1] = {};
  for (int d = 0; d < DIM; ++d) w_grad_psi[d] = w * R.grad_psi[d];
  for (int i = 0; i < nd; ++i) {
    double value = elvect[i];
    value += shape[i] * w_psi;
    for (int d = 0; d < DIM; ++d) value += dshape[i + nd * d] * w_grad_psi[d];
    elvect[i] = value;
  }
}

/**
 * @brief Add to an element matrix the contribution of one integration point:
 * elmat(i, j) += w (psi_i dR_psi[phi_j] + grad(psi_i) . dR_grad_psi[phi_j]), with
 * dR_psi[du] = dR.psi.du du + dR.psi.grad_du . grad(du) and
 * dR_grad_psi[du] = dR.grad_psi.du du + dR.grad_psi.grad_du grad(du).
 *
 * The matrices are stored by columns: dshape[i + nd_row d], elmat[i + nd_row j].
 *
 * @remark Why not AddMult_a_VWt and AddMult_a_ABt of MFEM: they need work matrices, read the
 * element matrix 1 + DIM times for each point and are host only. Here the matrix is read once,
 * without work matrix, and the function can be called in a device kernel.
 *
 * @tparam DIM Dimension of the gradients, 0 for a physics without gradients (only dR.psi.du is
 *         used)
 * @param dR Derivative of the weak form at the point
 * @param w Weight of the point
 * @param nd_row Number of dofs of the row element
 * @param shape Shape functions psi of the row element at the point
 * @param dshape Physical gradients of psi (not read if DIM = 0)
 * @param nd_col Number of dofs of the column element
 * @param shape_col Shape functions phi of the column element at the point
 * @param dshape_col Physical gradients of phi (not read if DIM = 0)
 * @param elmat Element matrix (nd_row x nd_col)
 */
template <int DIM>
MFEM_HOST_DEVICE inline void add_point_jacobian(const WeakFormDerivative& dR, const double w,
                                                const int nd_row, const double* shape,
                                                const double* dshape, const int nd_col,
                                                const double* shape_col, const double* dshape_col,
                                                double* elmat) {
  for (int j = 0; j < nd_col; ++j) {
    // w dR_psi[phi_j]
    double dR_psi = dR.psi.du * shape_col[j];
    for (int e = 0; e < DIM; ++e) dR_psi += dR.psi.grad_du[e] * dshape_col[j + nd_col * e];
    const double w_dR_psi = w * dR_psi;

    // w dR_grad_psi[phi_j]
    double w_dR_grad_psi[DIM > 0 ? DIM : 1] = {};
    for (int d = 0; d < DIM; ++d) {
      double dR_grad_psi = dR.grad_psi.du[d] * shape_col[j];
      for (int e = 0; e < DIM; ++e) {
        dR_grad_psi += dR.grad_psi.grad_du(d, e) * dshape_col[j + nd_col * e];
      }
      w_dR_grad_psi[d] = w * dR_grad_psi;
    }

    // Column j of the element matrix
    double* column = elmat + nd_row * j;
    for (int i = 0; i < nd_row; ++i) {
      double value = column[i];
      value += shape[i] * w_dR_psi;
      for (int d = 0; d < DIM; ++d) value += dshape[i + nd_row * d] * w_dR_grad_psi[d];
      column[i] = value;
    }
  }
}

}  // namespace weak_form
