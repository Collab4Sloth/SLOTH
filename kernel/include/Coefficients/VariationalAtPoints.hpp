/**
 * @file VariationalAtPoints.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Derivatives of a variational free energy f(u, grad u) at the integration points of an
 * element
 * @version 0.1
 * @date 2026-12-08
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

#include <vector>

#include "Integrators/PointTerms.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/// Variational free energy f(u, grad u) at the integration points of an element (see
/// SlothNLFormIntegrator::variational_at_points), or variational coefficient F(u, grad u) (see
/// SlothNLFormIntegrator::variational_coefficient_at_points): outputs with the layout of
/// VariationalBatch (values of one point contiguous), inputs and work data
struct VariationalAtPoints {
  int nb = 0;                            ///< number of variables of f: the first nb blocks
  int dim = 0;                           ///< dimension of the gradients
  bool isotropic = false;                ///< kappa in place of the derivatives w.r.t. gradients
  bool with_second_derivatives = false;  ///< second derivatives computed (energy not explicit)
  mfem::Vector F;  ///< variational coefficient: value at point q, F[q]
  mfem::Vector df_dvar, df_dgrad, d2f_dvar2, d2f_dvar_dgrad, d2f_dgrad2;
  mfem::Vector kappa;  ///< isotropic energy: kappa_b at point q, kappa[q nb + b]
  // Inputs of the energy
  std::vector<mfem::Vector> dofs_u, dofs_u_old;
  mfem::Vector values, explicit_values, auxiliary_values;
  mfem::Vector gradients, explicit_gradients, auxiliary_gradients, coordinates;
  mfem::DenseMatrix points;
};

/**
 * @brief Adds to the residual at the point q the derivative of int f in the direction of the
 * test functions psi of the variable b of a variational free energy, multiplied by a:
 *   R.psi += a df/du_b, R.grad_psi += a df/d(grad u_b)
 * (derivatives of SlothNLFormIntegrator::variational_at_points, energy which is not isotropic).
 *
 * @param v Derivatives of the free energy at the points
 * @param q Integration point
 * @param b Variable of f (block)
 * @param a Factor (mobility, sign...)
 * @param R Weak form of the residual at the point
 */
inline void variational_residual(const VariationalAtPoints& v, const int q, const int b,
                                 const double a, WeakForm& R) {
  MFEM_ASSERT(!v.isotropic, "variational_residual: energy which is not isotropic expected");
  const int sdim = v.dim;
  const int ng = v.nb * sdim;  // components of the gradients of the variables
  const double* df_dvar = v.df_dvar.HostRead();
  const double* df_dgrad = v.df_dgrad.HostRead();
  R.psi += a * df_dvar[q * v.nb + b];
  for (int k = 0; k < sdim; ++k) R.grad_psi[k] += a * df_dgrad[q * ng + b * sdim + k];
}

/**
 * @brief Adds to the derivative at the point q of the residual of the variable b with respect to
 * the variable j the second derivatives of int f of a variational free energy, multiplied by a:
 *   dR.psi.du += a d2f/du_b du_j,
 *   dR.psi.grad_du += a d2f/du_b d(grad u_j),
 *   dR.grad_psi.du += a d2f/d(grad u_b) du_j,
 *   dR.grad_psi.grad_du += a d2f/d(grad u_b) d(grad u_j)
 * (second derivatives of SlothNLFormIntegrator::variational_at_points, energy which is not
 * isotropic nor explicit).
 *
 * @param v Derivatives of the free energy at the points
 * @param q Integration point
 * @param b Variable of f of the test functions (row block)
 * @param j Variable of f of the trial functions (column block)
 * @param a Factor (mobility, sign...)
 * @param dR Derivative of the weak form at the point
 */
inline void variational_jacobian(const VariationalAtPoints& v, const int q, const int b,
                                 const int j, const double a, WeakFormDerivative& dR) {
  MFEM_ASSERT(!v.isotropic && v.with_second_derivatives,
              "variational_jacobian: second derivatives of an energy which is not isotropic "
              "expected");
  const int nb = v.nb;
  const int sdim = v.dim;
  const int ng = nb * sdim;  // components of the gradients of the variables
  const double* d2f_dvar2 = v.d2f_dvar2.HostRead();
  const double* d2f_dvar_dgrad = v.d2f_dvar_dgrad.HostRead();
  const double* d2f_dgrad2 = v.d2f_dgrad2.HostRead();
  dR.psi.du += a * d2f_dvar2[(q * nb + b) * nb + j];
  for (int k = 0; k < sdim; ++k) {
    dR.psi.grad_du[k] += a * d2f_dvar_dgrad[(q * nb + b) * ng + j * sdim + k];
    dR.grad_psi.du[k] += a * d2f_dvar_dgrad[(q * nb + j) * ng + b * sdim + k];
    for (int l = 0; l < sdim; ++l) {
      dR.grad_psi.grad_du(k, l) += a * d2f_dgrad2[(q * ng + b * sdim + k) * ng + j * sdim + l];
    }
  }
}
