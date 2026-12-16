/**
 * @file ElasticityTerms.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Terms of the elasticity integrators at an integration point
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

#include "Integrators/PointTerms.hpp"

/**
 * @brief Linear elasticity, one block per displacement component u_i (all the blocks in one
 * pass):
 *   R_i(psi) = integral of sigma_i . grad(psi),
 *   sigma = lambda div(u) I + mu (grad(u) + grad(u)^T),  sigma_i its row i.
 * Interpolated fields: the displacement components u_c (field c).
 */
struct LinearElasticityTerm {
  PointValues lambda;  ///< first Lame parameter at the points
  PointValues mu;      ///< shear modulus at the points

  /// div(u)
  static double divergence(const QuadraturePoint& p) {
    double div = 0.;
    for (int c = 0; c < p.dim; ++c) div += p.grad(c)[c];
    return div;
  }
  /// d_i u = (d_i u_0, d_i u_1, ...)
  static Vector3 derivative(const QuadraturePoint& p, const int i) {
    Vector3 d;
    for (int c = 0; c < p.dim; ++c) d[c] = p.grad(c)[i];
    return d;
  }

  void residual(const QuadraturePoint& p, const int i, WeakForm& R) const {
    R.grad_psi = mu(p) * (p.grad(i) + derivative(p, i));
    R.grad_psi[i] += lambda(p) * divergence(p);
  }

  /// Block (i, k): d sigma_i / d(grad u_k) = mu (delta_ik I + e_k e_i^T) + lambda e_i e_k^T
  bool jacobian(const QuadraturePoint& p, const int i, const int k, WeakFormDerivative& dR) const {
    dR.grad_psi.grad_du = mu(p) * unit_matrix(k, i) + lambda(p) * unit_matrix(i, k);
    if (i == k) dR.grad_psi.grad_du += mu(p) * identity();
    return true;
  }
};
