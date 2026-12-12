/**
 * @file TimeTerms.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Terms of the time-derivative integrators at an integration point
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
 * @brief Time derivative of block blk, the unknown being du/dt:
 *   R(psi) = integral of A(u) B(u) du/dt psi,
 * A and B evaluated at the end of the step u = u_old + dt du/dt (d/d(du/dt) = dt d/du). A may be
 * a variational coefficient A(u, grad u) (relaxation time tau): values and derivatives in tau,
 * dtau_du, dtau_dgrad. Interpolated field: du/dt.
 */
struct TimeDerivativeTerm {
  static constexpr int dudt = 0;  ///< interpolated field

  PointCoefficient A;  ///< coefficient A(u) (not variational)
  PointCoefficient B;  ///< coefficient B(u)
  int blk;             ///< block of du/dt
  double dt;           ///< time step
  // Variational A (nullptr otherwise): A at point q, dA/du_j [q nb + j],
  // dA/d(grad u_j) [(q nb + j) dim + d] (derivatives: nullptr if not computed)
  const double* tau = nullptr;
  const double* dtau_du = nullptr;
  const double* dtau_dgrad = nullptr;
  int tau_nb = 0;   ///< number of variables of the variational A (the first blocks)
  int tau_dim = 0;  ///< dimension of the gradients of the variational A

  /// A at the point
  double A_at(const QuadraturePoint& p) const { return tau != nullptr ? tau[p.q] : A(p); }
  /// dA/du_j at the point (variational A: see the terms of dtau_du, dtau_dgrad)
  double dA(const QuadraturePoint& p, const int j) const {
    return tau != nullptr ? 0. : A.du(p, j);
  }

  void residual(const QuadraturePoint& p, WeakForm& R) const {
    R.psi = A_at(p) * B(p) * p.value(dudt);
  }

  /// dR = integral of (A B [j = blk] + dt d(A B)/du_j du/dt) du psi
  ///      (+ variational A: dt B du/dt (dA/du_j du + dA/d(grad u_j) . grad(du)) psi)
  bool jacobian(const QuadraturePoint& p, const int j, WeakFormDerivative& dR) const {
    const double dudt_q = p.value(dudt);
    bool nonzero = false;
    if (j == blk) {
      dR.psi.du = A_at(p) * B(p);
      nonzero = true;
    }
    const double factor = B(p) * dt * dudt_q;
    if (dtau_du != nullptr && factor != 0.0 && j < tau_nb) {
      dR.psi.du += factor * dtau_du[p.q * tau_nb + j];
      for (int d = 0; d < tau_dim; ++d) {
        dR.psi.grad_du[d] += factor * dtau_dgrad[(p.q * tau_nb + j) * tau_dim + d];
      }
      nonzero = true;
    }
    const double d = (dA(p, j) * B(p) + A_at(p) * B.du(p, j)) * dt * dudt_q;
    if (d != 0.0) {
      dR.psi.du += d;
      nonzero = true;
    }
    return nonzero;
  }
};

/**
 * @brief Split Cahn-Hilliard, time derivative of c_i in the equation written on the block mu_i,
 * the unknown of block c_i being dc_i/dt:
 *   R(psi) = integral of A(u) dc_i/dt psi,
 * A evaluated at the end of the step. Interpolated field: dc_i/dt.
 */
struct SplitTimeDerivativeTerm {
  static constexpr int dcdt = 0;  ///< interpolated field

  PointCoefficient A;  ///< coefficient A(u)
  int c_block;         ///< block of dc_i/dt
  double dt;           ///< time step

  void residual(const QuadraturePoint& p, WeakForm& R) const { R.psi = A(p) * p.value(dcdt); }

  /// dR = integral of (A [j = c_block] + dt dA/du_j dc_i/dt) du psi
  bool jacobian(const QuadraturePoint& p, const int j, WeakFormDerivative& dR) const {
    bool nonzero = false;
    if (j == c_block) {
      dR.psi.du = A(p);
      nonzero = true;
    }
    const double d = A.du(p, j) * dt * p.value(dcdt);
    if (d != 0.0) {
      dR.psi.du += d;
      nonzero = true;
    }
    return nonzero;
  }
};
