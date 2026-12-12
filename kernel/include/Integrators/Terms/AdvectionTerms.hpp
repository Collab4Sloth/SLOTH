/**
 * @file AdvectionTerms.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Terms of the advection integrators at an integration point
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

#include <cstddef>
#include <vector>

#include "Integrators/PointTerms.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/// Advection coupling: residual row 'row', advected variable 'var', velocity of block 'vel'
struct AdvectionCoupling {
  int row;
  int var;
  int vel;
};

/**
 * @brief Advection in conservative form (all the blocks in one pass), for each coupling:
 *   R_row(psi) = - integral of u_adv v . grad(psi),  u_adv = theta u_var + (1 - theta) u_var_old.
 * Interpolated fields: u_b (field b), then u_old_b (field nb + b).
 */
struct AdvectionFluxTerm {
  const std::vector<AdvectionCoupling>& couplings;  ///< advection couplings
  const std::vector<mfem::DenseMatrix>& velocity;   ///< velocity of block b: v_d(q) = (d, q)
  int nb;                                           ///< number of blocks
  double theta;                                     ///< weight of the theta-scheme

  /// Velocity of block b at the point
  Vector3 v(const QuadraturePoint& p, const int b) const {
    const mfem::DenseMatrix& vb = velocity[static_cast<std::size_t>(b)];
    Vector3 vq;
    for (int d = 0; d < p.dim; ++d) vq[d] = vb(d, p.q);
    return vq;
  }

  void residual(const QuadraturePoint& p, const int b, WeakForm& R) const {
    for (const auto& c : couplings) {
      if (c.row != b) continue;
      const double u_adv = theta * p.value(c.var) + (1. - theta) * p.value(nb + c.var);
      R.grad_psi -= u_adv * v(p, c.vel);
    }
  }

  /// Block (row, var): dR = - integral of theta du v . grad(psi)
  bool jacobian(const QuadraturePoint& p, const int b, const int j, WeakFormDerivative& dR) const {
    bool nonzero = false;
    for (const auto& c : couplings) {
      if (c.row != b || c.var != j) continue;
      dR.grad_psi.du -= theta * v(p, c.vel);
      nonzero = true;
    }
    return nonzero;
  }
};

/**
 * @brief Advection through a boundary:
 *   R_row(psi) = integral of (v.n) u_adv psi,
 * outflow (v.n > 0): u_adv = theta u_var + (1 - theta) u_var_old, inflow (v.n < 0): u_adv
 * imposed, wall (v.n = 0): nothing. (v.n) is given divided by |J|, the weight of the point being
 * ip.weight |J|. Interpolated fields: u_b (field b).
 */
struct AdvectionBoundaryTerm {
  int row;             ///< residual row
  int var;             ///< advected variable
  double theta;        ///< weight of the theta-scheme
  PointValues vn;      ///< (v.n) / |J| at the points
  PointValues u_old;   ///< u_var_old at the points
  PointValues inflow;  ///< imposed value at the points (residual)

  void residual(const QuadraturePoint& p, const int b, WeakForm& R) const {
    if (b != row || vn(p) == 0.0) return;
    const double u_adv =
        vn(p) < 0.0 ? inflow(p) : theta * p.value(var) + (1. - theta) * u_old(p);
    R.psi = vn(p) * u_adv;
  }

  /// Block (row, var), outflow: dR = integral of theta (v.n) du psi (wall or inflow: no
  /// dependence on the unknowns)
  bool jacobian(const QuadraturePoint& p, const int b, const int j, WeakFormDerivative& dR) const {
    if (b != row || j != var || vn(p) <= 0.0) return false;
    dR.psi.du = theta * vn(p);
    return true;
  }
};
