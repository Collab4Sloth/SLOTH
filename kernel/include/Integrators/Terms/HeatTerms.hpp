/**
 * @file HeatTerms.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Heat source terms (latent heat, melting) at an integration point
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
 * @brief Latent heat released by an auxiliary phase field phi, source on the right-hand side:
 *   linear form       R(psi) = - integral of L(u) dphi/dt psi,
 *   dissipative form  R(psi) = integral of q psi, q = - (dphi/dt)^2 / M given at the points.
 */
struct LatentHeatTerm {
  bool linear;          ///< linear form L dphi/dt
  PointCoefficient L;   ///< latent heat L(u) (linear form)
  PointValues dphi_dt;  ///< dphi/dt at the points (linear form)
  PointValues heat;     ///< dissipative heat q at the points (dissipative form)

  void residual(const QuadraturePoint& p, WeakForm& R) const {
    R.psi = linear ? -L(p) * dphi_dt(p) : heat(p);
  }

  /// Linear form: dR = - integral of dL/du_j du dphi/dt psi (the dissipative form does not
  /// depend on the unknowns)
  bool jacobian(const QuadraturePoint& p, const int j, WeakFormDerivative& dR) const {
    if (!linear) return false;
    const double dL = L.du(p, j);
    if (dL == 0.0) return false;
    dR.psi.du = -dL * dphi_dt(p);
    return dR.psi.du != 0.0;
  }
};

/**
 * @brief Melting:
 *   R(psi) = integral of M(u) alpha h'(u) psi,
 * alpha being the phase-change coefficient and h the interpolation potential.
 */
struct MeltingTerm {
  PointCoefficient M;      ///< mobility M(u)
  PointCoefficient alpha;  ///< phase-change coefficient
  PointCoefficient h;      ///< interpolation potential h(u)

  void residual(const QuadraturePoint& p, WeakForm& R) const {
    R.psi = M(p) * (alpha(p) * h.prime(p));
  }

  /// dR = integral of (M alpha h''(u) + M'(u) alpha h'(u)) du psi
  void jacobian(const QuadraturePoint& p, WeakFormDerivative& dR) const {
    dR.psi.du = M(p) * alpha(p) * h.second(p) + M.du(p) * alpha(p) * h.prime(p);
  }
};

/**
 * @brief Germination:
 *   R(psi) = integral of g psi, g given at the points.
 */
struct SeedTerm {
  PointValues g;  ///< seed term at the points

  void residual(const QuadraturePoint& p, WeakForm& R) const { R.psi = g(p); }
};
