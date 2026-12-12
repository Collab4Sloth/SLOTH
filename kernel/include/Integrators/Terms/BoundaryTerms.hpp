/**
 * @file BoundaryTerms.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Boundary terms (Robin, Neumann) at an integration point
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
 * @brief Robin condition on a boundary (Neumann: a = 0, b = flux):
 *   R(psi) = integral of (a(u) u - b(u)) psi.
 * Interpolated field: u.
 */
struct RobinTerm {
  static constexpr int u = 0;  ///< interpolated field

  PointCoefficient a;  ///< coefficient a(u)
  PointCoefficient b;  ///< coefficient b(u)

  void residual(const QuadraturePoint& p, WeakForm& R) const {
    R.psi = a(p) * p.value(u) - b(p);
  }

  /// dR = integral of (a + a'(u) u - b'(u)) du psi
  void jacobian(const QuadraturePoint& p, WeakFormDerivative& dR) const {
    dR.psi.du = a(p) + a.du(p) * p.value(u) - b.du(p);
  }
};
