/**
 * @file DiffusionTerms.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Terms of the diffusion integrators at an integration point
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

/**
 * @brief Diffusion flux of one block:
 *   R(psi) = integral of D(u) grad(u) . grad(psi).
 * Interpolated field: u (theta u + (1 - theta) u_old, theta-scheme).
 */
struct DiffusionFluxTerm {
  static constexpr int u = 0;  ///< interpolated field

  PointCoefficient D;  ///< diffusion coefficient D(u)
  double theta;        ///< weight of the theta-scheme in the Jacobian

  void residual(const QuadraturePoint& p, WeakForm& R) const { R.grad_psi = D(p) * p.grad(u); }

  /// dR = integral of grad(psi) . (theta D grad(du) + D'(u) du grad(u))
  void jacobian(const QuadraturePoint& p, WeakFormDerivative& dR) const {
    dR.grad_psi.grad_du = theta * D(p) * identity();
    dR.grad_psi.du = D.du(p) * p.grad(u);
  }
};

/**
 * @brief Stabilized diffusion flux of a mass flux formulation:
 *   R(psi) = integral of (D(u) grad(u - u_old) + j) . grad(psi),
 * j being a flux given at the points (see DiffusionFluxNLFormIntegrator::add_diffusion_flux).
 * Interpolated fields: u, u_old.
 */
struct StabilizedFluxTerm {
  static constexpr int u = 0;      ///< interpolated field: unknown
  static constexpr int u_old = 1;  ///< interpolated field: unknown at the beginning of the step

  PointCoefficient D;                     ///< stabilization coefficient D(u)
  const std::vector<double>& given_flux;  ///< flux j given at the points: [q dim + d]

  /// Flux j given at the point
  Vector3 j(const QuadraturePoint& p) const {
    Vector3 flux;
    for (int d = 0; d < p.dim; ++d) {
      flux[d] = given_flux[static_cast<std::size_t>(p.q * p.dim + d)];
    }
    return flux;
  }

  void residual(const QuadraturePoint& p, WeakForm& R) const {
    R.grad_psi = D(p) * (p.grad(u) - p.grad(u_old)) + j(p);
  }

  /// dR = integral of grad(psi) . (D grad(du) + D'(u) du grad(u - u_old))
  void jacobian(const QuadraturePoint& p, WeakFormDerivative& dR) const {
    dR.grad_psi.grad_du = D(p) * identity();
    dR.grad_psi.du = D.du(p) * (p.grad(u) - p.grad(u_old));
  }
};
