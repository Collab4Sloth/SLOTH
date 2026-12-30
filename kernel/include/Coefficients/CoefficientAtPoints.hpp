/**
 * @file CoefficientAtPoints.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Values and derivatives of a coefficient at the integration points of an element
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

#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Values of a coefficient at the integration points of an element, filled by
 * SlothNLFormIntegrator::eval_coefficient_at_points. The derivatives are given with respect to the
 * blocks of the integrator, with the same rules as the point by point evaluation
 * (eval_coefficient, eval_gradient_coefficient, eval_gradient_energy_coefficient,
 * eval_hessian_coefficient).
 */
struct CoefficientAtPoints {
  int nb = 0;                ///< number of blocks
  bool is_explicit = false;  ///< explicit coefficient: no derivative in the Jacobian
  bool by_batch = false;     ///< evaluated by batch (eval_batch), not point by point
  std::vector<double> F;     ///< value at point q: F[q]
  std::vector<double> dF;    ///< dF/du_b at point q: dF[q nb + b]
  std::vector<double> d2F;   ///< d2F/du_i du_j at point q: d2F[(q nb + i) nb + j]

  // Inputs and outputs of the evaluation by batch (FunctionCoefficient::eval_batch)
  mfem::Vector values, explicit_values, auxiliary_values, coordinates;
  mfem::Vector batch_F, batch_gradient, batch_hessian;

  /// Value at point q (as eval_coefficient)
  double value(const int q) const { return this->F[static_cast<std::size_t>(q)]; }
  /// dF/du_b at point q, zero for an explicit coefficient (as eval_gradient_coefficient)
  double derivative(const int q, const int b) const {
    return this->is_explicit ? 0. : this->dF[static_cast<std::size_t>(q * this->nb + b)];
  }
  /// dF/du_b at point q, at the values selected by the scheme, also for an explicit coefficient
  /// (as eval_gradient_energy_coefficient)
  double energy_derivative(const int q, const int b) const {
    return this->dF[static_cast<std::size_t>(q * this->nb + b)];
  }
  /// d2F/du_i du_j at point q, zero for an explicit coefficient (as eval_hessian_coefficient)
  double second_derivative(const int q, const int i, const int j) const {
    return this->d2F[static_cast<std::size_t>((q * this->nb + i) * this->nb + j)];
  }
};
