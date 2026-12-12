/**
 * @file SourceTerms.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Source terms at an integration point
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
 * @brief Source term of each block b (all the blocks in one pass):
 *   R_b(psi) = - integral of f_b(u) psi.
 */
struct SourceTermTerm {
  PointCoefficients f;                      ///< source term f_b(u) of each block
  const std::vector<bool>& has_derivative;  ///< f_b may depend on the unknowns

  void residual(const QuadraturePoint& p, const int b, WeakForm& R) const { R.psi = -f[b](p); }

  /// dR_b = - integral of df_b/du_j du psi (rows whose source term cannot depend on the unknowns
  /// skipped)
  bool jacobian(const QuadraturePoint& p, const int b, const int j, WeakFormDerivative& dR) const {
    if (!has_derivative[static_cast<std::size_t>(b)]) return false;
    const double df = f[b].du(p, j);
    if (df == 0.0) return false;
    dR.psi.du = -df;
    return true;
  }
};
