/**
 * @file Source.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Source term of each block
 * @version 0.1
 * @date 2026-12-14
 *
 * @copyright CEA (C) 2026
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

#include "Physics/Vocabulary.hpp"

namespace physics {

/**
 * @brief Source term f(u) of the block of the row:
 *   R(psi) = - integral of f psi.
 * No field: f may depend on the unknowns, the auxiliary variables, the time and the coordinates.
 */
struct Source {
  enum Field {};
  enum Coef { f };

  MFEM_HOST_DEVICE static void residual(const Point<Source>& p, WeakForm& R) { R.psi = -p.coef(f); }

  /// dR = - integral of df/du_col du psi; no contribution where df/du_col is zero (constant,
  /// explicit or tabulated source term)
  MFEM_HOST_DEVICE static bool jacobian(const Point<Source>& p, const Column<Source>& col,
                                        WeakFormDerivative& dR) {
    const double df = p.du(f, col);
    if (df == 0.) return false;
    dR.psi.du = -df;
    return true;
  }
};

/// Source term of each block, evaluated at t - (1 - theta) dt with the theta-scheme
struct SourceTerm {
  static constexpr const char* name = "SourceTerm";
  static constexpr bool uses_gradients = false;
  static constexpr bool supports_theta = true;

  static void check(const std::vector<Coefficients>& coefficients) {
    for (std::size_t b = 0; b < coefficients.size(); ++b) {
      MFEM_VERIFY(
          find_coefficient(coefficients, static_cast<int>(b), GlossaryType::SourceTerm) != nullptr,
          "Error in SourceTerm: a SourceTerm coefficient (ID 0) is required for every "
          "block (use a zero constant for blocks without source term).");
    }
  }

  static auto system(const Blocks& blocks) {
    return System{
        Equations<Source>{.rows = blocks.all(),
                          .fields = {},
                          .coefficients = {Coefficient(GlossaryType::SourceTerm).at_theta_time()}}};
  }
};

template <class VARS>
using SourceTermIntegrator = PointIntegrator<VARS, SourceTerm>;

}  // namespace physics
