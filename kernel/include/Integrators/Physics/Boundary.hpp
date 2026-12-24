/**
 * @file Boundary.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Conditions on a boundary: Robin and Neumann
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

#include "Integrators/Physics/Vocabulary.hpp"

namespace physics {

/**
 * @brief Flux a(u) u - b(u) imposed on the boundary to the block u:
 *   R(psi) = integral over the boundary of (a u - b) psi.
 * Field u: the unknown.
 */
struct ImposedFlux {
  enum Field { u };
  enum Coef { a, b };

  MFEM_HOST_DEVICE static void residual(const Point<ImposedFlux>& p, WeakForm& R) {
    R.psi = p.coef(a) * p.value(u) - p.coef(b);
  }

  /**
   * @brief Column u: dR = integral of (a + da/du u - db/du) du psi; no other column (dependencies
   * of a and b on the other blocks not assembled)
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<ImposedFlux>& p, const Column<ImposedFlux>& col,
                                        WeakFormDerivative& dR) {
    if (!col.is(u)) return false;
    dR.psi.du = p.coef(a) + p.du(a, col) * p.value(u) - p.du(b, col);
    return true;
  }
};

/// Robin condition a u - b on a boundary (RobinA and RobinB of the block and of the boundary)
struct Robin {
  static constexpr const char* name = "Robin";
  static constexpr bool on_boundary = true;
  static constexpr bool uses_gradients = false;

  static auto system(const Blocks& blocks) {
    const Family u = blocks.boundary();
    return System{Equations<ImposedFlux>{
        .rows = u,
        .fields = {Current(u)},
        .coefficients = {Coefficient(GlossaryType::RobinA), Coefficient(GlossaryType::RobinB)}}};
  }
};

/// Neumann condition: flux -b on a boundary (Neumann of the block and of the boundary, zero if
/// not given)
struct Neumann {
  static constexpr const char* name = "Neumann";
  static constexpr bool on_boundary = true;
  static constexpr bool uses_gradients = false;

  static auto system(const Blocks& blocks) {
    const Family u = blocks.boundary();
    return System{Equations<ImposedFlux>{
        .rows = u,
        .fields = {Current(u)},
        .coefficients = {Constant(0.), Coefficient(GlossaryType::Neumann).or_constant(0.)}}};
  }
};

template <class VARS>
using RobinIntegrator = PointIntegrator<VARS, Robin>;
template <class VARS>
using NeumannIntegrator = PointIntegrator<VARS, Neumann>;

}  // namespace physics
