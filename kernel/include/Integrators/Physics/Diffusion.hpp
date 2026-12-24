/**
 * @file Diffusion.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Diffusion of each block by its own flux: Fick (diffusivity) and Fourier (conductivity)
 * @version 0.1
 * @date 2026-12-13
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
 * @brief Diffusion flux of the block u:
 *   R(psi) = integral of D(u) grad(u) . grad(psi).
 * Field u: theta u + (1 - theta) u_old (theta-scheme).
 */
struct DiffusionFlux {
  enum Field { u };  // field read at the point
  enum Coef { D };   // coefficient read at the point

  MFEM_HOST_DEVICE static void residual(const Point<DiffusionFlux>& p, WeakForm& R) {
    R.grad_psi = p.coef(D) * p.grad(u);
  }

  /**
   * @brief Column u: dR = integral of grad(psi) . (theta D grad(du) + dD/du du grad(u)); no other
   * column (dependencies of D on the other blocks not assembled)
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<DiffusionFlux>& p,
                                        const Column<DiffusionFlux>& col, WeakFormDerivative& dR) {
    if (!col.is(u)) return false;
    dR.grad_psi.grad_du = p.theta() * p.coef(D) * identity();
    dR.grad_psi.du = p.du(D, col) * p.grad(u);
    return true;
  }
};

/// Fick: diffusion of each block with its diffusivity D_b(u)
struct Fick {
  static constexpr const char* name = "Fick";
  static constexpr bool supports_theta = true;

  static auto system(const Blocks& blocks) {
    const Family u = blocks.all();  // one equation per block
    return System{Equations<DiffusionFlux>{
        .rows = u,             // rows: every block
        .fields = {Theta(u)},  // theta u + (1 - theta) u_old
        .coefficients = {Coefficient(GlossaryType::Diffusivity).of_variable(u)}}};
  }
};

/// Fourier: diffusion of each block with its conductivity lambda_b(u)
struct Fourier {
  static constexpr const char* name = "Fourier";
  static constexpr bool supports_theta = true;

  static auto system(const Blocks& blocks) {
    const Family u = blocks.all();  // one equation per block
    return System{Equations<DiffusionFlux>{
        .rows = u,             // rows: every block
        .fields = {Theta(u)},  // theta u + (1 - theta) u_old
        .coefficients = {Coefficient(GlossaryType::Conductivity).of_variable(u)}}};
  }
};

template <class VARS>
using FickIntegrator = PointIntegrator<VARS, Fick>;
template <class VARS>
using FourierIntegrator = PointIntegrator<VARS, Fourier>;

}  // namespace physics
