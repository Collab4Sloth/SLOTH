/**
 * @file Advection.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Advection of the unknowns by an imposed velocity, in the domain and through a boundary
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

#include <string>

#include "Integrators/Physics/Vocabulary.hpp"

namespace physics {

/**
 * @brief Advective flux of the field u by the velocity v of the replica, conservative form
 * integrated by parts:
 *   R(psi) = - integral of u v . grad(psi).
 * Field u: theta u + (1 - theta) u_old (theta-scheme). v: imposed, value only (see
 * VelocityField). Nothing for a replica without velocity.
 */
struct AdvectiveFlux {
  enum Field { u };

  MFEM_HOST_DEVICE static void residual(const Point<AdvectiveFlux>& p, WeakForm& R) {
    if (!p.advected()) return;
    R.grad_psi = -p.value(u) * p.velocity();
  }

  /**
   * @brief Column u: dR = - integral of theta du v . grad(psi)
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<AdvectiveFlux>& p,
                                        const Column<AdvectiveFlux>& col, WeakFormDerivative& dR) {
    if (!p.advected() || !col.is(u)) return false;
    dR.grad_psi.du = -p.theta() * p.velocity();
    return true;
  }
};

/**
 * @brief Advective flux of the field u through a boundary, upwinded:
 *   R(psi) = integral over the boundary of (v.n) u_adv psi,
 * outflow (v.n > 0): u_adv = u, theta u + (1 - theta) u_old (theta-scheme); inflow (v.n < 0):
 * u_adv = inflow, imposed; wall (v.n = 0): nothing.
 */
struct BoundaryAdvectiveFlux {
  enum Field { u };
  enum Coef { inflow };

  MFEM_HOST_DEVICE static void residual(const Point<BoundaryAdvectiveFlux>& p, WeakForm& R) {
    const double vn = dot(p.velocity(), p.normal());
    if (vn == 0.) return;
    R.psi = vn * (vn < 0. ? p.coef(inflow) : p.value(u));
  }

  /**
   * @brief Column u, outflow: dR = integral of theta (v.n) du psi (wall or inflow: no dependence on
   * the unknowns; inflow is not evaluated for the Jacobian)
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<BoundaryAdvectiveFlux>& p,
                                        const Column<BoundaryAdvectiveFlux>& col,
                                        WeakFormDerivative& dR) {
    if (!col.is(u)) return false;
    const double vn = dot(p.velocity(), p.normal());
    if (vn <= 0.) return false;
    dR.psi.du = p.theta() * vn;
    return true;
  }
};

/// Advection of each block having a velocity (Velocity or VelocityPrefactor coefficients)
struct Advection {
  static constexpr const char* name = "Advection";
  static constexpr bool supports_theta = true;

  static auto system(const Blocks& blocks) {
    const Family u = blocks.all();
    return System{
        Equations<AdvectiveFlux>{.rows = u, .fields = {Theta(u)}, .velocity = Velocity()}};
  }
};

/// Split (phi, mu) Cahn-Hilliard: advection of phi (block 0), velocity of phi, added to the row
/// of block 1, which holds dphi/dt (SplitTimeDerivative)
struct SplitAdvection {
  static constexpr const char* name = "SplitAdvection";
  static constexpr bool supports_theta = true;

  static auto system(const Blocks& blocks) {
    MFEM_VERIFY(blocks.nb() == 2, "Error in SplitAdvection: two blocks (phi, mu) are expected.");
    const Family phi = blocks.range(0, 1);
    return System{Equations<AdvectiveFlux>{
        .rows = blocks.range(1, 2), .fields = {Theta(phi)}, .velocity = Velocity().of(phi)}};
  }
};

/// Advection through a boundary of the block (velocity of the block, Inflow of the block and of
/// the boundary, evaluated at t - (1 - theta) dt with the theta-scheme)
struct AdvectionBoundary {
  static constexpr const char* name = "AdvectionBoundary";
  static constexpr bool on_boundary = true;
  static constexpr bool uses_gradients = false;
  static constexpr bool supports_theta = true;

  static auto system(const Blocks& blocks) {
    const Family u = blocks.boundary();
    return System{Equations<BoundaryAdvectiveFlux>{
        .rows = u,
        .fields = {Theta(u)},
        .coefficients = {Coefficient(GlossaryType::Inflow).at_theta_time().residual_only()},
        .velocity = Velocity()}};
  }
};

/// Split (phi, mu) Cahn-Hilliard: advection of phi through a boundary, added to the row of
/// block 1; velocity and Inflow of phi (the block of the integrator must be phi, block 0)
struct AdvectionBoundaryCH {
  static constexpr const char* name = "AdvectionBoundaryCH";
  static constexpr bool on_boundary = true;
  static constexpr bool uses_gradients = false;
  static constexpr bool supports_theta = true;

  static auto system(const Blocks& blocks) {
    const Family phi = blocks.boundary();
    MFEM_VERIFY(phi.begin == 0,
                "Error in AdvectionBoundaryCH: the Inflow coefficient must be attached to phi "
                "(block 0), not to block " +
                    std::to_string(phi.begin) + ".");
    return System{Equations<BoundaryAdvectiveFlux>{
        .rows = blocks.range(1, 2),
        .fields = {Theta(phi)},
        .coefficients =
            {Coefficient(GlossaryType::Inflow).from_block(phi).at_theta_time().residual_only()},
        .velocity = Velocity().of(phi)}};
  }
};

template <class VARS>
using AdvectionIntegrator = PointIntegrator<VARS, Advection>;
template <class VARS>
using SplitAdvectionIntegrator = PointIntegrator<VARS, SplitAdvection>;
template <class VARS>
using AdvectionBoundaryIntegrator = PointIntegrator<VARS, AdvectionBoundary>;
template <class VARS>
using AdvectionBoundaryCHIntegrator = PointIntegrator<VARS, AdvectionBoundaryCH>;

}  // namespace physics
