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

#include "Integrators/Physics/Vocabulary.hpp"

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

  /**
   * @brief dR = - integral of df/du_col du psi; no contribution where df/du_col is zero (constant,
   * explicit or tabulated source term)
   */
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

/**
 * @brief Change over the step, due to the auxiliary variables eta, of the density of the block of
 * the row (conservation equation written in chemical potential, grand-potential model):
 *   R(psi) = integral of [rho(u, eta^{n+1}) - rho(u, eta^n)] / dt psi,
 * dt being the physical time step, rho_n the density evaluated with the auxiliary variables at
 * the beginning of the step (with_previous_auxiliaries).
 * No field.
 */
struct PhaseChangeRate {
  enum Field {};
  enum Coef { rho, rho_n };

  MFEM_HOST_DEVICE static void residual(const Point<PhaseChangeRate>& p, WeakForm& R) {
    R.psi = (p.coef(rho) - p.coef(rho_n)) / p.dt();
  }

  /**
   * @brief dR = integral of [drho/du_col(u, eta^{n+1}) - drho/du_col(u, eta^n)] / dt du psi; no
   * contribution for a constant, explicit or tabulated density
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<PhaseChangeRate>& p,
                                        const Column<PhaseChangeRate>& col,
                                        WeakFormDerivative& dR) {
    const double d = (p.du(rho, col) - p.du(rho_n, col)) / p.dt();
    if (d == 0.) return false;
    dR.psi.du = d;
    return true;
  }
};

/**
 * @brief Phase-change source of each block, Density (ID 0) of each block.
 *
 * With an explicit density (evaluated at u^n), the sum of this term and of the time derivative
 * chi(eta^{n+1}) (u^{n+1} - u^n) / dt (MassTimeDerivative) reduces, for a density linear in u
 * (rho = chi(eta) u + c(eta)), to [rho(u^{n+1}, eta^{n+1}) - rho(u^n, eta^n)] / dt: the species
 * inventory is conserved exactly. The Jacobian is then zero.
 */
struct PhaseChangeSource {
  static constexpr const char* name = "PhaseChangeSource";
  static constexpr bool uses_gradients = false;

  static auto system(const Blocks& blocks) {
    return System{Equations<PhaseChangeRate>{
        .rows = blocks.all(),
        .fields = {},
        .coefficients = {Coefficient(GlossaryType::Density),
                         Coefficient(GlossaryType::Density).with_previous_auxiliaries()}}};
  }
};

template <class VARS>
using SourceTermIntegrator = PointIntegrator<VARS, SourceTerm>;
template <class VARS>
using PhaseChangeSourceIntegrator = PointIntegrator<VARS, PhaseChangeSource>;

}  // namespace physics
