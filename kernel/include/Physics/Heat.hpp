/**
 * @file Heat.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Latent heat released by a phase field, auxiliary variable of the heat equation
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

#include <cstddef>
#include <vector>

#include "Physics/Vocabulary.hpp"

namespace physics {

/**
 * @brief Latent heat, linear form:
 *   R(psi) = - integral of L(u) dphi/dt psi,  dphi/dt = (phi - phi_old) / dt,
 * phi being the auxiliary phase field and dt the physical time step.
 */
struct LinearLatentHeat {
  enum Field {};
  enum Coef { L };
  enum Aux { phi };

  MFEM_HOST_DEVICE static double rate(const Point<LinearLatentHeat>& p) {
    return (p.aux(phi) - p.aux_old(phi)) / p.dt();
  }

  MFEM_HOST_DEVICE static void residual(const Point<LinearLatentHeat>& p, WeakForm& R) {
    R.psi = -p.coef(L) * rate(p);
  }

  /// dR = - integral of dL/du_col du dphi/dt psi; nothing where it is zero
  MFEM_HOST_DEVICE static bool jacobian(const Point<LinearLatentHeat>& p,
                                        const Column<LinearLatentHeat>& col,
                                        WeakFormDerivative& dR) {
    const double dL = p.du(L, col);
    if (dL == 0.) return false;
    dR.psi.du = -dL * rate(p);
    return dR.psi.du != 0.;
  }
};

/**
 * @brief Latent heat, dissipative form:
 *   R(psi) = - integral of (dphi/dt)^2 / M psi,  dphi/dt = (phi - phi_old) / dt,
 * M being bounded below by 1e-10. Does not depend on the unknowns (no Jacobian).
 */
struct DissipatedLatentHeat {
  enum Field {};
  enum Coef { M };
  enum Aux { phi };

  MFEM_HOST_DEVICE static void residual(const Point<DissipatedLatentHeat>& p, WeakForm& R) {
    const double rate = (p.aux(phi) - p.aux_old(phi)) / p.dt();
    constexpr double epsilon = 1.e-10;
    const double m = p.coef(M) > epsilon ? p.coef(M) : epsilon;  // max(epsilon, M)
    R.psi = -(rate * rate) / m;
  }

  MFEM_HOST_DEVICE static bool jacobian(const Point<DissipatedLatentHeat>&,
                                        const Column<DissipatedLatentHeat>&, WeakFormDerivative&) {
    return false;
  }
};

/// Latent heat L dphi/dt of each block (LatentHeat coefficient given in a block)
struct LatentHeatLinear {
  static constexpr const char* name = "LatentHeat";
  static constexpr bool uses_gradients = false;

  static bool applies(const std::vector<Coefficients>& coefficients) {
    for (std::size_t b = 0; b < coefficients.size(); ++b) {
      if (find_coefficient(coefficients, static_cast<int>(b), GlossaryType::LatentHeat) !=
          nullptr) {
        return true;
      }
    }
    return false;
  }

  static auto system(const Blocks& blocks) {
    return System{
        Equations<LinearLatentHeat>{.rows = blocks.all(),
                                    .fields = {},
                                    .coefficients = {Coefficient(GlossaryType::LatentHeat)},
                                    .aux = {Aux(GlossaryType::PhaseField)}}};
  }
};

/// Dissipated latent heat (dphi/dt)^2 / M of each block (Mobility coefficient)
struct LatentHeatDissipative {
  static constexpr const char* name = "LatentHeat";
  static constexpr bool uses_gradients = false;

  static auto system(const Blocks& blocks) {
    return System{Equations<DissipatedLatentHeat>{
        .rows = blocks.all(),
        .fields = {},
        .coefficients = {Coefficient(GlossaryType::Mobility).residual_only()},
        .aux = {Aux(GlossaryType::PhaseField)}}};
  }
};

/// Variants of the latent heat, in the order of weak_form::make_integrator
template <class VARS>
using LatentHeatLinearIntegrator = PointIntegrator<VARS, LatentHeatLinear>;
template <class VARS>
using LatentHeatDissipativeIntegrator = PointIntegrator<VARS, LatentHeatDissipative>;

}  // namespace physics
