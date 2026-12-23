/**
 * @file DiffusionFlux.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Mass diffusion flux given by the chemical potentials of the constituents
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

#include <utility>
#include <vector>

#include "Options/PhysicalPropertiesOptions.hpp"
#include "Integrators/Physics/Vocabulary.hpp"

namespace physics {

/**
 * @brief Stabilized mass diffusion flux of the block u:
 *   R(psi) = integral of (D(u) grad(u - u_old) + j) . grad(psi),  j = sum_m c_m g_m,
 * over the constituents m (auxiliary families mu and M, one member per constituent):
 *   g_m = grad(mu_m), or grad(mu_m / T) = grad(mu_m) / T - mu_m / T^2 grad(T) if
 *   scale_variables_by_T is not 0;
 *   c_m = M_m, or M_m / (R T) if scale_coefficients_by_T is not 0, R = gas_constant.
 * j does not depend on the unknowns.
 */
struct StabilizedMassFlux {
  enum Field { u, u_old };
  enum Coef { D, scale_variables_by_T, scale_coefficients_by_T, gas_constant };
  enum Aux { mu, M, T };

  MFEM_HOST_DEVICE static void residual(const Point<StabilizedMassFlux>& p, WeakForm& R) {
    Vector3 j;
    for (int m = 0; m < p.aux_size(mu); ++m) {
      Vector3 g = p.grad_aux(mu, m);
      if (p.coef(scale_variables_by_T) != 0.) {
        const double t = p.aux(T);
        const double a = p.aux(mu, m) / (t * t);
        const Vector3 grad_t = p.grad_aux(T);
        for (int k = 0; k < p.dim(); ++k) g[k] = g[k] / t - grad_t[k] * a;
      }
      double c = p.aux(M, m);
      if (p.coef(scale_coefficients_by_T) != 0.) c /= p.coef(gas_constant) * p.aux(T);
      for (int k = 0; k < p.dim(); ++k) j[k] += c * g[k];
    }
    R.grad_psi = p.coef(D) * (p.grad(u) - p.grad(u_old)) + j;
  }

  /**
   * @brief Column u: dR = integral of grad(psi) . (D grad(du) + dD/du du grad(u - u_old))
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<StabilizedMassFlux>& p,
                                        const Column<StabilizedMassFlux>& col,
                                        WeakFormDerivative& dR) {
    if (!col.is(u)) return false;
    dR.grad_psi.grad_du = p.coef(D) * identity();
    dR.grad_psi.du = p.du(D, col) * (p.grad(u) - p.grad(u_old));
    return true;
  }
};

/**
 * @brief Mass diffusion flux of one block. Auxiliary variables [constituent, "mu"] (or
 * [constituent, "dmu"] with the parameter "EnableDiffusionChemicalPotentials") and
 * [constituent, "inter_mob"], the same constituents; temperature "T" with the parameters
 * "ScaleVariablesByTemperature" or "ScaleCoefficientsByTemperature".
 */
struct MassDiffusionFlux {
  static constexpr const char* name = "MassDiffusionFlux";

  static auto system(const Blocks& blocks, const Parameters& params) {
    MFEM_VERIFY(blocks.nb() == 1, "MassDiffusionFlux integrator: one variable is expected.");
    const bool scale_variables =
        params.get_param_value_or_default<bool>("ScaleVariablesByTemperature", false);
    const bool scale_coefficients =
        params.get_param_value_or_default<bool>("ScaleCoefficientsByTemperature", false);
    const bool diffusion_potentials =
        params.get_param_value_or_default<bool>("EnableDiffusionChemicalPotentials", false);
    std::vector<AuxDecl> aux = {diffusion_potentials
                                    ? AuxWithSymbol("dmu").each()
                                    : Aux(GlossaryType::ChemicalPotential).each(),
                                AuxWithSymbol("inter_mob").each()};
    if (scale_variables || scale_coefficients) aux.push_back(Aux(GlossaryType::Temperature));
    const Family u = blocks.all();
    return System{Equations<StabilizedMassFlux>{
        .rows = u,
        .fields = {Current(u), Old(u)},
        .coefficients = {Coefficient(GlossaryType::Diffusivity).of_variable(u),
                         Constant(scale_variables ? 1. : 0.).value_only(),
                         Constant(scale_coefficients ? 1. : 0.).value_only(),
                         Constant(Physical::R).value_only()},
        .aux = std::move(aux)}};
  }
};

template <class VARS>
using MassDiffusionFluxIntegrator = PointIntegrator<VARS, MassDiffusionFlux>;

}  // namespace physics
