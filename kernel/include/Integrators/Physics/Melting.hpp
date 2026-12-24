/**
 * @file Melting.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Phase change of a phase field driven by a melting coefficient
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

#include <cmath>
#include <string>

#include "Integrators/Physics/Vocabulary.hpp"

namespace physics {

/**
 * @brief Melting of the phase field phi, alpha being the phase change at the point:
 *   R(psi) = integral of M(phi) alpha h'(phi) psi,
 * M the mobility (Integrand::M) and h the interpolation potential (Integrand::h).
 */
template <class Integrand>
MFEM_HOST_DEVICE void melting_residual(const Point<Integrand>& p, const double alpha, WeakForm& R) {
  R.psi = p.coef(Integrand::M) * (alpha * p.prime(Integrand::h));
}

/**
 * @brief Column of the variable of h only:
 *   dR = integral of (M alpha h''(phi) + dM/dphi alpha h'(phi)) du psi
 */
template <class Integrand>
MFEM_HOST_DEVICE bool melting_jacobian(const Point<Integrand>& p, const Column<Integrand>& col,
                                       const double alpha, WeakFormDerivative& dR) {
  if (!p.is_variable(Integrand::h, col)) return false;
  dR.psi.du = p.coef(Integrand::M) * alpha * p.second(Integrand::h) +
              p.du(Integrand::M, col) * alpha * p.prime(Integrand::h);
  return true;
}

/// Melting with a constant phase change alpha
struct ConstantMelting {
  enum Field {};
  enum Coef { M, h, alpha };

  MFEM_HOST_DEVICE static void residual(const Point<ConstantMelting>& p, WeakForm& R) {
    melting_residual(p, p.coef(alpha), R);
  }

  MFEM_HOST_DEVICE static bool jacobian(const Point<ConstantMelting>& p,
                                        const Column<ConstantMelting>& col,
                                        WeakFormDerivative& dR) {
    return melting_jacobian(p, col, p.coef(alpha), dR);
  }
};

/// Melting above the melting temperature Tm: phase change alpha = L if T > Tm, 0 otherwise, T
/// being the auxiliary temperature
struct TemperatureMelting {
  enum Field {};
  enum Coef { M, h, Tm, L };
  enum Aux { T };

  MFEM_HOST_DEVICE static double alpha(const Point<TemperatureMelting>& p) {
    return p.aux(T) > p.coef(Tm) ? p.coef(L) : 0.;
  }

  MFEM_HOST_DEVICE static void residual(const Point<TemperatureMelting>& p, WeakForm& R) {
    melting_residual(p, alpha(p), R);
  }

  MFEM_HOST_DEVICE static bool jacobian(const Point<TemperatureMelting>& p,
                                        const Column<TemperatureMelting>& col,
                                        WeakFormDerivative& dR) {
    return melting_jacobian(p, col, alpha(p), dR);
  }
};

/**
 * @brief Melting driven by the CALPHAD driving forces of a primary and a secondary phase:
 * phase change alpha = f (dgm_secondary - dgm_primary) where both driving forces are nonzero
 * (0 otherwise), f the melting factor, and seed of the nuclei of the two phases:
 *   R(psi) = integral of (M(phi) alpha h'(phi) - (n_secondary + n_primary) / time_step) psi.
 * The seed does not depend on the unknowns.
 */
struct CalphadMelting {
  enum Field {};
  enum Coef { M, h, f };
  enum Aux { dgm_primary, dgm_secondary, nucleus_primary, nucleus_secondary };

  MFEM_HOST_DEVICE static double alpha(const Point<CalphadMelting>& p) {
    const double primary = p.aux(dgm_primary);
    const double secondary = p.aux(dgm_secondary);
    constexpr double epsilon = 1.e-12;
    return (fabs(primary) > epsilon && fabs(secondary) > epsilon)
               ? p.coef(f) * (secondary - primary)
               : 0.;
  }

  MFEM_HOST_DEVICE static void residual(const Point<CalphadMelting>& p, WeakForm& R) {
    melting_residual(p, alpha(p), R);
    R.psi += (-p.aux(nucleus_secondary) - p.aux(nucleus_primary)) / p.time_step();
  }

  MFEM_HOST_DEVICE static bool jacobian(const Point<CalphadMelting>& p,
                                        const Column<CalphadMelting>& col,
                                        WeakFormDerivative& dR) {
    return melting_jacobian(p, col, alpha(p), dR);
  }
};

/// Melting of each block, phase change given by the parameter "melting_factor" (1 by default)
struct MeltingConstant {
  static constexpr const char* name = "MeltingConstant";
  static constexpr bool uses_gradients = false;

  static auto system(const Blocks& blocks, const Parameters& params) {
    const Family phi = blocks.all();
    const double alpha = params.get_param_value_or_default<double>("melting_factor", 1.);
    return System{Equations<ConstantMelting>{
        .rows = phi,
        .fields = {},
        .coefficients = {Coefficient(GlossaryType::Mobility).of_variable(phi),
                         Coefficient(GlossaryType::PhaseFieldPotential)
                             .of_variable(phi)
                             .as_energy(),
                         Constant(alpha).value_only()}}};
  }
};

/// Melting of each block above the melting temperature: parameters "melting_temperature" and
/// "melting_enthalpy", auxiliary temperature
struct MeltingTemperature {
  static constexpr const char* name = "MeltingTemperature";
  static constexpr bool uses_gradients = false;

  static auto system(const Blocks& blocks, const Parameters& params) {
    const Family phi = blocks.all();
    const double Tm = params.get_param_value<double>("melting_temperature");
    const double L = params.get_param_value<double>("melting_enthalpy");
    return System{Equations<TemperatureMelting>{
        .rows = phi,
        .fields = {},
        .coefficients = {Coefficient(GlossaryType::Mobility).of_variable(phi),
                         Coefficient(GlossaryType::PhaseFieldPotential)
                             .of_variable(phi)
                             .as_energy(),
                         Constant(Tm).value_only(), Constant(L).value_only()},
        .aux = {Aux(GlossaryType::Temperature)}}};
  }
};

/// Melting of each block driven by the CALPHAD driving forces: parameters "melting_factor" (1 by
/// default), "primary_phase", "secondary_phase"; auxiliary variables [phase, "dgm"] and
/// [phase, "nucleus"] of the two phases
struct MeltingCalphad {
  static constexpr const char* name = "MeltingCalphad";
  static constexpr bool uses_gradients = false;

  static auto system(const Blocks& blocks, const Parameters& params) {
    const Family phi = blocks.all();
    const double f = params.get_param_value_or_default<double>("melting_factor", 1.);
    const auto primary = params.get_param_value<std::string>("primary_phase");
    const auto secondary = params.get_param_value<std::string>("secondary_phase");
    return System{Equations<CalphadMelting>{
        .rows = phi,
        .fields = {},
        .coefficients = {Coefficient(GlossaryType::Mobility).of_variable(phi),
                         Coefficient(GlossaryType::PhaseFieldPotential)
                             .of_variable(phi)
                             .as_energy(),
                         Constant(f).value_only()},
        .aux = {AuxWithSymbol("dgm").of(primary), AuxWithSymbol("dgm").of(secondary),
                AuxWithSymbol("nucleus").of(primary), AuxWithSymbol("nucleus").of(secondary)}}};
  }
};

template <class VARS>
using MeltingConstantIntegrator = PointIntegrator<VARS, MeltingConstant>;
template <class VARS>
using MeltingTemperatureIntegrator = PointIntegrator<VARS, MeltingTemperature>;
template <class VARS>
using MeltingCalphadIntegrator = PointIntegrator<VARS, MeltingCalphad>;

}  // namespace physics
