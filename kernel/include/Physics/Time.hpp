/**
 * @file Time.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Time derivatives, the unknown of the block being its rate k = du/dt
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
#include <utility>
#include <vector>

#include "Physics/Vocabulary.hpp"

namespace physics {

/**
 * @brief Time derivative of a block, the unknown being its rate k = du/dt:
 *   R(psi) = integral of A(u) B(u) k psi,
 * A and B evaluated at the end of the step u = u_old + time_step k (at_end_of_step). A may be a
 * variational coefficient A(u, grad u) (or_variational).
 * Field k: the unknown.
 */
struct Rate {
  enum Field { k };
  enum Coef { A, B };

  MFEM_HOST_DEVICE static void residual(const Point<Rate>& p, WeakForm& R) {
    R.psi = p.coef(A) * p.coef(B) * p.value(k);
  }

  /// dR = integral of (A B [col = k] + time_step d(A B)/du_col k) du psi
  ///      (+ variational A: time_step B k dA/d(grad u_col) . grad(du) psi)
  MFEM_HOST_DEVICE static bool jacobian(const Point<Rate>& p, const Column<Rate>& col,
                                        WeakFormDerivative& dR) {
    bool nonzero = false;
    if (col.is(k)) {
      dR.psi.du = p.coef(A) * p.coef(B);
      nonzero = true;
    }
    const double d = (p.du(A, col) * p.coef(B) + p.coef(A) * p.du(B, col)) * p.time_step() *
                     p.value(k);
    if (d != 0.) {
      dR.psi.du += d;
      nonzero = true;
    }
    if (p.has_dgrad(A, col)) {
      dR.psi.grad_du += (p.coef(B) * p.time_step() * p.value(k)) * p.dgrad(A, col);
      nonzero = true;
    }
    return nonzero;
  }
};

/// Time derivative A B du/dt of each block, A and B (ExplicitTime, IDs 0 and 1) equal to 1 if
/// not given
struct TimeDerivative {
  static constexpr const char* name = "TimeDerivative";
  static constexpr bool uses_gradients = false;

  static auto system(const Blocks& blocks) {
    const Family u = blocks.all();
    const auto factor = [](const unsigned int id) {
      return Coefficient(GlossaryType::ExplicitTime, id).at_end_of_step().or_constant(1.);
    };
    return System{Equations<Rate>{
        .rows = u, .fields = {Current(u)}, .coefficients = {factor(0), factor(1)}}};
  }
};

/// Heat time derivative rho Cp dT/dt of each block (Concentration rho, HeatCapacity Cp)
struct HeatTime {
  static constexpr const char* name = "HeatTimeDerivative";
  static constexpr bool uses_gradients = false;

  static auto system(const Blocks& blocks) {
    const Family T = blocks.all();
    return System{Equations<Rate>{
        .rows = T,
        .fields = {Current(T)},
        .coefficients = {Coefficient(GlossaryType::Concentration).at_end_of_step(),
                         Coefficient(GlossaryType::HeatCapacity).at_end_of_step()}}};
  }
};

/**
 * @brief Conservative time derivative of the density rho_s = -d omega / d mu_s of the species of
 * the row (grand-potential model), the unknown being the rate k = du/dt of all the blocks:
 *   R(psi) = integral of (rho_s(u) - rho_s*) / time_step psi,
 * omega evaluated at the end of the step u = u_old + time_step k, rho_s* at the previous state
 * (at_previous_state): rho_s(u_old) with implicit Euler, a rho_s(u^n) - b rho_s(u^{n-1}) with
 * BDF2. Both at the same points: the species inventory is conserved exactly.
 * Jacobian: d rho_s / du_col (d/dk = time_step d/du). No field.
 */
struct DensityRate {
  enum Field {};
  enum Coef { omega, omega_n };

  MFEM_HOST_DEVICE static void residual(const Point<DensityRate>& p, WeakForm& R) {
    R.psi = (p.prime(omega_n) - p.prime(omega)) / p.time_step();
  }

  MFEM_HOST_DEVICE static bool jacobian(const Point<DensityRate>& p,
                                        const Column<DensityRate>& col, WeakFormDerivative& dR) {
    const double d = -p.second(omega, col);
    if (d == 0.) return false;
    dR.psi.du = d;
    return true;
  }
};

/**
 * @brief Time derivative of the grand-potential model: blocks eta_1..eta_p (order parameters),
 * then mu_1..mu_s (chemical potentials), s = parameter "species_number":
 *   - order parameter: deta/dt;
 *   - species: (rho_s(u) - rho_s*) / dt (DensityRate).
 * The grand potential omega is the coefficient GrandPotential of block 0, implicit, with all the
 * blocks as variables. Implicit Euler and BDF2 only (SDIRK: the stages are not conservative).
 */
struct GrandPotentialTime {
  static constexpr const char* name = "GrandPotentialTimeDerivative";
  static constexpr bool uses_gradients = false;

  /// omega must be implicit: with a semi-implicit omega, rho_s at the end of a step would differ
  /// from rho_s at u_old of the next step, and the inventory would not be conserved
  static void check(const std::vector<Coefficients>& coefficients) {
    const ::Coefficient* omega = find_coefficient(coefficients, 0, GlossaryType::GrandPotential);
    MFEM_VERIFY(omega != nullptr,
                "Error in GrandPotentialTimeDerivative: a GrandPotential coefficient is expected "
                "for block 0.");
    MFEM_VERIFY(omega->is_implicit(),
                "Error in GrandPotentialTimeDerivative: the GrandPotential coefficient must be "
                "implicit.");
    const int nb_variables = omega->batch_nb_variables();
    const int nb_blocks = static_cast<int>(coefficients.size());
    MFEM_VERIFY(!omega->has_batch() || nb_variables == nb_blocks,
                "Error in GrandPotentialTimeDerivative: the GrandPotential coefficient must have "
                "the " + std::to_string(nb_blocks) + " blocks as variables (" +
                    std::to_string(nb_variables) + " given).");
  }

  static auto system(const Blocks& blocks, const Parameters& params) {
    const int nb = blocks.nb();
    const int species = params.get_param_value<int>("species_number");
    MFEM_VERIFY(species >= 1 && species < nb,
                "Error in GrandPotentialTimeDerivative: 'species_number' must be between 1 and "
                "the number of blocks minus one.");
    const Family eta = blocks.range(0, nb - species);
    const Family mu = blocks.range(nb - species, nb);
    const auto omega = Coefficient(GlossaryType::GrandPotential)
                           .from_block(blocks.range(0, 1))
                           .of_variable(mu)
                           .as_energy();
    return System{
        Equations<Rate>{
            .rows = eta, .fields = {Current(eta)}, .coefficients = {Constant(1.), Constant(1.)}},
        Equations<DensityRate>{.rows = mu,
                               .fields = {},
                               .coefficients = {omega.at_end_of_step(), omega.at_previous_state()}}};
  }
};

/// Time derivative chi dmu/dt of each block (chemical potentials of the grand-potential model),
/// the susceptibility chi = drho/dmu (Susceptibility) equal to 1 if not given
struct MassTime {
  static constexpr const char* name = "MassTimeDerivative";
  static constexpr bool uses_gradients = false;

  static auto system(const Blocks& blocks) {
    const Family mu = blocks.all();
    return System{Equations<Rate>{
        .rows = mu,
        .fields = {Current(mu)},
        .coefficients = {Coefficient(GlossaryType::Susceptibility).at_end_of_step().or_constant(1.),
                         Constant(1.)}}};
  }
};

/// Time derivative tau dphi/dt of each block, the relaxation time tau (RelaxationTime) equal to
/// 1 if not given
struct RelaxationTime {
  static constexpr const char* name = "RelaxationTimeDerivative";
  static constexpr bool uses_gradients = false;

  /// A RelaxationTime coefficient of a block is variational: variant RelaxationTimeVariational
  /// (chosen by weak_form::make_integrator, see its applies)
  static bool variational_tau(const std::vector<Coefficients>& coefficients) {
    for (std::size_t b = 0; b < coefficients.size(); ++b) {
      const ::Coefficient* tau =
          find_coefficient(coefficients, static_cast<int>(b), GlossaryType::RelaxationTime);
      if (tau != nullptr && tau->is_variational()) return true;
    }
    return false;
  }

  static void check(const std::vector<Coefficients>& coefficients) {
    MFEM_VERIFY(!variational_tau(coefficients),
                "Error in RelaxationTimeDerivative: a variational relaxation time requires the "
                "variant RelaxationTimeVariational.");
  }

  static auto system(const Blocks& blocks) {
    const Family phi = blocks.all();
    return System{Equations<Rate>{
        .rows = phi,
        .fields = {Current(phi)},
        .coefficients = {Coefficient(GlossaryType::RelaxationTime).at_end_of_step().or_constant(1.),
                         Constant(1.)}}};
  }
};

/**
 * @brief Variant of RelaxationTime with a variational relaxation time tau(u, grad u) of the first
 * blocks in a block (see RelaxationTime::variational_tau); the other blocks may have a classic or
 * a constant tau. The Jacobian reads the gradients of the columns (uses_gradients).
 */
struct RelaxationTimeVariational {
  static constexpr const char* name = "RelaxationTimeDerivative";
  static constexpr bool uses_gradients = true;

  static bool applies(const std::vector<Coefficients>& coefficients) {
    return RelaxationTime::variational_tau(coefficients);
  }

  static auto system(const Blocks& blocks) {
    const Family phi = blocks.all();
    return System{Equations<Rate>{.rows = phi,
                                  .fields = {Current(phi)},
                                  .coefficients = {Coefficient(GlossaryType::RelaxationTime)
                                                       .at_end_of_step()
                                                       .or_constant(1.)
                                                       .or_variational(),
                                                   Constant(1.)}}};
  }
};

/**
 * @brief Time derivative of split Cahn-Hilliard: blocks c_0..c_{n-1}, mu_0..mu_{n-1}, the
 * unknown of c_i being its rate dc_i/dt. The equation of mu_i holds A(c_i) dc_i/dt (ExplicitTime,
 * ID 0, of the block mu_i, equal to 1 if not given); the equations of c_i hold no term.
 */
struct SplitTimeDerivative {
  static constexpr const char* name = "SplitTimeDerivative";
  static constexpr bool uses_gradients = false;

  /// Pairs (row, variable) of the explicit schemes: the row mu_i holds dc_i/dt
  static std::vector<std::pair<int, int>> time_derivative_map(const Blocks& blocks) {
    const int n = blocks.nb() / 2;
    std::vector<std::pair<int, int>> map;
    for (int i = 0; i < n; ++i) map.emplace_back(n + i, i);
    return map;
  }

  static auto system(const Blocks& blocks) {
    MFEM_VERIFY(blocks.nb() % 2 == 0,
                "Error in SplitTimeDerivative: an even number of blocks (c_i, mu_i) is expected.");
    const int n = blocks.nb() / 2;
    const Family c = blocks.range(0, n);
    const Family mu = blocks.range(n, 2 * n);
    return System{Equations<Rate>{
        .rows = mu,
        .fields = {Current(c)},
        .coefficients = {Coefficient(GlossaryType::ExplicitTime)
                             .of_variable(c)
                             .at_end_of_step()
                             .or_constant(1.),
                         Constant(1.)}}};
  }
};

template <class VARS>
using TimeDerivativeIntegrator = PointIntegrator<VARS, TimeDerivative>;
template <class VARS>
using HeatTimeIntegrator = PointIntegrator<VARS, HeatTime>;
template <class VARS>
using MassTimeIntegrator = PointIntegrator<VARS, MassTime>;
template <class VARS>
using GrandPotentialTimeIntegrator = PointIntegrator<VARS, GrandPotentialTime>;
template <class VARS>
using RelaxationTimeIntegrator = PointIntegrator<VARS, RelaxationTime>;
template <class VARS>
using RelaxationTimeVariationalIntegrator = PointIntegrator<VARS, RelaxationTimeVariational>;
template <class VARS>
using SplitTimeDerivativeIntegrator = PointIntegrator<VARS, SplitTimeDerivative>;

}  // namespace physics
