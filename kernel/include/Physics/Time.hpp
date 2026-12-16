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

  /// A RelaxationTime coefficient of a block is variational: not supported by the PointIntegrator
  /// (the factory keeps the former integrator in this case)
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
                "Error in RelaxationTimeDerivative: variational relaxation time not supported "
                "by the PointIntegrator.");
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
using RelaxationTimeIntegrator = PointIntegrator<VARS, RelaxationTime>;
template <class VARS>
using RelaxationTimeVariationalIntegrator = PointIntegrator<VARS, RelaxationTimeVariational>;
template <class VARS>
using SplitTimeDerivativeIntegrator = PointIntegrator<VARS, SplitTimeDerivative>;

}  // namespace physics
