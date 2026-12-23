/**
 * @file AllenCahn.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Allen-Cahn equations of the phases (one block per phase): classic free energy
 * W_b(phi) + lambda_b/2 |grad phi_b|^2, or variational free energy f(phi, grad phi); split
 * Allen-Cahn (phi, eta)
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

#include "Integrators/Physics/Vocabulary.hpp"

namespace physics {

/**
 * @brief Allen-Cahn equation of the phase phi_b:
 *   R(psi) = integral of M_b(phi) (W_b'(phi) psi + lambda_b grad(phi_b) . grad(psi)).
 * The phases are coupled by the coefficients (M_b and W_b may depend on all the phases).
 * Field phi: theta phi + (1 - theta) phi_old (theta-scheme on the gradient term).
 */
struct AllenCahnForce {
  enum Field { phi };
  enum Coef { M, lambda, W };

  MFEM_HOST_DEVICE static void residual(const Point<AllenCahnForce>& p, WeakForm& R) {
    R.psi = p.coef(M) * p.prime(W);
    R.grad_psi = p.coef(M) * p.coef(lambda) * p.grad(phi);
  }

  /**
   * @brief Derivative with respect to the phase of the column phi_j:
   *   dR = integral of M (W'' du psi + theta lambda grad(du) . grad(psi) [phi_j = phi])
   *        + dM/dphi_j du (W' psi + lambda grad(phi) . grad(psi))
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<AllenCahnForce>& p,
                                        const Column<AllenCahnForce>& col, WeakFormDerivative& dR) {
    if (col.is(phi)) {
      dR.grad_psi.grad_du = p.coef(M) * p.coef(lambda) * p.theta() * identity();
    }
    dR.psi.du = p.coef(M) * p.second(W, col);
    const double dM = p.du(M, col);
    if (dM != 0.) {
      dR.psi.du += dM * p.prime(W);
      dR.grad_psi.du = dM * p.coef(lambda) * p.grad(phi);
    }
    return true;
  }
};

/**
 * @brief Allen-Cahn equation of the phase phi_b with a variational free energy f(phi, grad phi)
 * of all the phases:
 *   R(psi) = integral of M_b(phi) (df/dphi_b psi + df/d(grad phi_b) . grad(psi));
 * isotropic f = sum_b kappa_b/2 |grad phi_b|^2 + g(phi): df/d(grad phi_b) = kappa_b grad(phi_b).
 * Field phi: theta phi + (1 - theta) phi_old (theta-scheme on the gradient term of an isotropic f).
 */
struct AllenCahnVariationalForce {
  enum Field { phi };
  enum Coef { M };

  MFEM_HOST_DEVICE static void residual(const Point<AllenCahnVariationalForce>& p, WeakForm& R) {
    if (!p.energy_is_isotropic()) {
      p.add_energy_residual(phi, p.coef(M), R);
      return;
    }
    R.psi = p.coef(M) * p.dg(phi);
    R.grad_psi = p.coef(M) * p.kappa(phi) * p.grad(phi);
  }

  /**
   * @brief Derivative with respect to the phase of the column phi_j: M times the second derivatives
   * of f (none for an explicit f) and, for an isotropic f and phi_j = phi, theta M kappa grad(du) .
   * grad(psi); plus dM/dphi_j du times the residual factors
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<AllenCahnVariationalForce>& p,
                                        const Column<AllenCahnVariationalForce>& col,
                                        WeakFormDerivative& dR) {
    const bool second = p.energy_has_second_derivatives();
    const double dM = p.du(M, col);
    bool nonzero = false;
    if (!p.energy_is_isotropic()) {
      if (second) {
        p.add_energy_jacobian(phi, col, p.coef(M), dR);
        nonzero = true;
      }
      if (dM != 0.) {
        WeakForm R;
        p.add_energy_residual(phi, dM, R);
        dR.psi.du += R.psi;
        dR.grad_psi.du += R.grad_psi;
        nonzero = true;
      }
      return nonzero;
    }
    if (col.is(phi)) {
      dR.grad_psi.grad_du = p.coef(M) * p.kappa(phi) * p.theta() * identity();
      nonzero = true;
    }
    if (second) {
      dR.psi.du = p.coef(M) * p.d2g(phi, col);
      nonzero = true;
    }
    if (dM != 0.) {
      dR.psi.du += dM * p.dg(phi);
      dR.grad_psi.du = dM * p.kappa(phi) * p.grad(phi);
      nonzero = true;
    }
    return nonzero;
  }
};

/// Allen-Cahn of the phases (one block per phase), classic free energy
struct AllenCahn {
  static constexpr const char* name = "AllenCahn";
  static constexpr bool supports_theta = true;

  static auto system(const Blocks& blocks) {
    const Family phi = blocks.all();
    return System{Equations<AllenCahnForce>{
        .rows = phi,
        .fields = {Theta(phi)},
        .coefficients = {Coefficient(GlossaryType::Mobility).of_variable(phi),
                         Coefficient(GlossaryType::Capillary).of_variable(phi).value_only(),
                         Coefficient(GlossaryType::FreeEnergy).of_variable(phi).as_energy()}}};
  }
};

/// Allen-Cahn of the phases with a variational free energy f(phi, grad phi) of all the phases,
/// given on block 0
struct AllenCahnVariational {
  static constexpr const char* name = "AllenCahn";
  static constexpr bool supports_theta = true;

  /**
   * @brief Variant of AllenCahn: FreeEnergy of block 0 variational
   */
  static bool applies(const std::vector<Coefficients>& coefficients) {
    const ::Coefficient* f = find_coefficient(coefficients, 0, GlossaryType::FreeEnergy);
    return f != nullptr && f->is_variational();
  }

  /**
   * @brief The variational free energy contains the gradient terms: no Capillary coefficient
   */
  static void check(const std::vector<Coefficients>& coefficients) {
    for (std::size_t b = 0; b < coefficients.size(); ++b) {
      MFEM_VERIFY(
          find_coefficient(coefficients, static_cast<int>(b), GlossaryType::Capillary) == nullptr,
          "Error in AllenCahn: the variational FreeEnergy coefficient contains the gradient "
          "terms: a Capillary coefficient must not be given.");
    }
  }

  static auto system(const Blocks& blocks) {
    const Family phi = blocks.all();
    return System{Equations<AllenCahnVariationalForce>{
        .rows = phi,
        .fields = {Theta(phi)},
        .coefficients = {Coefficient(GlossaryType::Mobility).of_variable(phi)},
        .energy = Variational(GlossaryType::FreeEnergy, phi)}};
  }
};

/**
 * @brief Split Allen-Cahn (phi, eta), equation of eta written on the block phi:
 *   R(psi) = integral of (eta + W'(phi)) psi + lambda grad(phi) . grad(psi).
 */
struct SplitAllenCahnPhase {
  enum Field { phi, eta };
  enum Coef { lambda, W };

  MFEM_HOST_DEVICE static void residual(const Point<SplitAllenCahnPhase>& p, WeakForm& R) {
    R.psi = p.value(eta) + p.prime(W);
    R.grad_psi = p.coef(lambda) * p.grad(phi);
  }

  /**
   * @brief Column eta: dR = integral of deta psi;
   * column phi: dR = integral of W'' dphi psi + lambda grad(dphi) . grad(psi)
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<SplitAllenCahnPhase>& p,
                                        const Column<SplitAllenCahnPhase>& col,
                                        WeakFormDerivative& dR) {
    if (col.is(eta)) {
      dR.psi.du = 1.;
      return true;
    }
    if (!col.is(phi)) return false;
    dR.psi.du = p.second(W);
    dR.grad_psi.grad_du = p.coef(lambda) * identity();
    return true;
  }
};

/**
 * @brief Split Allen-Cahn (phi, eta), equation of phi written on the block eta:
 *   R(psi) = - integral of M eta psi (M not derived in the Jacobian).
 */
struct SplitAllenCahnMobility {
  enum Field { eta };
  enum Coef { M };

  MFEM_HOST_DEVICE static void residual(const Point<SplitAllenCahnMobility>& p, WeakForm& R) {
    R.psi = -p.coef(M) * p.value(eta);
  }

  /**
   * @brief Column eta: dR = - integral of M deta psi
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<SplitAllenCahnMobility>& p,
                                        const Column<SplitAllenCahnMobility>& col,
                                        WeakFormDerivative& dR) {
    if (!col.is(eta)) return false;
    dR.psi.du = -p.coef(M);
    return true;
  }
};

/// Split Allen-Cahn: blocks phi (0) and eta (1); no theta-scheme
struct SplitAllenCahn {
  static constexpr const char* name = "SplitAllenCahn";

  static auto system(const Blocks& blocks) {
    MFEM_VERIFY(blocks.nb() == 2, "Error in SplitAllenCahn: two blocks (phi, eta) are expected.");
    const Family phi = blocks.range(0, 1);
    const Family eta = blocks.range(1, 2);
    return System{
        Equations<SplitAllenCahnPhase>{
            .rows = phi,
            .fields = {Current(phi), Current(eta)},
            .coefficients = {Coefficient(GlossaryType::Capillary).value_only(),
                             Coefficient(GlossaryType::FreeEnergy).of_variable(phi).as_energy()}},
        Equations<SplitAllenCahnMobility>{
            .rows = eta,
            .fields = {Current(eta)},
            .coefficients = {Coefficient(GlossaryType::Mobility).of_variable(phi).value_only()}}};
  }
};

template <class VARS>
using AllenCahnIntegrator = PointIntegrator<VARS, AllenCahn>;
template <class VARS>
using AllenCahnVariationalIntegrator = PointIntegrator<VARS, AllenCahnVariational>;
template <class VARS>
using SplitAllenCahnIntegrator = PointIntegrator<VARS, SplitAllenCahn>;

}  // namespace physics
