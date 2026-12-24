/**
 * @file CahnHilliard.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Cahn-Hilliard written as a system of n pairs (c_i, mu_i): classic free energy
 * W(c_i) + lambda/2 |grad c_i|^2, or variational free energy f(c, grad c)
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
 * @brief Equation of the chemical potential mu_i, written on the block c_i:
 *   R(psi) = integral of (mu_i - W'(c_i)) psi - lambda grad(c_i) . grad(psi).
 * Field c: theta c + (1 - theta) c_old (theta-scheme on the gradient term; W' is evaluated by its
 * own scheme).
 */
struct CahnHilliardPotential {
  enum Field { c, mu };
  enum Coef { lambda, W };

  MFEM_HOST_DEVICE static void residual(const Point<CahnHilliardPotential>& p, WeakForm& R) {
    R.psi = p.value(mu) - p.prime(W);
    R.grad_psi = -p.coef(lambda) * p.grad(c);
  }

  /**
   * @brief Column mu: dR = integral of dmu psi;
   * column c: dR = - integral of W'' dc psi + theta lambda grad(dc) . grad(psi)
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<CahnHilliardPotential>& p,
                                        const Column<CahnHilliardPotential>& col,
                                        WeakFormDerivative& dR) {
    if (col.is(mu)) {
      dR.psi.du = 1.;
      return true;
    }
    if (!col.is(c)) return false;
    dR.psi.du = -p.second(W);
    dR.grad_psi.grad_du = -p.coef(lambda) * p.theta() * identity();
    return true;
  }
};

/**
 * @brief Equation of the concentration c_i, written on the block mu_i:
 *   R(psi) = integral of M_i(u) grad(mu_i) . grad(psi).
 */
struct CahnHilliardMobility {
  enum Field { mu };
  enum Coef { M };

  MFEM_HOST_DEVICE static void residual(const Point<CahnHilliardMobility>& p, WeakForm& R) {
    R.grad_psi = p.coef(M) * p.grad(mu);
  }

  /**
   * @brief Column mu: dR = integral of M grad(dmu) . grad(psi);
   * column of the variable of M (c_i): dR = integral of dM/dc_i dc grad(mu) . grad(psi)
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<CahnHilliardMobility>& p,
                                        const Column<CahnHilliardMobility>& col,
                                        WeakFormDerivative& dR) {
    bool nonzero = false;
    if (col.is(mu)) {
      dR.grad_psi.grad_du = p.coef(M) * identity();
      nonzero = true;
    }
    if (p.is_variable(M, col)) {
      const double dM = p.du(M, col);
      if (dM != 0.) {
        dR.grad_psi.du = dM * p.grad(mu);
        nonzero = true;
      }
    }
    return nonzero;
  }
};

/// Cahn-Hilliard with n pairs (c_i, mu_i): blocks c = [0, n), mu = [n, 2 n); n = 1 for the
/// classic (phi, mu) model
struct CahnHilliard {
  static constexpr const char* name = "CahnHilliard";
  static constexpr bool supports_theta = true;

  static auto system(const Blocks& blocks) {
    MFEM_VERIFY(blocks.nb() % 2 == 0,
                "Error in CahnHilliard: an even number of blocks (c_i, mu_i) is expected.");
    const int n = blocks.nb() / 2;
    const Family c = blocks.range(0, n);
    const Family mu = blocks.range(n, 2 * n);
    return System{
        Equations<CahnHilliardPotential>{
            .rows = c,
            .fields = {Theta(c), Current(mu)},
            .coefficients = {Coefficient(GlossaryType::Capillary).value_only(),
                             Coefficient(GlossaryType::FreeEnergy).of_variable(c).as_energy()}},
        Equations<CahnHilliardMobility>{
            .rows = mu,
            .fields = {Current(mu)},
            .coefficients = {Coefficient(GlossaryType::Mobility).of_variable(c)}}};
  }
};

/**
 * @brief Equation of the chemical potential mu_i with a variational free energy f(c, grad c) of
 * the n concentrations, written on the block c_i:
 *   R(psi) = integral of (mu_i - df/dc_i) psi - df/d(grad c_i) . grad(psi);
 * isotropic f = sum_i kappa_i/2 |grad c_i|^2 + g(c): df/d(grad c_i) = kappa_i grad(c_i).
 * Field c: theta c + (1 - theta) c_old (theta-scheme on the gradient term of an isotropic f).
 */
struct CahnHilliardVariationalPotential {
  enum Field { c, mu };

  MFEM_HOST_DEVICE static void residual(const Point<CahnHilliardVariationalPotential>& p,
                                        WeakForm& R) {
    R.psi = p.value(mu);
    if (!p.energy_is_isotropic()) {
      p.add_energy_residual(c, -1., R);
      return;
    }
    R.psi -= p.dg(c);
    R.grad_psi = -p.kappa(c) * p.grad(c);
  }

  /**
   * @brief Column mu_i: dR = integral of dmu_i psi;
   * column c_j: dR = - second derivatives of f (none for an explicit f), and for c_j = c_i and
   * an isotropic f, - integral of theta kappa_i grad(dc_i) . grad(psi)
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<CahnHilliardVariationalPotential>& p,
                                        const Column<CahnHilliardVariationalPotential>& col,
                                        WeakFormDerivative& dR) {
    if (col.is(mu)) {
      dR.psi.du = 1.;
      return true;
    }
    if (!p.is_energy_variable(col)) return false;
    const bool second = p.energy_has_second_derivatives();
    if (!p.energy_is_isotropic()) {
      if (!second) return false;
      p.add_energy_jacobian(c, col, -1., dR);
      return true;
    }
    const bool gradient_term = col.is(c);
    if (!second && !gradient_term) return false;
    if (second) dR.psi.du = -p.d2g(c, col);
    if (gradient_term) dR.grad_psi.grad_du = -p.kappa(c) * p.theta() * identity();
    return true;
  }
};

/**
 * @brief Equation of the concentration c_i with a variational free energy, written on the block
 * mu_i: R(psi) = integral of M_i(u) grad(mu_i) . grad(psi); M_i derived with respect to all the
 * blocks.
 */
struct CahnHilliardVariationalMobility {
  enum Field { mu };
  enum Coef { M };

  MFEM_HOST_DEVICE static void residual(const Point<CahnHilliardVariationalMobility>& p,
                                        WeakForm& R) {
    R.grad_psi = p.coef(M) * p.grad(mu);
  }

  /**
   * @brief Column mu_i: dR = integral of M grad(dmu) . grad(psi);
   * every column: dR = integral of dM/du du grad(mu) . grad(psi)
   */
  MFEM_HOST_DEVICE static bool jacobian(const Point<CahnHilliardVariationalMobility>& p,
                                        const Column<CahnHilliardVariationalMobility>& col,
                                        WeakFormDerivative& dR) {
    bool nonzero = false;
    if (col.is(mu)) {
      dR.grad_psi.grad_du = p.coef(M) * identity();
      nonzero = true;
    }
    const double dM = p.du(M, col);
    if (dM != 0.) {
      dR.grad_psi.du = dM * p.grad(mu);
      nonzero = true;
    }
    return nonzero;
  }
};

/// Cahn-Hilliard with n pairs (c_i, mu_i) and a variational free energy f(c, grad c) given on
/// block 0: blocks c = [0, n), mu = [n, 2 n)
struct CahnHilliardVariational {
  static constexpr const char* name = "CahnHilliard";
  static constexpr bool supports_theta = true;

  /**
   * @brief Variant of CahnHilliard: FreeEnergy of block 0 variational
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
          "Error in CahnHilliard: the variational FreeEnergy coefficient contains the "
          "gradient terms: a Capillary coefficient must not be given.");
    }
  }

  static auto system(const Blocks& blocks) {
    MFEM_VERIFY(blocks.nb() % 2 == 0,
                "Error in CahnHilliard: an even number of blocks (c_i, mu_i) is expected.");
    const int n = blocks.nb() / 2;
    const Family c = blocks.range(0, n);
    const Family mu = blocks.range(n, 2 * n);
    return System{Equations<CahnHilliardVariationalPotential>{
                      .rows = c,
                      .fields = {Theta(c), Current(mu)},
                      .energy = Variational(GlossaryType::FreeEnergy, c)},
                  Equations<CahnHilliardVariationalMobility>{
                      .rows = mu,
                      .fields = {Current(mu)},
                      .coefficients = {Coefficient(GlossaryType::Mobility).of_variable(c)}}};
  }
};

template <class VARS>
using CahnHilliardIntegrator = PointIntegrator<VARS, CahnHilliard>;
template <class VARS>
using CahnHilliardVariationalIntegrator = PointIntegrator<VARS, CahnHilliardVariational>;

}  // namespace physics
