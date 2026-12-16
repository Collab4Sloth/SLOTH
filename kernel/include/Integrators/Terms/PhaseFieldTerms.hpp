/**
 * @file PhaseFieldTerms.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Terms of the phase-field integrators (Allen-Cahn, Cahn-Hilliard) at an integration point
 * @version 0.1
 * @date 2026-12-08
 *
 * Copyright CEA (C) 2026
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

#include "Coefficients/VariationalAtPoints.hpp"
#include "Integrators/PointTerms.hpp"

//////////////////////////////////////////////////////////////////////////////
// Allen-Cahn
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Allen-Cahn equations of the blocks b (all the blocks in one pass):
 *   R_b(psi) = integral of M_b(u) (W_b'(u) psi + lambda_b grad(u_b) . grad(psi)),
 * or with a variational free energy f(u, grad u) which is not isotropic
 *   R_b(psi) = integral of M_b(u) (df/du_b psi + df/d(grad u_b) . grad(psi)).
 * Interpolated fields: u_b (field b, theta u_b + (1 - theta) u_b_old in the gradient term).
 */
struct AllenCahnTerm {
  PointCoefficients M;       ///< mobility M_b(u)
  PointCoefficients lambda;  ///< capillary coefficient lambda_b (classic free energy)
  PointCoefficients W;       ///< free energy W_b(u) (classic free energy)
  const VariationalAtPoints* variational;  ///< variational free energy (nullptr: classic)
  int nb;                                  ///< number of blocks
  double theta;  ///< weight of the theta-scheme on the gradient term
  // Isotropic variational free energy kappa_b/2 |grad u_b|^2 + g(u) (nullptr if not computed)
  const double* kappa = nullptr;     ///< kappa_b at the points: [q nb + b]
  const double* dg = nullptr;        ///< dg/du_b at the points: [q nb + b]
  const double* d2g = nullptr;       ///< d2g/du_b du_j at the points: [(q nb + b) nb + j]

  AllenCahnTerm(const std::vector<CoefficientAtPoints>& mobility,
                const std::vector<CoefficientAtPoints>& capillary,
                const std::vector<CoefficientAtPoints>& energy,
                const VariationalAtPoints* variational_, const int nb_, const double theta_)
      : M{mobility}, lambda{capillary}, W{energy}, variational(variational_), nb(nb_),
        theta(theta_) {
    if (variational == nullptr) return;
    dg = variational->df_dvar.HostRead();
    if (variational->with_second_derivatives) d2g = variational->d2f_dvar2.HostRead();
    if (variational->isotropic) kappa = variational->kappa.HostRead();
  }

  /// Variational free energy which is not isotropic
  bool generic() const { return variational != nullptr && !variational->isotropic; }
  /// Second derivatives of the free energy available (classic, or variational not explicit)
  bool with_second() const { return variational == nullptr || d2g != nullptr; }
  /// Capillary coefficient lambda_b (classic) or kappa_b (isotropic variational)
  double capillary(const QuadraturePoint& p, const int b) const {
    return kappa != nullptr ? kappa[p.q * nb + b] : lambda[b](p);
  }
  /// W_b'(u) (classic) or dg/du_b (isotropic variational)
  double W_prime(const QuadraturePoint& p, const int b) const {
    return dg != nullptr ? dg[p.q * nb + b] : W[b].prime(p);
  }
  /// d2W_b/du_b du_j (classic) or d2g/du_b du_j (isotropic variational)
  double W_second(const QuadraturePoint& p, const int b, const int j) const {
    return d2g != nullptr ? d2g[(p.q * nb + b) * nb + j] : W[b].second(p, j);
  }

  void residual(const QuadraturePoint& p, const int b, WeakForm& R) const {
    if (generic()) {
      variational_residual(*variational, p.q, b, M[b](p), R);
      return;
    }
    R.psi = M[b](p) * W_prime(p, b);
    R.grad_psi = M[b](p) * capillary(p, b) * p.grad(b);
  }

  /// Derivative of R_b with respect to u_j:
  ///   dR_b = integral of M_b (W_b'' du psi + theta lambda_b grad(du) . grad(psi) [j = b])
  ///          + dM_b/du_j du (W_b' psi + lambda_b grad(u_b) . grad(psi))
  bool jacobian(const QuadraturePoint& p, const int b, const int j, WeakFormDerivative& dR) const {
    const double dM = M[b].du(p, j);
    bool nonzero = false;
    if (generic()) {
      if (with_second()) {
        variational_jacobian(*variational, p.q, b, j, M[b](p), dR);
        nonzero = true;
      }
      if (dM != 0.0) {
        WeakForm R;
        variational_residual(*variational, p.q, b, dM, R);
        dR.psi.du += R.psi;
        dR.grad_psi.du += R.grad_psi;
        nonzero = true;
      }
      return nonzero;
    }
    if (j == b) {
      dR.grad_psi.grad_du = M[b](p) * capillary(p, b) * theta * identity();
      nonzero = true;
    }
    if (with_second()) {
      dR.psi.du = M[b](p) * W_second(p, b, j);
      nonzero = true;
    }
    if (dM != 0.0) {
      dR.psi.du += dM * W_prime(p, b);
      dR.grad_psi.du = dM * capillary(p, b) * p.grad(b);
      nonzero = true;
    }
    return nonzero;
  }
};

/**
 * @brief Split Allen-Cahn (phi, eta), equation of phi:
 *   R(psi) = integral of (eta + W'(phi)) psi + lambda grad(phi) . grad(psi).
 * Interpolated fields: phi, eta (blocks phi, eta).
 */
struct BlockAllenCahnPhaseTerm {
  static constexpr int phi = 0;  ///< field and block of phi
  static constexpr int eta = 1;  ///< field and block of eta

  PointCoefficient lambda;  ///< capillary coefficient
  PointCoefficient W;       ///< free energy W(phi)

  void residual(const QuadraturePoint& p, WeakForm& R) const {
    R.psi = p.value(eta) + W.prime(p);
    R.grad_psi = lambda(p) * p.grad(phi);
  }

  /// Column phi: dR = integral of W'' dphi psi + lambda grad(dphi) . grad(psi);
  /// column eta: dR = integral of deta psi
  bool jacobian(const QuadraturePoint& p, const int j, WeakFormDerivative& dR) const {
    if (j == eta) {
      dR.psi.du = 1.;
      return true;
    }
    dR.psi.du = W.second(p);
    dR.grad_psi.grad_du = lambda(p) * identity();
    return true;
  }
};

/**
 * @brief Split Allen-Cahn (phi, eta), equation of eta:
 *   R(psi) = - integral of M eta psi.
 * Interpolated field: eta (block 1). The mobility is not derived with respect to phi.
 */
struct BlockAllenCahnMobilityTerm {
  static constexpr int eta = 0;        ///< interpolated field
  static constexpr int eta_block = 1;  ///< block of eta

  PointCoefficient M;  ///< mobility

  void residual(const QuadraturePoint& p, WeakForm& R) const { R.psi = -M(p) * p.value(eta); }

  /// Column eta: dR = - integral of M deta psi
  bool jacobian(const QuadraturePoint& p, const int j, WeakFormDerivative& dR) const {
    if (j != eta_block) return false;
    dR.psi.du = -M(p);
    return true;
  }
};

//////////////////////////////////////////////////////////////////////////////
// Cahn-Hilliard
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Cahn-Hilliard (phi, mu), equation of mu written on the block phi:
 *   R(psi) = integral of (mu - W'(phi)) psi - lambda grad(phi) . grad(psi).
 * Interpolated fields: phi (theta phi + (1 - theta) phi_old in the gradient term), mu (blocks
 * phi, mu).
 */
struct CahnHilliardPotentialTerm {
  static constexpr int phi = 0;  ///< field and block of phi
  static constexpr int mu = 1;   ///< field and block of mu

  PointCoefficient lambda;  ///< capillary coefficient
  PointCoefficient W;       ///< free energy W(phi)
  double theta;             ///< weight of the theta-scheme on the gradient term

  void residual(const QuadraturePoint& p, WeakForm& R) const {
    R.psi = p.value(mu) - W.prime(p);
    R.grad_psi = -lambda(p) * p.grad(phi);
  }

  /// Column phi: dR = - integral of W'' dphi psi + theta lambda grad(dphi) . grad(psi);
  /// column mu: dR = integral of dmu psi
  bool jacobian(const QuadraturePoint& p, const int j, WeakFormDerivative& dR) const {
    if (j == mu) {
      dR.psi.du = 1.;
      return true;
    }
    dR.psi.du = -W.second(p);
    dR.grad_psi.grad_du = -lambda(p) * theta * identity();
    return true;
  }
};

/**
 * @brief Cahn-Hilliard with a variational free energy f(c, grad c) of n concentrations,
 * equation of mu_i written on the block c_i:
 *   R(psi) = integral of (mu_i - df/dc_i) psi - df/d(grad c_i) . grad(psi),
 * isotropic f = sum_i kappa_i/2 |grad c_i|^2 + g(c): df/d(grad c_i) = kappa_i grad(c_i).
 * Interpolated fields: c_i (theta c_i + (1 - theta) c_i_old in the gradient term), mu_i (blocks
 * c_i = i, mu_i = n + i).
 */
struct CahnHilliardVariationalPotentialTerm {
  static constexpr int c = 0;   ///< interpolated field: concentration c_i
  static constexpr int mu = 1;  ///< interpolated field: chemical potential mu_i

  const VariationalAtPoints& variational;  ///< derivatives of the free energy
  int i;                                   ///< concentration (block c_i)
  int n;                                   ///< number of concentrations
  double theta;  ///< weight of the theta-scheme on the gradient term
  // Isotropic free energy (nullptr if not computed)
  const double* kappa = nullptr;  ///< kappa_i at the points: [q n + i]
  const double* dg = nullptr;     ///< dg/dc_i at the points: [q n + i]
  const double* d2g = nullptr;    ///< d2g/dc_i dc_j at the points: [(q n + i) n + j]

  CahnHilliardVariationalPotentialTerm(const VariationalAtPoints& variational_, const int i_,
                                       const int n_, const double theta_)
      : variational(variational_), i(i_), n(n_), theta(theta_) {
    if (!variational.isotropic) return;
    kappa = variational.kappa.HostRead();
    dg = variational.df_dvar.HostRead();
    if (variational.with_second_derivatives) d2g = variational.d2f_dvar2.HostRead();
  }

  bool generic() const { return !variational.isotropic; }

  void residual(const QuadraturePoint& p, WeakForm& R) const {
    R.psi = p.value(mu);
    if (generic()) {
      variational_residual(variational, p.q, i, -1., R);
      return;
    }
    R.psi -= dg[p.q * n + i];
    R.grad_psi = -kappa[p.q * n + i] * p.grad(c);
  }

  /// Column c_j: dR = - integral of d2f/dc_i dc_j dc_j psi (none for an explicit f), and for
  /// j = i and an isotropic f, - integral of theta kappa_i grad(dc_i) . grad(psi);
  /// column mu_i: dR = integral of dmu_i psi
  bool jacobian(const QuadraturePoint& p, const int j, WeakFormDerivative& dR) const {
    if (j == n + i) {
      dR.psi.du = 1.;
      return true;
    }
    if (j >= n) return false;
    const bool second = variational.with_second_derivatives;
    if (generic()) {
      if (!second) return false;
      variational_jacobian(variational, p.q, i, j, -1., dR);
      return true;
    }
    const bool gradient_term = j == i;
    if (!second && !gradient_term) return false;
    if (second) dR.psi.du = -d2g[(p.q * n + i) * n + j];
    if (gradient_term) dR.grad_psi.grad_du = -kappa[p.q * n + i] * theta * identity();
    return true;
  }
};

/**
 * @brief Cahn-Hilliard, equation of c_i written on the block mu_i:
 *   R(psi) = integral of M_i(u) grad(mu_i) . grad(psi).
 * Interpolated field: mu_i. M_i is derived with respect to the blocks j < derived_blocks.
 */
struct CahnHilliardMobilityTerm {
  static constexpr int mu = 0;  ///< interpolated field

  PointCoefficient M;  ///< mobility M_i(u)
  int mu_block;        ///< block of mu_i
  int derived_blocks;  ///< columns j with the derivative dM_i/du_j

  void residual(const QuadraturePoint& p, WeakForm& R) const { R.grad_psi = M(p) * p.grad(mu); }

  /// Column mu_i: dR = integral of M_i grad(dmu_i) . grad(psi);
  /// columns j < derived_blocks: dR = integral of dM_i/du_j du grad(mu_i) . grad(psi)
  bool jacobian(const QuadraturePoint& p, const int j, WeakFormDerivative& dR) const {
    bool nonzero = false;
    if (j == mu_block) {
      dR.grad_psi.grad_du = M(p) * identity();
      nonzero = true;
    }
    if (j < derived_blocks) {
      const double dM = M.du(p, j);
      if (dM != 0.0) {
        dR.grad_psi.du = dM * p.grad(mu);
        nonzero = true;
      }
    }
    return nonzero;
  }
};
