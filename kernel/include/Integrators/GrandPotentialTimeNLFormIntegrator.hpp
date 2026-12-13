/**
 * @file GrandPotentialTimeNLFormIntegrator.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @brief VF of the time derivative of the grand-potential model: d eta/dt for the order
 *        parameters and d rho_s/dt (conservative form) for the chemical potentials
 * @version 0.1
 * @date 2026-12-09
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

#include <optional>
#include <string>
#include <vector>

#include "Coefficients/Coefficient.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Integrators/TimeNLFormIntegrator.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Time derivative of the grand-potential model.
 *
 * Blocks: order parameters eta_1..eta_p, then chemical potentials mu_1..mu_s, with
 * s = "species_number" (parameter of the integrator). The unknown is k = du/dt and the value
 * at the end of the step is u = u_old + dt k (see TimeNLFormIntegrator). Residuals:
 *   - order parameter i: (k_i, psi);
 *   - species s: ((rho_s(u) - rho_s(u_old)) / dt, psi), rho_s = -d omega / d mu_s.
 * Jacobian with respect to k: identity on the order parameters, d rho_s / du_j at the end of
 * the step on the species rows (no factor dt).
 *
 * The grand potential omega is the coefficient of type GlossaryType::GrandPotential of block 0,
 * implicit, with all the blocks as variables. The integrator evaluates it at the end of the step
 * and, through an explicit copy, at u_old: rho_s(u_old) is then computed at the same quadrature
 * points, so that the species inventory is conserved exactly with implicit Euler.
 *
 * BDF2 (history given by TransientOperator, see SlothNLFormIntegrator::multistep_history_):
 * dt is beta dt_n and u_old is the extrapolation a u^n - b u^{n-1}, so that rho_s(u_old) is
 * replaced by rho*_s = a rho_s(u^n) - b rho_s(u^{n-1}), evaluated at the same quadrature points:
 *   (rho_s(u) - a rho_s(u^n) + b rho_s(u^{n-1})) / (beta dt_n).
 * Since a - b = 1, the inventory is conserved exactly. The Jacobian is unchanged.
 *
 * @remark Implicit Euler and BDF2 only (SDIRK: the stages are not conservative).
 * @remark The auxiliary fields of rho_s(u^n) and rho_s(u^{n-1}) are those given to the
 * integrator (t^n).
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
class GrandPotentialTimeNLFormIntegrator : public TimeNLFormIntegrator<VARS> {
 private:
  /// Base class of the nonlinear integrators of SLOTH
  using SlothNLBase = SlothNLFormIntegrator<VARS>;

  /// Number of species ("species_number"): the last species_number_ blocks are the chemical
  /// potentials
  int species_number_ = 0;
  /// First block of the chemical potentials (number of order parameters)
  int first_species_blk_ = 0;

  /// Grand potential at the end of the step (implicit) and at u_old (explicit copy)
  std::optional<Coefficient> omega_, omega_old_;
  /// Grand potential at the integration points of the current element
  typename SlothNLBase::CoefficientAtPoints omega_at_points_, omega_old_at_points_;

  /// BDF2: rho*_s = a rho_s(u^n) - b rho_s(u^{n-1}) at the integration points of each element
  /// (point q, species s: [q species_number + s]), computed at the first assembly of the element
  std::vector<std::vector<double>> rho_star_;
  /// Work data of add_rho_at_state
  typename SlothNLBase::CoefficientAtPoints omega_state_at_points_;
  mfem::Array<int> state_vdofs_;
  std::vector<mfem::Vector> state_dofs_;
  /// rho* at the integration points of the element (computed once per step)
  const std::vector<double>& rho_star(const mfem::Array<const mfem::FiniteElement*>& el,
                                      mfem::ElementTransformation& Tr,
                                      const mfem::IntegrationRule& ir);
  /// rho += factor rho_s(state) at the integration points of the element
  void add_rho_at_state(const std::vector<mfem::ParGridFunction>& state, const double factor,
                        const mfem::Array<const mfem::FiniteElement*>& el,
                        mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
                        std::vector<double>& rho);

  /// Shape functions of each block at the current integration point
  std::vector<mfem::Vector> shapes_;
  /// Shape functions of each block at the integration point ip, and weight of the point
  double shapes_at_point(const mfem::Array<const mfem::FiniteElement*>& el,
                         mfem::ElementTransformation& Tr, const mfem::IntegrationPoint& ip);

 protected:
  void get_coefficients() override;

 public:
  GrandPotentialTimeNLFormIntegrator(Geometry geometry, const double time_step,
                                     const std::vector<mfem::ParGridFunction>& u_old,
                                     const std::vector<mfem::ParGridFunction>& aux_old,
                                     const Parameters& params, std::vector<VARS*> auxvars,
                                     const std::vector<Coefficients>& coefficients);

  void init() override;

  void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el,
                             mfem::ElementTransformation& Tr,
                             const mfem::Array<const mfem::Vector*>& elfun,
                             const mfem::Array<mfem::Vector*>& elvect) override;

  void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                           mfem::ElementTransformation& Tr,
                           const mfem::Array<const mfem::Vector*>& elfun,
                           const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;
};

#include "Integrators/GrandPotentialTimeNLFormIntegrator.tpp"
