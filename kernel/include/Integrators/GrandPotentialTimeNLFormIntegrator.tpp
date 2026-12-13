/**
 * @file GrandPotentialTimeNLFormIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @brief VF of the time derivative of the grand-potential model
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

#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include "Coefficients/AxiCylindricalCoefficient.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Integrators/TimeNLFormIntegrator.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Construct a new GrandPotentialTimeNLFormIntegrator object.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param u_old        Vector of previous-time-step solution fields.
 * @param params       Parameters of the integrator ("species_number").
 * @param auxvars      Auxiliary variables required by the integrator.
 * @param coefficients List of coefficients (Glossary::GrandPotential of block 0).
 */
template <class VARS>
GrandPotentialTimeNLFormIntegrator<VARS>::GrandPotentialTimeNLFormIntegrator(
    Geometry geometry, const double time_step, const std::vector<mfem::ParGridFunction>& u_old,
    const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
    std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients)
    : TimeNLFormIntegrator<VARS>(geometry, time_step, u_old, aux_old, params, auxvars,
                                 coefficients) {
  this->integrator_name_ = "GrandPotentialTime";
}

/**
 * @brief Retrieve the grand potential omega: coefficient of type GlossaryType::GrandPotential of
 * block 0, implicit, with all the blocks as variables. An explicit copy evaluates it at u_old.
 *
 * @remark omega must be implicit: with a semi-implicit omega, rho_s at the end of a step would
 * differ from rho_s at u_old of the next step, and the inventory would not be conserved.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void GrandPotentialTimeNLFormIntegrator<VARS>::get_coefficients() {
  // Block 0 only: check_coefficient_types would require the coefficient for every block
  this->omega_ = this->get_coefficient(0, GlossaryType::GrandPotential, 0);
  MFEM_VERIFY(this->omega_.has_value(),
              "GrandPotentialTime: coefficient 'GrandPotential' expected for block 0.");
  MFEM_VERIFY(this->omega_->is_implicit(),
              "GrandPotentialTime: the coefficient 'GrandPotential' must be implicit.");

  this->omega_old_ = *this->omega_;
  this->omega_old_->set_scheme(Scheme::Explicit);
}

/**
 * @brief Initialize the GrandPotentialTime integrator.
 *
 * 1. Reads the number of species ("species_number"): the last species_number blocks are the
 *    chemical potentials, the first ones the order parameters.
 * 2. Checks that the time scheme is implicit Euler.
 * 3. Retrieves the grand potential and its explicit copy (get_coefficients).
 * 4. Declares their evaluation at all the quadrature points of the local mesh:
 *    - omega at the end of the step: first derivatives (rho_s) for the residual, second
 *      derivatives (d rho_s / du_j) for the Jacobian;
 *    - omega at u_old: first derivatives (rho_s at u_old) for the residual only.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void GrandPotentialTimeNLFormIntegrator<VARS>::init() {
  const int nb_blk = static_cast<int>(this->nb_blk_);
  this->species_number_ = this->params_.template get_param_value<int>("species_number");
  MFEM_VERIFY(this->species_number_ >= 1 && this->species_number_ < nb_blk,
              "GrandPotentialTime: 'species_number' must be between 1 and the number of blocks "
              "minus one.");
  this->first_species_blk_ = nb_blk - this->species_number_;

  // Conservative form: (rho(u_old + dt k) - rho(u_old)) / dt with implicit Euler,
  // (rho(u_old + dt k) - rho*) / dt with BDF2 (multistep history, dt = beta dt_n). With SDIRK,
  // u_old is not the previous state and the form is neither conservative nor of the scheme order.
  // |dt|: the integrator is also built at the initialization, with the time step of
  // TimeDiscretization (-1 if given by a time-step function)
  const double dt = this->time_step_;
  const bool bdf2 = this->multistep_history_.has_value();
  MFEM_VERIFY(bdf2 || std::abs(dt - this->get_physical_time_step()) <= 1.e-12 * std::abs(dt),
              "GrandPotentialTime: implicit Euler or BDF2 only.");
  if (bdf2) {
    const auto& history = *this->multistep_history_;
    MFEM_VERIFY(history.u_n.size() == this->nb_blk_ && history.u_nm1.size() == this->nb_blk_,
                "GrandPotentialTime: multistep history inconsistent with the blocks.");
    this->rho_star_.assign(static_cast<std::size_t>(history.u_n[0].ParFESpace()->GetNE()), {});
  }

  this->get_coefficients();

  const int nb_variables = this->omega_->batch_nb_variables();
  MFEM_VERIFY(nb_variables == 0 || nb_variables == nb_blk,
              "GrandPotentialTime: the coefficient 'GrandPotential' must have the "
                  << nb_blk << " blocks as variables (" << nb_variables << " given).");

  for (std::size_t i = 0; i < this->aux_infos_.size(); ++i) {
    this->vaux_gf_.emplace_back(std::move(this->aux_gf_[i]));
  }

  const unsigned int first = SlothNLBase::CoefFirstDerivative;
  const unsigned int second = SlothNLBase::CoefSecondDerivative;
  const auto end_of_step = SlothNLBase::ValuesAt::EndOfStep;
  this->prepare_on_mesh(*this->omega_, 0, first, second, this->vaux_gf_, end_of_step);
  // rho_s(u_old): implicit Euler only (BDF2: rho*, see rho_star)
  if (!bdf2) {
    this->prepare_on_mesh(*this->omega_old_, 0, first, 0u, this->vaux_gf_, end_of_step);
  }
}

/**
 * @brief BDF2: rho*_s = a rho_s(u^n) - b rho_s(u^{n-1}) at the integration points of the element,
 * computed at the first assembly of the element in the step and kept for the Newton iterations.
 *
 * @remark Called before prepare_element_values: the evaluation at u^n and u^{n-1} invalidates its
 * tables (see eval_coefficient_with_dofs).
 *
 * @return rho* at point q for species s: [q species_number + s]
 */
template <class VARS>
const std::vector<double>& GrandPotentialTimeNLFormIntegrator<VARS>::rho_star(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir) {
  const auto elem = static_cast<std::size_t>(Tr.ElementNo);
  MFEM_VERIFY(elem < this->rho_star_.size(), "GrandPotentialTime: element out of the mesh.");
  std::vector<double>& values = this->rho_star_[elem];
  if (!values.empty()) return values;

  const auto& history = *this->multistep_history_;
  const auto np = static_cast<std::size_t>(ir.GetNPoints());
  values.assign(np * static_cast<std::size_t>(this->species_number_), 0.);
  this->add_rho_at_state(history.u_n, history.a, el, Tr, ir, values);
  this->add_rho_at_state(history.u_nm1, -history.b, el, Tr, ir, values);
  return values;
}

/**
 * @brief rho += factor rho_s(state) at the integration points of the element, rho_s being
 * -d omega / d mu_s evaluated with the explicit copy of omega and the element dofs of the state
 * (as mfem::BlockNonlinearForm).
 */
template <class VARS>
void GrandPotentialTimeNLFormIntegrator<VARS>::add_rho_at_state(
    const std::vector<mfem::ParGridFunction>& state, const double factor,
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir, std::vector<double>& rho) {
  const int num_blocks = el.Size();
  this->state_dofs_.resize(static_cast<std::size_t>(num_blocks));
  mfem::Array<const mfem::Vector*> elfun(num_blocks);
  mfem::DofTransformation doftrans;
  for (int blk = 0; blk < num_blocks; ++blk) {
    const auto ublk = static_cast<std::size_t>(blk);
    const mfem::ParGridFunction& gf = state[ublk];
    mfem::Vector& dofs = this->state_dofs_[ublk];
    gf.ParFESpace()->GetElementVDofs(Tr.ElementNo, this->state_vdofs_, doftrans);
    gf.GetSubVector(this->state_vdofs_, dofs);
    doftrans.InvTransformPrimal(dofs);
    elfun[blk] = &dofs;
  }

  // derivative of the explicit copy: energy_derivative (derivative returns zero)
  this->eval_coefficient_with_dofs(*this->omega_old_, 0, SlothNLBase::CoefFirstDerivative, *el[0],
                                   Tr, ir, elfun, this->vaux_gf_, this->omega_state_at_points_);
  const auto ns = static_cast<std::size_t>(this->species_number_);
  for (int q = 0; q < ir.GetNPoints(); ++q) {
    for (int s = 0; s < this->species_number_; ++s) {
      const double rho_s = -this->omega_state_at_points_.energy_derivative(
          q, this->first_species_blk_ + s);
      rho[static_cast<std::size_t>(q) * ns + static_cast<std::size_t>(s)] += factor * rho_s;
    }
  }
}

/**
 * @brief Shape functions of each block at the integration point ip (shapes_), and weight of the
 * point (with the axisymmetric factor if any).
 */
template <class VARS>
double GrandPotentialTimeNLFormIntegrator<VARS>::shapes_at_point(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationPoint& ip) {
  const int num_blocks = el.Size();
  this->shapes_.resize(static_cast<std::size_t>(num_blocks));
  for (int blk = 0; blk < num_blocks; ++blk) {
    auto& shape = this->shapes_[static_cast<std::size_t>(blk)];
    shape.SetSize(el[blk]->GetDof());
    el[blk]->CalcShape(ip, shape);
  }
  this->set_int_point(Tr, ip);

  double weight = ip.weight * Tr.Weight();
  if (this->isAxisymmetric()) {
    weight *= AxiCylindricalCoefficient().Eval(Tr, ip);
  }
  return weight;
}

/**
 * @brief Element residual, with k = du/dt the unknown and u = u_old + dt k:
 *   - order parameter blk: (k_blk, psi);
 *   - species blk: ((rho_s(u) - rho_s(u_old)) / dt, psi), rho_s = -d omega / d u_blk, rho_s(u_old)
 *     being replaced by rho*_s with BDF2 (see rho_star).
 *
 * @remark omega is evaluated once per element with the integration rule of block 0: all the
 * blocks share the same finite element (checked).
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void GrandPotentialTimeNLFormIntegrator<VARS>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  MFEM_VERIFY(this->same_finite_elements(el),
              "GrandPotentialTime: all the blocks must share the same finite element.");
  const int num_blocks = el.Size();
  const mfem::IntegrationRule& ir = this->integration_rule(*el[0], Tr);
  // BDF2: rho* before prepare_element_values (its evaluation invalidates the element tables)
  const bool bdf2 = this->multistep_history_.has_value();
  const std::vector<double>* rho_star_elem = bdf2 ? &this->rho_star(el, Tr, ir) : nullptr;
  if (!this->values_prepared_on_mesh(Tr.ElementNo, ir)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir);
  }

  // rho_s at the end of the step and, with implicit Euler, at u_old: first derivatives of omega
  const unsigned int first = SlothNLBase::CoefFirstDerivative;
  const auto end_of_step = SlothNLBase::ValuesAt::EndOfStep;
  this->eval_coefficient_at_points(*this->omega_, 0, first, *el[0], Tr, ir, elfun, this->vaux_gf_,
                                   this->omega_at_points_, end_of_step);
  if (!bdf2) {
    this->eval_coefficient_at_points(*this->omega_old_, 0, first, *el[0], Tr, ir, elfun,
                                     this->vaux_gf_, this->omega_old_at_points_, end_of_step);
  }

  for (int blk = 0; blk < num_blocks; ++blk) {
    elvect[blk]->SetSize(el[blk]->GetDof());
    *elvect[blk] = 0.;
  }

  const double dt = this->time_step_;
  for (int i = 0; i < ir.GetNPoints(); i++) {
    const double weight = this->shapes_at_point(el, Tr, ir.IntPoint(i));
    for (int blk = 0; blk < num_blocks; ++blk) {
      const mfem::Vector& psi = this->shapes_[static_cast<std::size_t>(blk)];
      double rate = 0.;
      if (blk < this->first_species_blk_) {
        rate = *elfun[blk] * psi;
      } else {
        // derivative of the explicit copy: energy_derivative (derivative returns zero)
        const double rho = -this->omega_at_points_.derivative(i, blk);
        const double rho_old =
            bdf2 ? (*rho_star_elem)[static_cast<std::size_t>(i * this->species_number_ + blk -
                                                              this->first_species_blk_)]
                 : -this->omega_old_at_points_.energy_derivative(i, blk);
        rate = (rho - rho_old) / dt;
      }
      elvect[blk]->Add(rate * weight, psi);
    }
  }
}

/**
 * @brief Element Jacobian with respect to k (du/dk = dt):
 *   - order parameter blk: (psi_j, psi_i) on the diagonal block;
 *   - species blk, block j: (d rho_s / du_j psi_j, psi_i) = -(d2 omega / du_blk du_j psi_j, psi_i),
 *     at the end of the step (no factor dt).
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void GrandPotentialTimeNLFormIntegrator<VARS>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun,
    const mfem::Array2D<mfem::DenseMatrix*>& elmats) {
  MFEM_VERIFY(this->same_finite_elements(el),
              "GrandPotentialTime: all the blocks must share the same finite element.");
  const int num_blocks = el.Size();
  const mfem::IntegrationRule& ir = this->integration_rule(*el[0], Tr);
  if (!this->values_prepared_on_mesh(Tr.ElementNo, ir)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir);
  }

  // d rho_s / du_j at the end of the step: second derivatives of omega
  this->eval_coefficient_at_points(*this->omega_, 0, SlothNLBase::CoefSecondDerivative, *el[0], Tr,
                                   ir, elfun, this->vaux_gf_, this->omega_at_points_,
                                   SlothNLBase::ValuesAt::EndOfStep);

  for (int blk = 0; blk < num_blocks; ++blk) {
    for (int jblk = 0; jblk < num_blocks; ++jblk) {
      elmats(blk, jblk)->SetSize(el[blk]->GetDof(), el[jblk]->GetDof());
      *elmats(blk, jblk) = 0.0;
    }
  }

  for (int i = 0; i < ir.GetNPoints(); i++) {
    const double weight = this->shapes_at_point(el, Tr, ir.IntPoint(i));
    for (int blk = 0; blk < num_blocks; ++blk) {
      const mfem::Vector& psi = this->shapes_[static_cast<std::size_t>(blk)];
      if (blk < this->first_species_blk_) {
        mfem::AddMult_a_VVt(weight, psi, *elmats(blk, blk));
        continue;
      }
      for (int jblk = 0; jblk < num_blocks; ++jblk) {
        const double drho = -this->omega_at_points_.second_derivative(i, blk, jblk);
        if (drho == 0.0) continue;
        if (jblk == blk) {
          mfem::AddMult_a_VVt(drho * weight, psi, *elmats(blk, blk));
        } else {
          mfem::AddMult_a_VWt(drho * weight, psi, this->shapes_[static_cast<std::size_t>(jblk)],
                              *elmats(blk, jblk));
        }
      }
    }
  }
}
