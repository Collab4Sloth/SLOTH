/**
 * @file SourceTermNLFormIntegrator.tpp
 * @author Tom Schnetz (tom.schnetz@cea.fr)
 * @brief VF of a user-defined source term
 * @version 0.4
 * @date 2026-10-16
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
#include <algorithm>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

#include "Integrators/SlothNLFormIntegrator.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Construct a new SourceTermNLFormIntegrator object.
 *
 * @param geometry     Geometry of the problem (Cartesian, axisymmetric, ...).
 * @param time_step    Current time step.
 * @param u_old        Vector of previous-time-step solution fields.
 * @param aux_old      Vector of previous-time-step auxiliary fields.
 * @param params       Parameters that can be used with the integrator.
 * @param auxvars      Auxiliary variables required by the integrator.
 * @param coefficients List of coefficients defining the source terms.
 */
template <class VARS>
SourceTermNLFormIntegrator<VARS>::SourceTermNLFormIntegrator(
    Geometry geometry, const double time_step, const std::vector<mfem::ParGridFunction>& u_old,
    const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
    std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients)
    : SlothNLFormIntegrator<VARS>(geometry, time_step, u_old, aux_old, params, std::move(auxvars),
                                  coefficients) {
  this->integrator_name_ = "SourceTerm";
}

/**
 * @brief Initialize the integrator: check and store the coefficients, take ownership of the
 * auxiliary grid functions.
 */
template <class VARS>
void SourceTermNLFormIntegrator<VARS>::init() {
  this->check_coefficient_types(this->expected_list_);
  this->get_coefficients();

  // reserve: avoids reallocations (and thus copies of ParGridFunction) while filling
  this->vaux_gf_.reserve(this->vaux_gf_.size() + this->aux_infos_.size());
  for (std::size_t i = 0; i < this->aux_infos_.size(); ++i) {
    this->vaux_gf_.emplace_back(std::move(this->aux_gf_[i]));
  }

  // Source terms evaluated at all the quadrature points of the local mesh before each assembly,
  // with the outputs of the residual and of the Jacobian (see source_terms_at_points)
  for (int b = 0; b < static_cast<int>(this->nb_blk_); ++b) {
    this->prepare_on_mesh(this->source_term_[b], b, SlothNLBase::CoefValue,
                          SlothNLBase::CoefFirstDerivative, this->vaux_gf_);
  }
}

/**
 * @brief Retrieve the SourceTerm coefficient (ID 0) of each block.
 *
 * Positional storage: source_term_[i] is the source term of block i. Also flags:
 *  - the source terms whose derivative can be non-zero (neither constant, explicit nor
 *    file-based), consistently with SlothNLFormIntegrator::eval_gradient_coefficient;
 *  - whether the unknowns and auxiliary fields must be evaluated (at least one non-constant
 *    source term).
 */
template <class VARS>
void SourceTermNLFormIntegrator<VARS>::get_coefficients() {
  this->has_derivative_.clear();
  this->any_derivative_ = false;
  this->needs_fields_ = false;
  for (unsigned int i = 0; i < this->nb_blk_; ++i) {
    auto coef = this->get_coefficient(i, GlossaryType::SourceTerm, 0);
    MFEM_VERIFY(coef.has_value(),
                "SourceTermNLFormIntegrator: a SourceTerm coefficient (ID 0) is required for "
                "every block (use a zero constant for blocks without source term).");
    const bool has_derivative = !coef->is_scalar() && !coef->is_explicit() && !coef->is_file();
    this->has_derivative_.push_back(has_derivative);
    this->any_derivative_ = this->any_derivative_ || has_derivative;
    this->needs_fields_ = this->needs_fields_ || !coef->is_scalar();
    this->source_term_.add(*coef);
  }
}

/**
 * @brief Integration rule shared by all blocks (exact for the highest-order block).
 */
template <class VARS>
const mfem::IntegrationRule& SourceTermNLFormIntegrator<VARS>::get_integration_rule(
    const mfem::Array<const mfem::FiniteElement*>& el, const mfem::ElementTransformation& Tr) {
  int order = 0;
  for (int b = 0; b < el.Size(); ++b) {
    order = std::max(order, el[b]->GetOrder());
  }
  return mfem::IntRules.Get(el[0]->GetGeomType(), 2 * order + Tr.OrderW());
}

/**
 * @brief Element-level setup: size the work arrays and, if needed, extract the local dofs of
 * u_old once (instead of one GridFunction::GetValue per block and integration point).
 */
template <class VARS>
void SourceTermNLFormIntegrator<VARS>::prepare_element(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr) {
  const int nb = el.Size();
  this->shape_.resize(static_cast<std::size_t>(nb));
  this->u_old_dofs_.resize(static_cast<std::size_t>(nb));
  this->u_values_.assign(static_cast<std::size_t>(2 * nb), 0.0);
  this->aux_values_.assign(this->vaux_gf_.size(), 0.0);
  for (int b = 0; b < nb; ++b) {
    this->shape_[static_cast<std::size_t>(b)].SetSize(el[b]->GetDof());
    if (this->needs_fields_) {
      this->u_old_[b].GetElementDofValues(Tr.ElementNo, this->u_old_dofs_[b]);
    }
  }
}

/**
 * @brief Evaluates the source terms point by point at the integration points of the element,
 * when the blocks have different finite elements (see source_terms_at_points): same layout as
 * source_terms_at_points (values and, for the Jacobian, derivatives with respect to the blocks).
 *
 * @param el       Array of pointers to finite elements.
 * @param Tr       Element transformation.
 * @param ir       Integration rule.
 * @param elfun    Array of local finite element solution vectors.
 * @param jacobian Derivatives (of the source terms that may depend on the unknowns) computed.
 */
template <class VARS>
void SourceTermNLFormIntegrator<VARS>::source_terms_by_point(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir, const mfem::Array<const mfem::Vector*>& elfun,
    const bool jacobian) {
  const int nb = el.Size();
  const int nip = ir.GetNPoints();
  this->source_at_points_.resize(static_cast<std::size_t>(nb));
  for (auto& f : this->source_at_points_) {
    f.nb = nb;
    f.is_explicit = false;
    f.F.assign(static_cast<std::size_t>(nip), 0.);
    f.dF.assign(jacobian ? static_cast<std::size_t>(nip * nb) : 0, 0.);
  }
  const std::span<const double> u(this->u_values_);
  const std::span<const double> aux(this->aux_values_);
  for (int q = 0; q < nip; ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    this->set_int_point(Tr, ip);
    if (this->needs_fields_) {
      for (int b = 0; b < nb; ++b) {
        mfem::Vector& shape = this->shape_[static_cast<std::size_t>(b)];
        el[b]->CalcShape(ip, shape);
        this->u_values_[static_cast<std::size_t>(b)] = (*elfun[b]) * shape;
        this->u_values_[static_cast<std::size_t>(b + nb)] = this->u_old_dofs_[b] * shape;
      }
      for (std::size_t k = 0; k < this->vaux_gf_.size(); ++k) {
        this->aux_values_[k] = this->vaux_gf_[k].GetValue(Tr, ip);
      }
    }
    for (int b = 0; b < nb; ++b) {
      CoefficientAtPoints& f = this->source_at_points_[static_cast<std::size_t>(b)];
      if (!jacobian) {
        f.F[static_cast<std::size_t>(q)] = this->eval_coefficient(this->source_term_[b], u, aux, b);
        continue;
      }
      if (!this->has_derivative_[b]) continue;
      for (int j = 0; j < nb; ++j) {
        f.dF[static_cast<std::size_t>(q * nb + j)] =
            this->eval_gradient_coefficient(this->source_term_[b], j, u, aux, b);
      }
    }
  }
}

/**
 * @brief Evaluates the source terms at all the integration points of the element, when all the
 * blocks have the same finite element (see SlothNLFormIntegrator::eval_coefficient_at_points).
 * Otherwise, nothing is done (see source_terms_by_point).
 *
 * @param el      Array of pointers to finite elements.
 * @param Tr      Element transformation.
 * @param ir      Integration rule.
 * @param elfun   Array of local finite element solution vectors.
 * @param outputs Requested outputs (see SlothNLFormIntegrator::CoefficientOutput).
 * @return true if the source terms are evaluated at the integration points (source_at_points_).
 */
template <class VARS>
bool SourceTermNLFormIntegrator<VARS>::source_terms_at_points(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir, const mfem::Array<const mfem::Vector*>& elfun,
    const unsigned int outputs) {
  if (!this->same_finite_elements(el)) {
    return false;
  }
  const int nb = el.Size();
  // {u, u_old} and auxiliary fields at the points: not needed if the source terms are prepared on
  // the mesh
  if (this->needs_fields_ && !this->values_prepared_on_mesh(Tr.ElementNo, ir)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir);
  }
  this->source_at_points_.resize(static_cast<std::size_t>(nb));
  for (int b = 0; b < nb; ++b) {
    this->eval_coefficient_at_points(this->source_term_[b], b, outputs, *el[0], Tr, ir, elfun,
                                     this->vaux_gf_,
                                     this->source_at_points_[static_cast<std::size_t>(b)]);
  }
  return true;
}

/**
 * @brief Assemble the element-level residual vector: R_i = - (f_i, psi_i).
 *
 * @param el      Array of pointers to finite elements.
 * @param Tr      Element transformation.
 * @param elfun   Array of local finite element solution vectors.
 * @param elvect  Array of vectors where the element residual contributions are stored.
 */
template <class VARS>
void SourceTermNLFormIntegrator<VARS>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  // Catch_Time_Section("SourceTermNLFormIntegrator::AssembleElementVector");
  const int nb = el.Size();
  this->prepare_element(el, Tr);

  for (int b = 0; b < nb; ++b) {
    elvect[b]->SetSize(el[b]->GetDof());
    *elvect[b] = 0.0;
  }

  const mfem::IntegrationRule& ir = get_integration_rule(el, Tr);
  this->set_theta_time();
  if (!this->source_terms_at_points(el, Tr, ir, elfun, SlothNLBase::CoefValue)) {
    this->source_terms_by_point(el, Tr, ir, elfun, false);
  }
  // - (f_b, psi)
  this->add_blocks_vector(el, Tr, ir, {elfun.GetData(), static_cast<std::size_t>(nb)},
                          SourceTermTerm{{this->source_at_points_}, this->has_derivative_}, elvect);
  this->restore_time();
}

/**
 * @brief Assemble the element-level Jacobian: J_ij = - (df_i/du_j phi_j, psi_i).
 *
 * All blocks (including off-diagonal ones) are sized and reset, so that no stale contribution
 * left by another integrator in the shared elmats can be re-assembled. Rows whose source term
 * cannot depend on the current solution are skipped; if none can, no integration is performed.
 *
 * @param el      Array of pointers to finite elements.
 * @param Tr      Element transformation.
 * @param elfun   Array of local finite element solution vectors.
 * @param elmats  Array of dense matrices where the element Jacobian contributions are stored.
 */
template <class VARS>
void SourceTermNLFormIntegrator<VARS>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun,
    const mfem::Array2D<mfem::DenseMatrix*>& elmats) {
  // Catch_Time_Section("SourceTermNLFormIntegrator::AssembleElementGrad");
  const int nb = el.Size();

  for (int i = 0; i < nb; ++i) {
    for (int j = 0; j < nb; ++j) {
      elmats(i, j)->SetSize(el[i]->GetDof(), el[j]->GetDof());
      *elmats(i, j) = 0.0;
    }
  }
  if (!this->any_derivative_) {
    return;  // constant / explicit / file-based source terms: zero Jacobian
  }

  this->prepare_element(el, Tr);

  const mfem::IntegrationRule& ir = get_integration_rule(el, Tr);
  this->set_theta_time();
  if (!this->source_terms_at_points(el, Tr, ir, elfun, SlothNLBase::CoefFirstDerivative)) {
    this->source_terms_by_point(el, Tr, ir, elfun, true);
  }
  // - df_i/du_j (phi_j, psi_i)
  this->add_blocks_grad(el, Tr, ir, {elfun.GetData(), static_cast<std::size_t>(nb)},
                        SourceTermTerm{{this->source_at_points_}, this->has_derivative_}, elmats);
  this->restore_time();
}

/**
 * @brief Theta-scheme: time of the source terms set to t - (1 - theta) dt (t^{n + theta}), t
 * being their current time (time of the step). Nothing for theta = 1.
 *
 * @remark The source terms may be shared with other integrators: their time is restored by
 * restore_time() after the evaluation.
 */
template <class VARS>
void SourceTermNLFormIntegrator<VARS>::set_theta_time() {
  this->saved_times_.clear();
  if (this->theta_ == 1.) return;
  const double shift = (1. - this->theta_) * this->get_physical_time_step();
  for (std::size_t b = 0; b < this->source_term_.size(); ++b) {
    const double t = this->source_term_[b].get_time();
    this->saved_times_.push_back(t);
    this->source_term_[b].set_time(t - shift);
  }
}

/**
 * @brief Restore the time of the source terms changed by set_theta_time()
 */
template <class VARS>
void SourceTermNLFormIntegrator<VARS>::restore_time() {
  for (std::size_t b = 0; b < this->saved_times_.size(); ++b) {
    this->source_term_[b].set_time(this->saved_times_[b]);
  }
  this->saved_times_.clear();
}

/**
 * @brief Theta-scheme: the coefficients prepared at all the quadrature points of the mesh (see
 * SlothNLFormIntegrator::prepare_quadrature_points) are evaluated at t^{n + theta}, as during the
 * assembly (see set_theta_time). Nothing changed for theta = 1.
 */
template <class VARS>
void SourceTermNLFormIntegrator<VARS>::prepare_quadrature_points(
    const mfem::Array<mfem::FiniteElementSpace*>& fes, const mfem::BlockVector& x,
    const typename SlothNLBase::Assembly assembly, const mfem::Array<int>* bdr_marker) {
  this->set_theta_time();
  SlothNLBase::prepare_quadrature_points(fes, x, assembly, bdr_marker);
  this->restore_time();
}
