/**
 * @file PointIntegratorBaseElement.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief PointIntegratorBase: what is done for each element (data of the points, contributions)
 * @version 0.1
 * @date 2026-12-23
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
#include <string>
#include <utility>
#include <vector>

#include "Integrators/WeakForm/PointIntegratorBase.hpp"

namespace weak_form {

//////////////////////////////////////////////////////////////////////////////
// Before the assembly: coefficients on the local mesh
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Coefficients prepared at all the integration points of the local mesh, evaluated at the
 * time of the theta-scheme as during the assembly.
 *
 * @tparam VARS Variables of the problem
 * @param fes Finite element space of each block
 * @param x Local dofs of each block
 * @param assembly Residual or Jacobian
 * @param bdr_marker Boundary attributes of a boundary integrator, nullptr in the domain
 */
template <class VARS>
void PointIntegratorBase<VARS>::prepare_quadrature_points(
    const mfem::Array<mfem::FiniteElementSpace*>& fes, const mfem::BlockVector& x,
    const typename SlothNLFormIntegrator<VARS>::Assembly assembly,
    const mfem::Array<int>* bdr_marker) {
  this->set_theta_time();
  Base::prepare_quadrature_points(fes, x, assembly, bdr_marker);
  this->restore_time();
}

//////////////////////////////////////////////////////////////////////////////
// Data of the element
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Integration rule shared by all the blocks: the one of the block of highest order p (order
 * 2 p + order of the transformation).
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @return Integration rule of the element
 */
template <class VARS>
const mfem::IntegrationRule& PointIntegratorBase<VARS>::shared_integration_rule(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr) const {
  const mfem::FiniteElement* highest = el[0];
  for (int b = 1; b < el.Size(); ++b) {
    if (el[b]->GetOrder() > highest->GetOrder()) highest = el[b];
  }
  return this->integration_rule(*highest, Tr);
}

/**
 * @brief Data of the element read by the integrands through Point.
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @param elfun Element dofs of each block
 * @param ir Integration rule of the element
 * @param jacobian True for the Jacobian, false for the residual
 */
template <class VARS>
void PointIntegratorBase<VARS>::prepare_element(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                const mfem::IntegrationRule& ir,
                                                const bool jacobian) {
  // BDF2: coefficients at the previous state, before prepare_element_values (their evaluation
  // with the dofs of u^n and u^{n-1} invalidates its tables)
  if (!jacobian && this->multistep_history_.has_value()) {
    this->prepare_previous_state(el, Tr, ir);
  }
  // {u, u_old} and auxiliary variables at the points: not needed if the coefficients are constant,
  // from a file or prepared on the mesh
  const bool needs_element_values =
      jacobian ? this->jacobian_needs_element_values_ : this->needs_element_values_;
  if (needs_element_values && !this->values_prepared_on_mesh(Tr.ElementNo, ir)) {
    this->prepare_element_values(el, Tr, elfun, this->aux_gf_, ir);
  }

  this->prepare_coefficients(el, Tr, elfun, ir, jacobian);
  this->prepare_velocity(el, Tr, ir, elfun);
  this->prepare_auxiliaries(el, Tr, ir, jacobian);
  this->prepare_energies(el, Tr, elfun, ir, jacobian);
  this->prepare_fields(Tr, elfun);
  this->prepare_point_data(Tr.GetSpaceDim(), jacobian);
}

/**
 * @brief BDF2: coefficients at the previous state, a F(u^n) - b F(u^{n-1}), at the points of the
 * element.
 *
 * Computed at the first assembly of the element in the step, then kept for the Newton iterations.
 * Since a - b = 1, a quantity conserved at the points is conserved by its integral.
 *
 * @remark The auxiliary variables are those given to the integrator (t^n), for u^n and u^{n-1}.
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @param ir Integration rule of the element
 */
template <class VARS>
void PointIntegratorBase<VARS>::prepare_previous_state(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir) {
  const auto& history = *this->multistep_history_;
  const auto elem = static_cast<std::size_t>(Tr.ElementNo);
  for (EquationsData& data : this->equations_data_) {
    if (data.previous_state_values.empty()) continue;
    const auto nc = static_cast<std::size_t>(data.nb_coefficients);
    for (std::size_t i = 0; i < data.coefficients.size(); ++i) {
      if (!data.previous_state[i % nc]) continue;
      MFEM_VERIFY(elem < data.previous_state_values[i].size(),
                  "Error in " + this->integrator_name_ + ": element out of the mesh.");
      StateValues& state = data.previous_state_values[i][elem];
      if (!state.F.empty() || !state.dF.empty()) continue;  // computed for this step
      const int row = data.rows.block(static_cast<int>(i / nc));
      const unsigned int outputs = data.residual_outputs[i % nc];
      const std::pair<const std::vector<mfem::ParGridFunction>*, double> states[] = {
          {&history.u_n, history.a}, {&history.u_nm1, -history.b}};
      for (const auto& [u, factor] : states) {
        this->state_dofs(*u, Tr.ElementNo);
        this->eval_coefficient_with_dofs(
            data.coefficients[i], data.var_blk[i], outputs, *el[row], Tr, ir, this->state_ptr_,
            this->coefficient_aux(data, i % nc), this->state_at_points_);
        const CoefficientAtPoints& at = this->state_at_points_;
        state.nb = at.nb;
        state.F.resize(at.F.size(), 0.);
        state.dF.resize(at.dF.size(), 0.);
        for (std::size_t k = 0; k < at.F.size(); ++k) state.F[k] += factor * at.F[k];
        for (std::size_t k = 0; k < at.dF.size(); ++k) state.dF[k] += factor * at.dF[k];
      }
    }
  }
}

/**
 * @brief Element dofs of a state (state_dofs_, state_ptr_), extracted as in
 * mfem::BlockNonlinearForm.
 *
 * @tparam VARS Variables of the problem
 * @param state Values of each block
 * @param elem Element
 */
template <class VARS>
void PointIntegratorBase<VARS>::state_dofs(const std::vector<mfem::ParGridFunction>& state,
                                           const int elem) {
  const int nb = static_cast<int>(state.size());
  this->state_dofs_.resize(state.size());
  this->state_ptr_.SetSize(nb);
  mfem::DofTransformation doftrans;
  for (int b = 0; b < nb; ++b) {
    const auto ub = static_cast<std::size_t>(b);
    state[ub].ParFESpace()->GetElementVDofs(elem, this->state_vdofs_, doftrans);
    state[ub].GetSubVector(this->state_vdofs_, this->state_dofs_[ub]);
    doftrans.InvTransformPrimal(this->state_dofs_[ub]);
    this->state_ptr_[b] = &this->state_dofs_[ub];
  }
}

/**
 * @brief Coefficients of the equations at the points, for the outputs read by the residual or by
 * the Jacobian.
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @param elfun Element dofs of each block
 * @param ir Integration rule of the element
 * @param jacobian True for the Jacobian, false for the residual
 */
template <class VARS>
void PointIntegratorBase<VARS>::prepare_coefficients(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::IntegrationRule& ir,
    const bool jacobian) {
  this->set_theta_time();
  for (EquationsData& data : this->equations_data_) {
    const auto nc = static_cast<std::size_t>(data.nb_coefficients);
    for (std::size_t i = 0; i < data.coefficients.size(); ++i) {
      const int row = data.rows.block(static_cast<int>(i / nc));
      CoefficientAtPoints& out = data.at_points[i];
      const unsigned int outputs =
          jacobian ? data.jacobian_outputs[i % nc] : data.residual_outputs[i % nc];
      if (outputs == 0u) continue;  // residual_only: not read by the Jacobian
      if (data.coefficients[i].is_variational()) {
        this->variational_coefficient_view(data, i, el, Tr, ir, elfun, outputs);
        continue;
      }
      if (!data.previous_state_values.empty() && data.previous_state[i % nc]) {
        // BDF2: previous state of the element (prepare_previous_state)
        const StateValues& state =
            data.previous_state_values[i][static_cast<std::size_t>(Tr.ElementNo)];
        out.nb = state.nb;
        out.is_explicit = true;
        out.F = state.F;
        out.dF = state.dF;
      } else {
        this->eval_coefficient_at_points(data.coefficients[i], data.var_blk[i], outputs, *el[row],
                                         Tr, ir, elfun, this->coefficient_aux(data, i % nc), out,
                                         data.values_at[i % nc]);
      }
      data.views[i] = CoefficientView{out.F.data(), out.dF.data(),   out.d2F.data(),
                                      out.nb,       data.var_blk[i], out.is_explicit};
    }
  }
  this->restore_time();
}

/**
 * @brief Evaluates a variational coefficient at the points of the element and updates its view.
 *
 * Value and, for the Jacobian of a coefficient which is not explicit, derivatives with respect to
 * the blocks (zero for a block which is not a variable) and to their gradients.
 *
 * @tparam VARS Variables of the problem
 * @param data Data of the equations
 * @param i Index of the coefficient
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @param ir Integration rule of the element
 * @param elfun Element dofs of each block
 * @param outputs Requested outputs: CoefValue, CoefFirstDerivative, CoefSecondDerivative (with |)
 */
template <class VARS>
void PointIntegratorBase<VARS>::variational_coefficient_view(
    EquationsData& data, const std::size_t i, const mfem::Array<const mfem::FiniteElement*>& el,
    mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    const mfem::Array<const mfem::Vector*>& elfun, const unsigned int outputs) {
  const auto nc = static_cast<std::size_t>(data.nb_coefficients);
  const ::Coefficient& coef = data.coefficients[i];
  VariationalAtPoints& v = data.variational[i];
  const bool derivatives = (outputs & Base::CoefFirstDerivative) != 0u;
  this->variational_coefficient_at_points(coef, *el[0], Tr, ir, elfun, this->aux_gf_,
                                          data.values_at[i % nc], derivatives, v);

  // Outputs with the layout of eval_coefficient_at_points: F [q], dF [q nb + b]
  CoefficientAtPoints& out = data.at_points[i];
  const auto np = static_cast<std::size_t>(ir.GetNPoints());
  const auto nb = static_cast<std::size_t>(elfun.Size());
  const auto nv = static_cast<std::size_t>(v.nb);
  const double* F = v.F.HostRead();
  out.nb = elfun.Size();
  out.is_explicit = coef.is_explicit();
  out.by_batch = true;
  out.F.assign(F, F + np);
  out.d2F.clear();
  const bool with_derivatives = v.df_dvar.Size() > 0;
  out.dF.assign(with_derivatives ? np * nb : 0, 0.);
  if (with_derivatives) {
    const double* df = v.df_dvar.HostRead();
    for (std::size_t q = 0; q < np; ++q) {
      for (std::size_t b = 0; b < nv; ++b) out.dF[q * nb + b] = df[q * nv + b];
    }
  }
  CoefficientView view{out.F.data(), out.dF.data(),   out.d2F.data(),
                       out.nb,       data.var_blk[i], out.is_explicit};
  if (with_derivatives) {
    view.dF_dgrad = v.df_dgrad.HostRead();
    view.grad_nb = v.nb;
    view.dim = v.dim;
  }
  data.views[i] = view;
}

/**
 * @brief Theta-scheme: shifts the time of the coefficients declared at_theta_time to t - (1 -
 * theta) dt, until restore_time.
 *
 * @tparam VARS Variables of the problem
 */
template <class VARS>
void PointIntegratorBase<VARS>::set_theta_time() {
  this->saved_times_.clear();
  if (this->theta_ == 1.) return;
  const double shift = (1. - this->theta_) * this->get_physical_time_step();
  for (EquationsData& data : this->equations_data_) {
    const auto nc = static_cast<std::size_t>(data.nb_coefficients);
    for (std::size_t i = 0; i < data.coefficients.size(); ++i) {
      if (!data.theta_time[i % nc]) continue;
      ::Coefficient& coef = data.coefficients[i];
      const double t = coef.get_time();
      this->saved_times_.push_back(t);
      coef.set_time(t - shift);
    }
  }
}

/**
 * @brief Restores the times of the coefficients shifted by set_theta_time.
 *
 * @tparam VARS Variables of the problem
 */
template <class VARS>
void PointIntegratorBase<VARS>::restore_time() {
  if (this->saved_times_.empty()) return;
  std::size_t k = 0;
  for (EquationsData& data : this->equations_data_) {
    const auto nc = static_cast<std::size_t>(data.nb_coefficients);
    for (std::size_t i = 0; i < data.coefficients.size(); ++i) {
      if (!data.theta_time[i % nc]) continue;
      data.coefficients[i].set_time(this->saved_times_[k++]);
    }
  }
  this->saved_times_.clear();
}

/**
 * @brief Advection velocity of each advected replica at the points of the element: components, or
 * prefactor times the gradient of an auxiliary variable (see VelocityField).
 *
 * On a boundary, also the unit outward normals (|J| is in the weight of the point).
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @param ir Integration rule of the element
 * @param elfun Element dofs of each block
 */
template <class VARS>
void PointIntegratorBase<VARS>::prepare_velocity(const mfem::Array<const mfem::FiniteElement*>& el,
                                                 mfem::ElementTransformation& Tr,
                                                 const mfem::IntegrationRule& ir,
                                                 const mfem::Array<const mfem::Vector*>& elfun) {
  const int nip = ir.GetNPoints();
  const int dim = this->velocity_dim_;
  bool has_velocity = false;
  for (EquationsData& data : this->equations_data_) {
    for (std::size_t r = 0; r < data.velocity.size(); ++r) {
      VelocityField& velocity = data.velocity[r];
      if (!velocity.active()) continue;
      has_velocity = true;
      std::vector<double>& v = data.velocity_values[r];
      v.assign(static_cast<std::size_t>(nip * dim), 0.);
      if (velocity.mode() == VelocityField::Mode::Components) {
        for (int d = 0; d < dim; ++d) {
          this->eval_coefficient_at_points(velocity.component(d), 0, Base::CoefValue, *el[0], Tr,
                                           ir, elfun, this->aux_gf_, this->velocity_coefficient_);
          for (int q = 0; q < nip; ++q) {
            v[static_cast<std::size_t>(q * dim + d)] = this->velocity_coefficient_.value(q);
          }
        }
      } else {
        // v = alpha grad(a)
        this->eval_coefficient_at_points(velocity.prefactor(), 0, Base::CoefValue, *el[0], Tr, ir,
                                         elfun, this->aux_gf_, this->velocity_coefficient_);
        const mfem::ParGridFunction& a =
            this->aux_gf_[static_cast<std::size_t>(velocity.gradient_index())];
        for (int q = 0; q < nip; ++q) {
          this->set_int_point(Tr, ir.IntPoint(q));
          a.GetGradient(Tr, this->grad_aux_);
          const double alpha = this->velocity_coefficient_.value(q);
          for (int d = 0; d < dim; ++d) {
            v[static_cast<std::size_t>(q * dim + d)] = alpha * this->grad_aux_(d);
          }
        }
      }
    }
  }
  if (this->on_boundary_ && has_velocity) {
    const int sdim = Tr.GetSpaceDim();
    MFEM_VERIFY(sdim == dim, "Error in " + this->integrator_name_ +
                                 ": the velocity must have the dimension of the space.");
    this->normals_.assign(static_cast<std::size_t>(nip * sdim), 0.);
    for (int q = 0; q < nip; ++q) {
      this->set_int_point(Tr, ir.IntPoint(q));
      mfem::Vector n(this->normals_.data() + q * sdim, sdim);
      if (sdim > 1) {
        mfem::CalcOrtho(Tr.Jacobian(), n);
      } else {
        // 1D: boundary points, assumption: attribute 1 = left, otherwise right
        n(0) = (Tr.Attribute == 1) ? -1. : 1.;
      }
      n /= Tr.Weight();
    }
  }
}

/**
 * @brief Auxiliary variables at the points: current values, with their gradients if the physics
 * uses gradients, and values at the beginning of the step.
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @param ir Integration rule of the element
 * @param jacobian True for the Jacobian, false for the residual
 */
template <class VARS>
void PointIntegratorBase<VARS>::prepare_auxiliaries(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir, const bool jacobian) {
  const bool needs_aux = jacobian ? this->jacobian_needs_aux_ : this->needs_aux_;
  if (!needs_aux) return;

  // Gradients of the current values if the physics uses gradients
  mfem::Vector* aux_gradients = this->point_gradients_ ? &this->aux_gradients_ : nullptr;
  this->auxiliary_fields_at_points(*el[0], Tr, ir, this->aux_gf_, this->aux_values_, aux_gradients);
  this->auxiliary_fields_at_points(*el[0], Tr, ir, this->aux_old_gf_, this->aux_old_values_,
                                   nullptr);
}

/**
 * @brief Variational free energies of the equations at the points.
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @param elfun Element dofs of each block
 * @param ir Integration rule of the element
 * @param jacobian True for the Jacobian, false for the residual
 */
template <class VARS>
void PointIntegratorBase<VARS>::prepare_energies(const mfem::Array<const mfem::FiniteElement*>& el,
                                                 mfem::ElementTransformation& Tr,
                                                 const mfem::Array<const mfem::Vector*>& elfun,
                                                 const mfem::IntegrationRule& ir,
                                                 const bool jacobian) {
  for (EquationsData& data : this->equations_data_) {
    if (!data.energy.has_value()) continue;
    MFEM_VERIFY(this->same_finite_elements(el),
                "Error in " + this->integrator_name_ +
                    ": all the blocks must be on the same finite element space.");
    VariationalAtPoints& v = data.energy_at_points;
    this->variational_at_points(*data.energy, data.energy_variables.size(), data.energy_isotropic,
                                *el[0], Tr, ir, elfun, this->aux_gf_, jacobian, v);
    EnergyView& e = data.energy_view;
    e.df_dvar = v.df_dvar.HostRead();
    e.df_dgrad = v.df_dgrad.HostRead();
    e.d2f_dvar2 = v.d2f_dvar2.HostRead();
    e.d2f_dvar_dgrad = v.d2f_dvar_dgrad.HostRead();
    e.d2f_dgrad2 = v.d2f_dgrad2.HostRead();
    e.kappa = v.kappa.HostRead();
    e.nb = v.nb;
    e.dim = v.dim;
    e.first_block = data.energy_variables.begin;
    e.isotropic = v.isotropic;
    e.with_second_derivatives = v.with_second_derivatives;
  }
}

/**
 * @brief Element dofs of the fields and storage of their values at the current point.
 *
 * @tparam VARS Variables of the problem
 * @param Tr Transformation of the element
 * @param elfun Element dofs of each block
 */
template <class VARS>
void PointIntegratorBase<VARS>::prepare_fields(mfem::ElementTransformation& Tr,
                                               const mfem::Array<const mfem::Vector*>& elfun) {
  for (std::size_t s = 0; s < this->slots_.size(); ++s) {
    this->slot_ptr_[s] = &this->slot_dofs(static_cast<int>(s), Tr, elfun);
  }

  // Sized here: the addresses do not change during the loop over the points
  const int ns = static_cast<int>(this->slots_.size());
  this->values_.SetSize(ns);
  this->gradients_.SetSize(ns * Tr.GetSpaceDim());
}

/**
 * @brief Element dofs of a slot: u, theta u + (1 - theta) u_old, or u_old.
 *
 * @tparam VARS Variables of the problem
 * @param s Slot
 * @param Tr Transformation of the element
 * @param elfun Element dofs of each block
 * @return Element dofs of the slot
 */
template <class VARS>
const mfem::Vector& PointIntegratorBase<VARS>::slot_dofs(
    const int s, mfem::ElementTransformation& Tr, const mfem::Array<const mfem::Vector*>& elfun) {
  const Slot& slot = this->slots_[static_cast<std::size_t>(s)];
  const mfem::Vector& u = *elfun[slot.block];
  if (slot.instant == Instant::Current || (slot.instant == Instant::Theta && this->theta_ == 1.)) {
    return u;
  }
  const auto b = static_cast<std::size_t>(slot.block);
  MFEM_VERIFY(b < this->u_old_.size(), "Error in " + this->integrator_name_ +
                                           ": the values at the beginning of the time step "
                                           "are required.");
  if (Tr.ElementType == mfem::ElementTransformation::BDR_ELEMENT) {
    // Boundary element: dofs of its face, as elfun (mfem::BlockNonlinearForm)
    mfem::DofTransformation doftrans;
    this->u_old_[b].ParFESpace()->GetBdrElementVDofs(Tr.ElementNo, this->bdr_vdofs_, doftrans);
    this->u_old_[b].GetSubVector(this->bdr_vdofs_, this->uold_dofs_);
    doftrans.InvTransformPrimal(this->uold_dofs_);
  } else {
    this->u_old_[b].GetElementDofValues(Tr.ElementNo, this->uold_dofs_);
  }
  MFEM_VERIFY(this->uold_dofs_.Size() == u.Size(),
              "Error in " + this->integrator_name_ +
                  ": u and u_old must be on the same finite element space.");
  mfem::Vector& dofs = this->slot_dofs_[static_cast<std::size_t>(s)];
  if (slot.instant == Instant::Old) {
    dofs = this->uold_dofs_;
    return dofs;
  }
  dofs.SetSize(u.Size());
  add(this->theta_, u, 1. - this->theta_, this->uold_dofs_, dofs);
  return dofs;
}

/**
 * @brief Data given to Point for each replica: addresses of the values prepared for the element.
 *
 * @tparam VARS Variables of the problem
 * @param dim Dimension of the space
 * @param jacobian True for the Jacobian, false for the residual
 */
template <class VARS>
void PointIntegratorBase<VARS>::prepare_point_data(const int dim, const bool jacobian) {
  const bool needs_aux = jacobian ? this->jacobian_needs_aux_ : this->needs_aux_;
  const double dt = this->get_physical_time_step();
  for (EquationsData& data : this->equations_data_) {
    for (int r = 0; r < data.rows.size(); ++r) {
      PointData& d = data.point_data[static_cast<std::size_t>(r)];
      d.dim = dim;
      d.values = this->values_.GetData();
      d.gradients = this->point_gradients_ ? this->gradients_.GetData() : nullptr;
      d.field_slots = data.field_slots.data() + r * data.nb_members;
      d.field_blocks = data.field_blocks.data() + r * data.nb_members;
      d.field_offsets = data.field_offsets.data();
      d.nb_fields = data.nb_fields;
      d.coefficients = data.views.data() + r * data.nb_coefficients;
      d.nb_coefficients = data.nb_coefficients;
      d.energy = data.energy.has_value() ? &data.energy_view : nullptr;
      const auto ur = static_cast<std::size_t>(r);
      const bool advected = ur < data.velocity.size() && data.velocity[ur].active();
      d.velocity = advected ? data.velocity_values[ur].data() : nullptr;
      d.normals = this->normals_.empty() ? nullptr : this->normals_.data();
      d.aux_values = needs_aux ? this->aux_values_.HostRead() : nullptr;
      d.aux_old_values = needs_aux ? this->aux_old_values_.HostRead() : nullptr;
      d.nb_aux_fields = static_cast<int>(this->aux_gf_.size());
      d.aux_gradients =
          needs_aux && this->point_gradients_ ? this->aux_gradients_.HostRead() : nullptr;
      d.aux_indices = data.aux_indices.data();
      d.aux_offsets = data.aux_offsets.data();
      d.nb_aux = static_cast<int>(data.aux_offsets.size()) - 1;
      d.theta = this->theta_;
      d.dt = dt;
      d.time_step = this->time_step_;
      d.replica = r;
    }
  }
}

//////////////////////////////////////////////////////////////////////////////
// Shape functions and fields at the current point
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Shape functions of a finite element on the reference element, at the points of a rule:
 * computed the first time, then read.
 *
 * @tparam VARS Variables of the problem
 * @param fe Finite element
 * @param ir Integration rule
 * @return Shape functions (address kept during the life of the integrator)
 */
template <class VARS>
const ReferenceShapes& PointIntegratorBase<VARS>::find_reference_shapes(
    const mfem::FiniteElement& fe, const mfem::IntegrationRule& ir) {
  for (const ReferenceShapes& shapes : this->reference_shapes_) {
    if (shapes.is_for(fe, ir)) return shapes;
  }
  return this->reference_shapes_.emplace_back(fe, ir, this->point_gradients_);
}

/**
 * @brief Prepares the shape functions of the blocks: the blocks with the same finite element (same
 * object) share those of the first of them (pt_group_).
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 * @param ir Integration rule of the element
 * @param dim Dimension of the space
 */
template <class VARS>
void PointIntegratorBase<VARS>::prepare_block_shapes(
    const mfem::Array<const mfem::FiniteElement*>& el, const mfem::IntegrationRule& ir,
    const int dim) {
  const int nb = el.Size();
  this->pt_group_.assign(static_cast<std::size_t>(nb), 0);
  this->pt_reference_.assign(static_cast<std::size_t>(nb), nullptr);
  this->pt_shapes_.resize(static_cast<std::size_t>(nb));
  this->pt_dshapes_.resize(static_cast<std::size_t>(nb));
  for (int b = 0; b < nb; ++b) {
    int g = b;
    for (int c = 0; c < b; ++c) {
      if (el[c] == el[b]) {
        g = c;
        break;
      }
    }
    this->pt_group_[static_cast<std::size_t>(b)] = g;
    if (g != b) continue;
    this->pt_reference_[static_cast<std::size_t>(b)] = &this->find_reference_shapes(*el[b], ir);
    const int nd = el[b]->GetDof();
    if (b == 0) {
      this->pt_shape_.SetSize(nd);
      this->pt_dshape_.SetSize(nd, dim);
    } else {
      this->pt_shapes_[static_cast<std::size_t>(b)].SetSize(nd);
      this->pt_dshapes_[static_cast<std::size_t>(b)].SetSize(nd, dim);
    }
  }
}

/**
 * @brief Shape functions and their physical gradients at the point q of each distinct finite
 * element of the blocks (see prepare_block_shapes): read on the reference element, the gradients
 * multiplied by the inverse Jacobian. The integration point of Tr must be the point q.
 *
 * @tparam VARS Variables of the problem
 * @param Tr Transformation of the element
 * @param q Index of the point in the integration rule
 */
template <class VARS>
void PointIntegratorBase<VARS>::calc_block_shapes(mfem::ElementTransformation& Tr, const int q) {
  const int nb = static_cast<int>(this->pt_group_.size());
  for (int b = 0; b < nb; ++b) {
    if (this->pt_group_[static_cast<std::size_t>(b)] != b) continue;
    const ReferenceShapes& reference = *this->pt_reference_[static_cast<std::size_t>(b)];
    mfem::Vector& shape = b == 0 ? this->pt_shape_ : this->pt_shapes_[static_cast<std::size_t>(b)];
    mfem::DenseMatrix& dshape =
        b == 0 ? this->pt_dshape_ : this->pt_dshapes_[static_cast<std::size_t>(b)];
    shape = reference.shape(q);
    if (this->point_gradients_) mfem::Mult(reference.dshape(q), Tr.InverseJacobian(), dshape);
  }
}

/**
 * @brief Shape functions of a block at the current point (see calc_block_shapes).
 *
 * @tparam VARS Variables of the problem
 * @param b Block
 * @return Shape functions
 */
template <class VARS>
const mfem::Vector& PointIntegratorBase<VARS>::block_shape(const int b) const {
  const int g = this->pt_group_[static_cast<std::size_t>(b)];
  return g == 0 ? this->pt_shape_ : this->pt_shapes_[static_cast<std::size_t>(g)];
}

/**
 * @brief Physical gradients of the shape functions of a block at the current point (see
 * calc_block_shapes).
 *
 * @tparam VARS Variables of the problem
 * @param b Block
 * @return Gradients (dof x dim)
 */
template <class VARS>
const mfem::DenseMatrix& PointIntegratorBase<VARS>::block_dshape(const int b) const {
  const int g = this->pt_group_[static_cast<std::size_t>(b)];
  return g == 0 ? this->pt_dshape_ : this->pt_dshapes_[static_cast<std::size_t>(g)];
}

/**
 * @brief Values and physical gradients of the slots at the current point, from the shape functions
 * of calc_block_shapes.
 *
 * @tparam VARS Variables of the problem
 * @param dim Dimension of the space
 */
template <class VARS>
void PointIntegratorBase<VARS>::interpolate_fields(const int dim) {
  const int ns = static_cast<int>(this->slots_.size());
  for (int s = 0; s < ns; ++s) {
    const int block = this->slots_[static_cast<std::size_t>(s)].block;
    const mfem::Vector& dofs = *this->slot_ptr_[static_cast<std::size_t>(s)];
    this->values_(s) = this->block_shape(block) * dofs;
    if (this->point_gradients_) {
      mfem::Vector grad(this->gradients_.GetData() + s * dim, dim);
      this->block_dshape(block).MultTranspose(dofs, grad);
    }
  }
}

//////////////////////////////////////////////////////////////////////////////
// Contributions to the element vectors and matrices
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Add to an element matrix the contribution of one integration point:
 * elmat(i, j) += w (psi_i dR_psi[phi_j] + grad(psi_i) . dR_grad_psi[phi_j]), with
 * dR_psi[du] = dR.psi.du du + dR.psi.grad_du . grad(du) and
 * dR_grad_psi[du] = dR.grad_psi.du du + dR.grad_psi.grad_du grad(du).
 *
 * @tparam VARS Variables of the problem
 * @param dR Derivative of the weak form at the point
 * @param w Weight of the point
 * @param shape Shape functions psi of the row element at the point
 * @param dshape Physical gradients of psi
 * @param shape_col Shape functions phi of the column element at the point
 * @param dshape_col Physical gradients of phi
 * @param elmat Element matrix
 */
template <class VARS>
void PointIntegratorBase<VARS>::add_point_jacobian(const WeakFormDerivative& dR, const double w,
                                                   const mfem::Vector& shape,
                                                   const mfem::DenseMatrix& dshape,
                                                   const mfem::Vector& shape_col,
                                                   const mfem::DenseMatrix& dshape_col,
                                                   mfem::DenseMatrix& elmat) {
  const int nd_col = shape_col.Size();
  this->pt_row_.SetSize(nd_col);
  if (!this->point_gradients_) {
    // Values only: dR_psi[du] = dR.psi.du du
    this->pt_row_.Set(dR.psi.du, shape_col);
    mfem::AddMult_a_VWt(w, shape, this->pt_row_, elmat);
    return;
  }
  const int dim = dshape.Width();
  this->pt_col_.SetSize(nd_col, dim);
  // dR_psi[phi_j] and dR_grad_psi[phi_j] for each column dof j
  for (int j = 0; j < nd_col; ++j) {
    double ds = dR.psi.du * shape_col(j);
    for (int e = 0; e < dim; ++e) ds += dR.psi.grad_du[e] * dshape_col(j, e);
    this->pt_row_(j) = ds;
    for (int d = 0; d < dim; ++d) {
      double df = dR.grad_psi.du[d] * shape_col(j);
      for (int e = 0; e < dim; ++e) df += dR.grad_psi.grad_du(d, e) * dshape_col(j, e);
      this->pt_col_(j, d) = df;
    }
  }
  mfem::AddMult_a_VWt(w, shape, this->pt_row_, elmat);
  mfem::AddMult_a_ABt(w, dshape, this->pt_col_, elmat);
}

/**
 * @brief Sets the lumped masses m_a of each replica to zero on the element.
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 */
template <class VARS>
void PointIntegratorBase<VARS>::start_lumped_masses(
    const mfem::Array<const mfem::FiniteElement*>& el) {
  for (const EquationsData& data : this->equations_data_) {
    if (!data.lumped) continue;
    for (int r = 0; r < data.rows.size(); ++r) {
      mfem::Vector& m = data.lumped_mass[static_cast<std::size_t>(r)];
      m.SetSize(el[data.rows.block(r)]->GetDof());
      m = 0.;
    }
  }
}

/**
 * @brief Residual of the lumped mass terms: R_a += m_a u_a, u being the field of the replica.
 *
 * @tparam VARS Variables of the problem
 * @param elvect Element residual of each block
 */
template <class VARS>
void PointIntegratorBase<VARS>::add_lumped_residual(
    const mfem::Array<mfem::Vector*>& elvect) const {
  for (const EquationsData& data : this->equations_data_) {
    if (!data.lumped) continue;
    for (int r = 0; r < data.rows.size(); ++r) {
      const auto ur = static_cast<std::size_t>(r);
      const int slot = data.field_slots[ur * static_cast<std::size_t>(data.nb_members)];
      const mfem::Vector& u = *this->slot_ptr_[static_cast<std::size_t>(slot)];
      const mfem::Vector& m = data.lumped_mass[ur];
      mfem::Vector& y = *elvect[data.rows.block(r)];
      for (int a = 0; a < m.Size(); ++a) y(a) += m(a) * u(a);
    }
  }
}

/**
 * @brief End of the assembly of the Jacobian: adds the lumped masses, then sizes (zeros) the blocks
 * of structural_coupling which are still empty.
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 * @param elmats Element matrices (row, column)
 */
template <class VARS>
void PointIntegratorBase<VARS>::complete_element_matrices(
    const mfem::Array<const mfem::FiniteElement*>& el,
    const mfem::Array2D<mfem::DenseMatrix*>& elmats) const {
  const int nb = el.Size();
  // Lumped mass terms: diagonal m_a in the block (row, row)
  for (const EquationsData& data : this->equations_data_) {
    if (!data.lumped) continue;
    for (int r = 0; r < data.rows.size(); ++r) {
      const int row = data.rows.block(r);
      const mfem::Vector& m = data.lumped_mass[static_cast<std::size_t>(r)];
      mfem::DenseMatrix& elmat = *elmats(row, row);
      if (elmat.Height() == 0) {
        elmat.SetSize(el[row]->GetDof(), el[row]->GetDof());
        elmat = 0.;
      }
      for (int a = 0; a < m.Size(); ++a) elmat(a, a) += m(a);
    }
  }
  // Blocks which may receive a contribution: sized (zeros) even without one on this element
  MFEM_VERIFY(this->coupled_.size() == static_cast<std::size_t>(nb * nb),
              "Error in " + this->integrator_name_ + ": structural coupling of another size.");
  for (int row = 0; row < nb; ++row) {
    for (int j = 0; j < nb; ++j) {
      mfem::DenseMatrix& elmat = *elmats(row, j);
      if (elmat.Height() > 0 || this->coupled_[static_cast<std::size_t>(row * nb + j)] == 0) {
        continue;
      }
      elmat.SetSize(el[row]->GetDof(), el[j]->GetDof());
      elmat = 0.;
    }
  }
}

}  // namespace weak_form
