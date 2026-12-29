/**
 * @file PointIntegratorBaseSetup.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief PointIntegratorBase: what is done once, at init() (data of the equations)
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

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "Integrators/WeakForm/PointIntegratorBase.hpp"

namespace weak_form {

/**
 * @brief Part of the integrator which does not depend on the physics.
 *
 * @tparam VARS Variables of the problem
 * @param geometry Geometry of the problem
 * @param time_step Time step given to the integrator
 * @param u_old Unknowns at the beginning of the step, one per block
 * @param aux_old Auxiliary variables at the beginning of the step
 * @param params Parameters of the operator
 * @param auxvars Auxiliary variables
 * @param coefficients Coefficients of each block
 * @param name Name of the physics
 * @param nb_equations Number of Equations of its system
 * @param with_gradients Gradients of the fields and of the test functions used
 * @param on_boundary Boundary integrator
 */
template <class VARS>
PointIntegratorBase<VARS>::PointIntegratorBase(Geometry geometry, const double time_step,
                                               const std::vector<mfem::ParGridFunction>& u_old,
                                               const std::vector<mfem::ParGridFunction>& aux_old,
                                               const Parameters& params, std::vector<VARS*> auxvars,
                                               const std::vector<Coefficients>& coefficients,
                                               const std::string& name,
                                               const std::size_t nb_equations,
                                               const bool with_gradients, const bool on_boundary)
    : Base(geometry, time_step, u_old, aux_old, params, auxvars, coefficients),
      on_boundary_(on_boundary),
      point_gradients_(with_gradients),
      equations_data_(nb_equations) {
  this->integrator_name_ = name;
}

//////////////////////////////////////////////////////////////////////////////
// Data of the equations
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Sets up the data of one Equations of the system, for each of its replicas.
 *
 * @tparam VARS Variables of the problem
 * @param equations Declarations of the equations
 * @param data Data of the equations
 */
template <class VARS>
void PointIntegratorBase<VARS>::setup_equations(const EquationsDecl& equations,
                                                EquationsData& data) {
  data.rows = equations.rows;
  data.point_data.resize(static_cast<std::size_t>(equations.rows.size()));
  this->setup_fields(equations, data);
  if (equations.lumped) this->setup_lumped(equations, data);
  this->setup_coefficients(equations, data);
  if (equations.velocity.has_value()) this->setup_velocity(*equations.velocity, data);
  this->setup_auxiliaries(equations, data);
  if (equations.energy.has_value()) this->setup_energy(*equations.energy, data);
}

/**
 * @brief Fields: block and slot of each member, for each replica.
 *
 * @tparam VARS Variables of the problem
 * @param equations Declarations of the equations
 * @param data Data of the equations
 */
template <class VARS>
void PointIntegratorBase<VARS>::setup_fields(const EquationsDecl& equations, EquationsData& data) {
  const int n = equations.rows.size();
  data.nb_fields = static_cast<int>(equations.fields.size());

  // Members of the fields: the family for All, the member of the replica otherwise
  for (const FieldDecl& field : equations.fields) {
    MFEM_VERIFY(field.all || field.family.size() == n,
                "Error in " + this->integrator_name_ +
                    ": a family of fields must have the size of the rows of its equations.");
    data.field_offsets.push_back(data.nb_members);
    data.nb_members += field.all ? field.family.size() : 1;
  }
  data.field_offsets.push_back(data.nb_members);

  for (int r = 0; r < n; ++r) {
    for (const FieldDecl& field : equations.fields) {
      const int first = field.all ? 0 : r;
      const int last = field.all ? field.family.size() : r + 1;
      for (int m = first; m < last; ++m) {
        const int block = field.family.block(m);
        data.field_blocks.push_back(block);
        data.field_slots.push_back(this->slot_of(block, field.instant));
      }
    }
  }
}

/**
 * @brief Lumped mass term: checks that it has one field, the family of its rows.
 *
 * @tparam VARS Variables of the problem
 * @param equations Declarations of the equations
 * @param data Data of the equations
 */
template <class VARS>
void PointIntegratorBase<VARS>::setup_lumped(const EquationsDecl& equations, EquationsData& data) {
  MFEM_VERIFY(equations.has_jacobian,
              "Error in " + this->integrator_name_ +
                  ": the integrand of a lumped mass term must have a Jacobian.");
  const bool one_field = data.nb_fields == 1 && !equations.fields[0].all &&
                         equations.fields[0].family.begin == equations.rows.begin &&
                         equations.fields[0].family.end == equations.rows.end;
  MFEM_VERIFY(one_field, "Error in " + this->integrator_name_ +
                             ": a lumped mass term has one field, the family of its rows.");
  data.lumped = true;
  data.lumped_mass.resize(static_cast<std::size_t>(equations.rows.size()));
}

/**
 * @brief Coefficients: use of each one, then SLOTH coefficient for each replica.
 *
 * @tparam VARS Variables of the problem
 * @param equations Declarations of the equations
 * @param data Data of the equations
 */
template <class VARS>
void PointIntegratorBase<VARS>::setup_coefficients(const EquationsDecl& equations,
                                                   EquationsData& data) {
  const int n = equations.rows.size();
  data.nb_coefficients = static_cast<int>(equations.coefficients.size());
  for (const Coefficient& decl : equations.coefficients) {
    MFEM_VERIFY(!decl.block().has_value() || decl.block()->size() == n || decl.block()->size() == 1,
                "Error in " + this->integrator_name_ +
                    ": the family of from_block must have the size of the rows or the size 1.");
    this->setup_coefficient_use(decl, equations.has_jacobian, data);
  }

  for (int r = 0; r < n; ++r) {
    const int row = equations.rows.block(r);
    for (std::size_t c = 0; c < equations.coefficients.size(); ++c) {
      const Coefficient& decl = equations.coefficients[c];
      const ::Coefficient coef = this->sloth_coefficient(decl, r, row);
      data.coefficients.push_back(coef);
      data.var_blk.push_back(decl.variable().has_value() ? decl.variable()->block(r) : row);

      const bool with_values = !coef.is_scalar() && !coef.is_file() && !coef.is_variational();
      this->needs_element_values_ = this->needs_element_values_ || with_values;
      const bool in_jacobian = data.jacobian_outputs[c] != 0u;
      this->jacobian_needs_element_values_ =
          this->jacobian_needs_element_values_ || (with_values && in_jacobian);
    }
  }
  data.at_points.resize(data.coefficients.size());
  data.views.resize(data.coefficients.size());
  data.variational.resize(data.coefficients.size());
}

/**
 * @brief Use of a coefficient by its integrand: values given to it, time, and outputs read by the
 * residual and by the Jacobian.
 *
 * @tparam VARS Variables of the problem
 * @param decl Declaration of the coefficient
 * @param has_jacobian The integrand has a Jacobian
 * @param data Data of the equations
 */
template <class VARS>
void PointIntegratorBase<VARS>::setup_coefficient_use(const Coefficient& decl,
                                                      const bool has_jacobian,
                                                      EquationsData& data) {
  data.values_at.push_back(this->coefficient_values_at(decl.values()));
  data.theta_time.push_back(decl.theta_time());
  data.previous_auxiliaries.push_back(decl.previous_auxiliaries());
  data.previous_state.push_back(decl.previous_state());
  MFEM_VERIFY(!decl.previous_state() || !decl.accepts_variational(),
              "Error in " + this->integrator_name_ +
                  ": a variational coefficient is not evaluated at the previous state.");
  MFEM_VERIFY(!decl.previous_auxiliaries() || !decl.accepts_variational(),
              "Error in " + this->integrator_name_ +
                  ": a variational coefficient is evaluated with the current auxiliary "
                  "variables.");
  MFEM_VERIFY(!decl.previous_auxiliaries() || this->aux_old_gf_.size() == this->aux_gf_.size(),
              "Error in " + this->integrator_name_ +
                  ": the auxiliary variables at the beginning of the step are missing.");
  // Required in every block, except a coefficient of one block (from_block), whose absence is
  // reported with this block
  const bool one_block = decl.block().has_value() && decl.block()->size() == 1;
  if (decl.looked_up() && !decl.constant().has_value() && !one_block) {
    this->expect_type(decl.type());
  }

  const unsigned int value = Base::CoefValue;
  const unsigned int first = Base::CoefFirstDerivative;
  const unsigned int second = Base::CoefSecondDerivative;
  switch (decl.use()) {
    case CoefficientUse::Energy:
      data.residual_outputs.push_back(first);
      data.jacobian_outputs.push_back(first | second);
      break;
    case CoefficientUse::ValueOnly:
      data.residual_outputs.push_back(value);
      data.jacobian_outputs.push_back(value);
      break;
    case CoefficientUse::ResidualOnly:
      data.residual_outputs.push_back(value);
      data.jacobian_outputs.push_back(0u);
      break;
    default:
      data.residual_outputs.push_back(value);
      data.jacobian_outputs.push_back(value | first);
  }
  // At the previous state, or integrand without Jacobian: read by the residual only
  if (decl.previous_state() || !has_jacobian) data.jacobian_outputs.back() = 0u;
}

/**
 * @brief SLOTH coefficient of a replica: given in the data, or else the constant of its
 * declaration. Error if it is missing or not accepted by the equation.
 *
 * @tparam VARS Variables of the problem
 * @param decl Declaration of the coefficient
 * @param r Replica
 * @param row Row block of the replica
 * @return SLOTH coefficient
 */
template <class VARS>
::Coefficient PointIntegratorBase<VARS>::sloth_coefficient(const Coefficient& decl, const int r,
                                                           const int row) {
  std::optional<::Coefficient> coef;
  if (decl.looked_up()) {
    const int block = !decl.block().has_value()   ? row
                      : decl.block()->size() == 1 ? decl.block()->begin
                                                  : decl.block()->block(r);
    coef = decl.custom_name().empty()
               ? this->get_coefficient(block, decl.type(), decl.id(), this->bdr_id_)
               : this->get_coefficient(block, decl.custom_name(), decl.id(), this->bdr_id_);
  }
  if (!coef.has_value() && decl.constant().has_value()) {
    coef = ::Coefficient(Glossary::Default, *decl.constant());
  }
  const std::string boundary =
      this->bdr_id_.has_value() ? " on the boundary " + std::to_string(*this->bdr_id_) : "";
  const std::string what = decl.custom_name().empty()
                               ? "a coefficient"
                               : "the custom quantity '" + decl.custom_name() + "'";
  MFEM_VERIFY(coef.has_value(), "Error in " + this->integrator_name_ + ": " + what +
                                    " of the equation of block " + std::to_string(row) + boundary +
                                    " is missing.");
  MFEM_VERIFY(!coef->is_variational() || decl.accepts_variational(),
              "Error in " + this->integrator_name_ +
                  ": variational coefficient not accepted by the equation of block " +
                  std::to_string(row) + ".");
  // The Jacobian of a variational coefficient reads the gradients of the columns
  MFEM_VERIFY(!coef->is_variational() || coef->is_explicit() || this->point_gradients_,
              "Error in " + this->integrator_name_ +
                  ": a variational coefficient requires a physics with uses_gradients.");
  // At the previous state: explicit copy, evaluated at u_old (values {., u_old})
  if (decl.previous_state() && (coef->is_implicit() || coef->is_semi_implicit())) {
    coef->set_scheme(Scheme::Explicit);
  }
  return *coef;
}

/**
 * @brief Translates the values declared for a coefficient into ValuesAt.
 *
 * @tparam VARS Variables of the problem
 * @param values Values declared by the physics
 * @return Values given to the coefficient
 */
template <class VARS>
typename SlothNLFormIntegrator<VARS>::ValuesAt PointIntegratorBase<VARS>::coefficient_values_at(
    const CoefficientValues values) const {
  switch (values) {
    case CoefficientValues::EndOfStep:
      return Base::ValuesAt::EndOfStep;
    case CoefficientValues::Current:
      return Base::ValuesAt::Current;
    default:
      return Base::ValuesAt::Unknowns;
  }
}

/**
 * @brief Advection velocity of each replica, from the coefficients of its row block or of the block
 * given by VelocityDecl::of. At least one replica must be advected.
 *
 * @tparam VARS Variables of the problem
 * @param decl Declaration of the velocity
 * @param data Data of the equations
 */
template <class VARS>
void PointIntegratorBase<VARS>::setup_velocity(const VelocityDecl& decl, EquationsData& data) {
  const int n = data.rows.size();
  this->velocity_dim_ = this->u_old_[0].ParFESpace()->GetParMesh()->SpaceDimension();
  std::string grad_symbol;
  if (this->params_.has_parameter("velocity_gradient")) {
    grad_symbol = this->params_.template get_param_value<std::string>("velocity_gradient");
  }
  // Sized once: prepare_on_mesh keeps the address of the coefficients
  data.velocity.assign(static_cast<std::size_t>(n), VelocityField());
  data.velocity_values.resize(static_cast<std::size_t>(n));
  bool advected = false;
  for (int r = 0; r < n; ++r) {
    const int block = decl.block().has_value() ? decl.block()->block(r) : data.rows.block(r);
    // Domain coefficients, also on a boundary (no bdr_id)
    const auto get_coef = [this, block](GlossaryType type, int id) {
      return this->get_coefficient(block, type, static_cast<unsigned int>(id));
    };
    VelocityField& velocity = data.velocity[static_cast<std::size_t>(r)];
    if (!velocity.configure(this->integrator_name_, block, this->velocity_dim_, get_coef,
                            grad_symbol, this->aux_infos_)) {
      continue;
    }
    advected = true;
    this->needs_element_values_ = this->needs_element_values_ || velocity.needs_aux_values();
    this->jacobian_needs_element_values_ =
        this->jacobian_needs_element_values_ || velocity.needs_aux_values();
  }
  MFEM_VERIFY(advected, "Error in " + this->integrator_name_ +
                            ": no advected variable (Velocity or VelocityPrefactor coefficients "
                            "are expected). Please check your data.");
}

/**
 * @brief Auxiliary variables: index of each one, or of each member of a family.
 *
 * @tparam VARS Variables of the problem
 * @param equations Declarations of the equations
 * @param data Data of the equations
 */
template <class VARS>
void PointIntegratorBase<VARS>::setup_auxiliaries(const EquationsDecl& equations,
                                                  EquationsData& data) {
  // The families of the equations have the same qualifiers
  std::optional<std::vector<std::string>> qualifiers;
  for (const AuxDecl& aux : equations.aux) {
    data.aux_offsets.push_back(static_cast<int>(data.aux_indices.size()));
    if (!aux.is_family()) {
      data.aux_indices.push_back(find_aux(aux, this->aux_infos_, this->integrator_name_));
      continue;
    }
    std::vector<std::string> names;
    for (const auto& [name, index] :
         find_aux_family(aux, this->aux_infos_, this->integrator_name_)) {
      names.push_back(name);
      data.aux_indices.push_back(index);
    }
    MFEM_VERIFY(!qualifiers.has_value() || *qualifiers == names,
                "Error in " + this->integrator_name_ +
                    ": the families of auxiliary variables must have the same qualifiers.");
    qualifiers = std::move(names);
  }
  data.aux_offsets.push_back(static_cast<int>(data.aux_indices.size()));
  if (equations.aux.empty()) return;

  MFEM_VERIFY(!this->on_boundary_, "Error in " + this->integrator_name_ +
                                       ": auxiliary variables are not available on a "
                                       "boundary.");
  MFEM_VERIFY(this->aux_old_gf_.size() == this->aux_gf_.size(),
              "Error in " + this->integrator_name_ +
                  ": the auxiliary variables at the beginning of the step are required.");
  this->needs_aux_ = true;
  this->jacobian_needs_aux_ = this->jacobian_needs_aux_ || equations.has_jacobian;
}

/**
 * @brief Variational free energy: coefficient of the first block, whose variables are the first
 * blocks of the integrator (see variational_at_points).
 *
 * @tparam VARS Variables of the problem
 * @param decl Declaration of the variational energy
 * @param data Data of the equations
 */
template <class VARS>
void PointIntegratorBase<VARS>::setup_energy(const EnergyDecl& decl, EquationsData& data) {
  MFEM_VERIFY(decl.variables.begin == 0,
              "Error in " + this->integrator_name_ +
                  ": the variables of a variational free energy must be the first blocks.");
  data.energy = this->get_coefficient(decl.variables.begin, decl.type, decl.id);
  MFEM_VERIFY(data.energy.has_value() && data.energy->is_variational(),
              "Error in " + this->integrator_name_ +
                  ": a variational free energy is expected on block " +
                  std::to_string(decl.variables.begin) + ".");
  data.energy_variables = decl.variables;
  this->expect_type(decl.type);
  this->needs_element_values_ = true;
  this->jacobian_needs_element_values_ = true;
  data.energy_isotropic = data.energy->is_isotropic() && !data.energy->is_explicit();
  // The theta-scheme acts on the interpolated fields: an energy which is not isotropic is
  // evaluated with u and cannot follow it
  MFEM_VERIFY(this->theta_ == 1. || data.energy_isotropic,
              "Error in " + this->integrator_name_ +
                  ": the theta-scheme requires an isotropic gradient energy.");
}

/**
 * @brief Adds a type required in the coefficients of each block, if new.
 *
 * @tparam VARS Variables of the problem
 * @param type Type of coefficient
 */
template <class VARS>
void PointIntegratorBase<VARS>::expect_type(const GlossaryType type) {
  if (std::ranges::find(this->expected_types_, type) == this->expected_types_.end()) {
    this->expected_types_.push_back(type);
  }
}

/**
 * @brief Slot of an interpolated field, added if new.
 *
 * @tparam VARS Variables of the problem
 * @param block Block
 * @param instant Instant of the values
 * @return Index of the slot
 */
template <class VARS>
int PointIntegratorBase<VARS>::slot_of(const int block, const Instant instant) {
  const auto found = std::ranges::find_if(
      this->slots_, [&](const Slot& s) { return s.block == block && s.instant == instant; });
  if (found != this->slots_.end()) return static_cast<int>(found - this->slots_.begin());
  this->slots_.push_back(Slot{block, instant});
  this->slot_dofs_.emplace_back();
  this->slot_ptr_.push_back(nullptr);
  return static_cast<int>(this->slots_.size()) - 1;
}

//////////////////////////////////////////////////////////////////////////////
// End of init(): coefficients evaluated on the local mesh, blocks of the Jacobian
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief End of init(): checks the types of the coefficients, then declares those evaluated at all
 * the integration points of the local mesh.
 *
 * @tparam VARS Variables of the problem
 */
template <class VARS>
void PointIntegratorBase<VARS>::init_coefficients() {
  // Coefficients given in the data: all of a type required by the system, in every block (a
  // boundary integrator looks up only the coefficients of its block and boundary)
  if (!this->on_boundary_ && !this->expected_types_.empty()) {
    this->check_coefficient_types(this->expected_types_);
  }

  // Coefficients at the previous state: implicit Euler (u_old) or BDF2 (history of the step).
  // With SDIRK, u_old is not the previous state. |time_step|: the integrator is also built at
  // the initialization, with the time step of TimeDiscretization (-1 if given by a function)
  const bool bdf2 = this->multistep_history_.has_value();
  const bool previous_state = std::ranges::any_of(this->equations_data_, [](const auto& data) {
    return std::ranges::any_of(data.previous_state, [](const bool b) { return b; });
  });
  if (previous_state) {
    const double dt = this->time_step_;
    MFEM_VERIFY(bdf2 || std::abs(dt - this->get_physical_time_step()) <= 1.e-12 * std::abs(dt),
                "Error in " + this->integrator_name_ + ": implicit Euler or BDF2 only.");
  }
  if (previous_state && bdf2) {
    const auto& history = *this->multistep_history_;
    MFEM_VERIFY(
        history.u_n.size() == this->nb_blk_ && history.u_nm1.size() == this->nb_blk_,
        "Error in " + this->integrator_name_ + ": multistep history inconsistent with the blocks.");
    const auto ne = static_cast<std::size_t>(history.u_n[0].ParFESpace()->GetNE());
    for (EquationsData& data : this->equations_data_) {
      const auto nc = static_cast<std::size_t>(data.nb_coefficients);
      data.previous_state_values.assign(data.coefficients.size(), {});
      for (std::size_t i = 0; i < data.coefficients.size(); ++i) {
        if (data.previous_state[i % nc]) data.previous_state_values[i].resize(ne);
      }
    }
  }

  this->structural_coupling();

  for (EquationsData& data : this->equations_data_) {
    const auto nc = static_cast<std::size_t>(data.nb_coefficients);
    for (std::size_t i = 0; i < data.coefficients.size(); ++i) {
      // BDF2: the previous state is computed with the history (prepare_previous_state)
      if (bdf2 && data.previous_state[i % nc]) continue;
      this->prepare_on_mesh(data.coefficients[i], data.var_blk[i], data.residual_outputs[i % nc],
                            data.jacobian_outputs[i % nc], this->coefficient_aux(data, i % nc),
                            data.values_at[i % nc]);
    }
    // Advection velocity: components or prefactor, value only (residual and Jacobian)
    for (VelocityField& velocity : data.velocity) {
      this->for_each_velocity_coefficient(velocity, [&](::Coefficient& c) {
        this->prepare_on_mesh(c, 0, Base::CoefValue, Base::CoefValue, this->aux_gf_);
      });
    }
  }

  this->setup_residual_on_mesh();
}

/**
 * @brief Calls f(coefficient) for the components of the velocity, or for its prefactor (Gradient
 * mode). Nothing for an inactive velocity.
 *
 * @tparam VARS Variables of the problem
 * @tparam F Type of the function
 * @param velocity Velocity of a replica
 * @param f Function to call
 */
template <class VARS>
template <class F>
void PointIntegratorBase<VARS>::for_each_velocity_coefficient(VelocityField& velocity, F&& f) {
  if (velocity.mode() == VelocityField::Mode::Components) {
    for (int d = 0; d < this->velocity_dim_; ++d) f(velocity.component(d));
  } else if (velocity.active()) {
    f(velocity.prefactor());
  }
}

/**
 * @brief Blocks (row, column) of the Jacobian which may receive a contribution, whatever the values
 * (coupled_).
 *
 * Columns of a row: members of its fields, variables of its energy and of its coefficients derived
 * by the Jacobian. mfem::BlockNonlinearForm keeps the sparsity of the first assembly, where a value
 * may vanish (e.g. k = 0 at the first Newton iteration): the blocks are sized from this structure,
 * not from the values.
 *
 * @tparam VARS Variables of the problem
 */
template <class VARS>
void PointIntegratorBase<VARS>::structural_coupling() {
  const int nb = static_cast<int>(this->nb_blk_);
  this->coupled_.assign(static_cast<std::size_t>(nb * nb), 0);
  const auto couple = [&](const int row, const int col) {
    if (row >= 0 && row < nb && col >= 0 && col < nb) {
      this->coupled_[static_cast<std::size_t>(row * nb + col)] = 1;
    }
  };
  const unsigned int derivatives = Base::CoefFirstDerivative | Base::CoefSecondDerivative;
  for (const EquationsData& data : this->equations_data_) {
    const auto nc = static_cast<std::size_t>(data.nb_coefficients);
    for (int r = 0; r < data.rows.size(); ++r) {
      const int row = data.rows.block(r);
      if (data.lumped) {
        couple(row, row);
        continue;
      }
      for (int m = 0; m < data.nb_members; ++m) {
        couple(row, data.field_blocks[static_cast<std::size_t>(r * data.nb_members + m)]);
      }
      if (data.energy.has_value()) {
        for (int v = data.energy_variables.begin; v < data.energy_variables.end; ++v) {
          couple(row, v);
        }
      }
      for (std::size_t c = 0; c < nc; ++c) {
        const std::size_t i = static_cast<std::size_t>(r) * nc + c;
        const ::Coefficient& coef = data.coefficients[i];
        if ((data.jacobian_outputs[c] & derivatives) == 0u) continue;
        if (coef.is_scalar() || coef.is_file() || coef.is_explicit()) continue;
        if (coef.is_single_variable()) {
          couple(row, data.var_blk[i]);
          continue;
        }
        // Several variables: the first blocks (all of them if their number is not known); none
        // for a function of the auxiliary variables, coordinates or time only
        const int nv = coef.has_batch() ? std::min(coef.batch_nb_variables(), nb) : nb;
        for (int v = 0; v < nv; ++v) couple(row, v);
      }
    }
  }
}

}  // namespace weak_form
