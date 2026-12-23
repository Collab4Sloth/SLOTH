/**
 * @file PointIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Integrator of a physics described by the weak form of its equations at the quadrature
 * points: one element loop for all the equations of its system
 * @version 0.1
 * @date 2026-12-13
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
#include <list>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "Integrators/WeakForm/PointIntegrator.hpp"

namespace weak_form {

template <class VARS, PhysicsSystem Physics>
PointIntegrator<VARS, Physics>::PointIntegrator(Geometry geometry, const double time_step,
                                                const std::vector<mfem::ParGridFunction>& u_old,
                                                const std::vector<mfem::ParGridFunction>& aux_old,
                                                const Parameters& params,
                                                std::vector<VARS*> auxvars,
                                                const std::vector<Coefficients>& coefficients)
    : Base(geometry, time_step, u_old, aux_old, params, auxvars, coefficients) {
  this->integrator_name_ = Physics::name;
  this->point_gradients_ = uses_gradients<Physics>();
}

template <class VARS, PhysicsSystem Physics>
PointIntegrator<VARS, Physics>::PointIntegrator(Geometry geometry, const double time_step,
                                                const std::vector<mfem::ParGridFunction>& u_old,
                                                const std::vector<mfem::ParGridFunction>& aux_old,
                                                const Parameters& params,
                                                std::vector<VARS*> auxvars,
                                                const std::vector<Coefficients>& coefficients,
                                                const unsigned int block,
                                                const unsigned int bdr_id)
  requires(on_boundary<Physics>())
    : PointIntegrator(geometry, time_step, u_old, aux_old, params, std::move(auxvars),
                      coefficients) {
  this->boundary_block_ = static_cast<int>(block);
  this->bdr_id_ = static_cast<int>(bdr_id);
}

template <class VARS, PhysicsSystem Physics>
bool PointIntegrator<VARS, Physics>::supports_theta() const {
  if constexpr (requires { Physics::supports_theta; }) {
    return Physics::supports_theta;
  } else {
    return false;
  }
}

template <class VARS, PhysicsSystem Physics>
std::vector<std::pair<int, int>> PointIntegrator<VARS, Physics>::time_derivative_map() const {
  const Blocks blocks(static_cast<int>(this->nb_blk_));
  if constexpr (requires { Physics::time_derivative_map(blocks); }) {
    return Physics::time_derivative_map(blocks);
  } else {
    return {};
  }
}

//////////////////////////////////////////////////////////////////////////////
// Composition of the system
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Builds the system of the physics on the blocks of the integrator, resolves the fields
 * and the coefficients of each replica of its equations, and declares the coefficients evaluated
 * at all the quadrature points of the local mesh (outputs given by their use, see
 * CoefficientUse).
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::init() {
  const int dim =
      this->u_old_.empty() ? 0 : this->u_old_[0].ParFESpace()->GetParMesh()->Dimension();
  this->system_.emplace(make_system<Physics>(
      Blocks(static_cast<int>(this->nb_blk_), this->boundary_block_, dim, this->geometry_),
      this->params_));
  if constexpr (requires { Physics::check(this->coefficients_); }) {
    Physics::check(this->coefficients_);
  }
  this->for_each_equations([this](const auto& equations, ResolvedEquations& resolved) {
    this->resolve(equations, resolved);
  });

  // Coefficients given in the data: all of a type required by the system, in every block (a
  // boundary integrator looks up only the coefficients of its block and boundary)
  if (!on_boundary<Physics>() && !this->expected_types_.empty()) {
    this->check_coefficient_types(this->expected_types_);
  }

  // Coefficients at the previous state: implicit Euler (u_old) or BDF2 (history of the step).
  // With SDIRK, u_old is not the previous state. |time_step|: the integrator is also built at
  // the initialization, with the time step of TimeDiscretization (-1 if given by a function)
  const bool bdf2 = this->multistep_history_.has_value();
  const bool previous_state = std::ranges::any_of(this->resolved_, [](const auto& resolved) {
    return std::ranges::any_of(resolved.previous_state, [](const bool b) { return b; });
  });
  if (previous_state) {
    const double dt = this->time_step_;
    MFEM_VERIFY(bdf2 || std::abs(dt - this->get_physical_time_step()) <= 1.e-12 * std::abs(dt),
                "Error in " + this->integrator_name_ + ": implicit Euler or BDF2 only.");
  }
  if (previous_state && bdf2) {
    const auto& history = *this->multistep_history_;
    MFEM_VERIFY(history.u_n.size() == this->nb_blk_ && history.u_nm1.size() == this->nb_blk_,
                "Error in " + this->integrator_name_ +
                    ": multistep history inconsistent with the blocks.");
    const auto ne = static_cast<std::size_t>(history.u_n[0].ParFESpace()->GetNE());
    for (ResolvedEquations& resolved : this->resolved_) {
      const auto nc = static_cast<std::size_t>(resolved.nb_coefficients);
      resolved.previous_state_values.assign(resolved.coefficients.size(), {});
      for (std::size_t i = 0; i < resolved.coefficients.size(); ++i) {
        if (resolved.previous_state[i % nc]) resolved.previous_state_values[i].resize(ne);
      }
    }
  }

  this->structural_coupling();

  for (ResolvedEquations& resolved : this->resolved_) {
    const auto nc = static_cast<std::size_t>(resolved.nb_coefficients);
    for (std::size_t i = 0; i < resolved.coefficients.size(); ++i) {
      // BDF2: the previous state is computed with the history (previous_state_at_points)
      if (bdf2 && resolved.previous_state[i % nc]) continue;
      this->prepare_on_mesh(resolved.coefficients[i], resolved.var_blk[i],
                            resolved.residual_outputs[i % nc], resolved.jacobian_outputs[i % nc],
                            this->coefficient_aux(resolved, i % nc), resolved.values_at[i % nc]);
    }
    // Advection velocity: components or prefactor, value only (residual and Jacobian)
    for (VelocityField& velocity : resolved.velocity) {
      this->for_each_velocity_coefficient(velocity, [&](::Coefficient& c) {
        this->prepare_on_mesh(c, 0, Base::CoefValue, Base::CoefValue, this->aux_gf_);
      });
    }
  }
}

/**
 * @brief Blocks (row, column) of the Jacobian which may receive a contribution, whatever the
 * values (coupled_): the members of the fields of the row, the variables of the variational
 * energy of its equations, and the variables of its coefficients whose derivatives are read by
 * the Jacobian (not constant, from a file or explicit). The values may vanish at an assembly and
 * not at the next one (e.g. the derivatives of the coefficients of Rate, multiplied by k = 0 at
 * the first Newton iteration): mfem::BlockNonlinearForm keeps the sparsity of its matrices from
 * the first assembly, so the blocks are sized from this structure, not from the values.
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::structural_coupling() {
  const int nb = static_cast<int>(this->nb_blk_);
  this->coupled_.assign(static_cast<std::size_t>(nb * nb), 0);
  const auto couple = [&](const int row, const int col) {
    if (row >= 0 && row < nb && col >= 0 && col < nb) {
      this->coupled_[static_cast<std::size_t>(row * nb + col)] = 1;
    }
  };
  const unsigned int derivatives = Base::CoefFirstDerivative | Base::CoefSecondDerivative;
  for (const ResolvedEquations& resolved : this->resolved_) {
    const auto nc = static_cast<std::size_t>(resolved.nb_coefficients);
    for (int r = 0; r < resolved.rows.size(); ++r) {
      const int row = resolved.rows.block(r);
      if (resolved.lumped) {
        couple(row, row);
        continue;
      }
      for (int m = 0; m < resolved.nb_members; ++m) {
        couple(row, resolved.field_blocks[static_cast<std::size_t>(r * resolved.nb_members + m)]);
      }
      if (resolved.energy.has_value()) {
        for (int v = resolved.energy_variables.begin; v < resolved.energy_variables.end; ++v) {
          couple(row, v);
        }
      }
      for (std::size_t c = 0; c < nc; ++c) {
        const std::size_t i = static_cast<std::size_t>(r) * nc + c;
        const ::Coefficient& coef = resolved.coefficients[i];
        if ((resolved.jacobian_outputs[c] & derivatives) == 0u) continue;
        if (coef.is_scalar() || coef.is_file() || coef.is_explicit()) continue;
        if (coef.is_single_variable()) {
          couple(row, resolved.var_blk[i]);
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

/**
 * @brief Resolves one Equations of the system: interpolated field and block of each field,
 * SLOTH coefficient of each coefficient, for each replica (row block) of the equations.
 */
template <class VARS, PhysicsSystem Physics>
template <class Integrand>
void PointIntegrator<VARS, Physics>::resolve(const Equations<Integrand>& equations,
                                             ResolvedEquations& resolved) {
  const int n = equations.rows.size();
  const int nf = static_cast<int>(equations.fields.size());
  const int nc = static_cast<int>(equations.coefficients.size());
  resolved.rows = equations.rows;
  resolved.nb_fields = nf;
  resolved.nb_coefficients = nc;

  // Members of the fields: the family for All, the member of the replica otherwise
  for (const FieldDecl& field : equations.fields) {
    MFEM_VERIFY(field.all || field.family.size() == n,
                "Error in " + this->integrator_name_ +
                    ": a family of fields must have the size of the rows of its equations.");
    resolved.field_offsets.push_back(resolved.nb_members);
    resolved.nb_members += field.all ? field.family.size() : 1;
  }
  resolved.field_offsets.push_back(resolved.nb_members);
  resolved.lumped = equations.lumped;
  if (equations.lumped) {
    MFEM_VERIFY(has_jacobian<Integrand>(),
                "Error in " + this->integrator_name_ +
                    ": the integrand of a lumped mass term must have a Jacobian.");
    const bool one_field = nf == 1 && !equations.fields[0].all &&
                           equations.fields[0].family.begin == equations.rows.begin &&
                           equations.fields[0].family.end == equations.rows.end;
    MFEM_VERIFY(one_field, "Error in " + this->integrator_name_ +
                               ": a lumped mass term has one field, the family of its rows.");
    resolved.lumped_mass.resize(static_cast<std::size_t>(n));
  }
  for (const Coefficient& decl : equations.coefficients) {
    MFEM_VERIFY(!decl.block().has_value() || decl.block()->size() == n ||
                    decl.block()->size() == 1,
                "Error in " + this->integrator_name_ +
                    ": the family of from_block must have the size of the rows or the size 1.");
  }
  const unsigned int value = Base::CoefValue;
  const unsigned int first = Base::CoefFirstDerivative;
  const unsigned int second = Base::CoefSecondDerivative;
  for (const Coefficient& decl : equations.coefficients) {
    resolved.values_at.push_back(this->coefficient_values_at(decl.values()));
    resolved.theta_time.push_back(decl.theta_time());
    resolved.previous_auxiliaries.push_back(decl.previous_auxiliaries());
    resolved.previous_state.push_back(decl.previous_state());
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
    switch (decl.use()) {
      case CoefficientUse::Energy:
        resolved.residual_outputs.push_back(first);
        resolved.jacobian_outputs.push_back(first | second);
        break;
      case CoefficientUse::ValueOnly:
        resolved.residual_outputs.push_back(value);
        resolved.jacobian_outputs.push_back(value);
        break;
      case CoefficientUse::ResidualOnly:
        resolved.residual_outputs.push_back(value);
        resolved.jacobian_outputs.push_back(0u);
        break;
      default:
        resolved.residual_outputs.push_back(value);
        resolved.jacobian_outputs.push_back(value | first);
    }
    // At the previous state, or integrand without Jacobian: read by the residual only
    if (decl.previous_state() || !has_jacobian<Integrand>()) resolved.jacobian_outputs.back() = 0u;
  }

  for (int r = 0; r < n; ++r) {
    for (const FieldDecl& field : equations.fields) {
      const int first = field.all ? 0 : r;
      const int last = field.all ? field.family.size() : r + 1;
      for (int m = first; m < last; ++m) {
        const int block = field.family.block(m);
        resolved.field_blocks.push_back(block);
        resolved.field_slots.push_back(this->slot_of(block, field.instant));
      }
    }
    const int row = equations.rows.block(r);
    for (const Coefficient& decl : equations.coefficients) {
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
                                        " of the equation of block " + std::to_string(row) +
                                        boundary + " is missing.");
      MFEM_VERIFY(!coef->is_variational() || decl.accepts_variational(),
                  "Error in " + this->integrator_name_ +
                      ": variational coefficient not accepted by the equation of block " +
                      std::to_string(row) + ".");
      // The Jacobian of a variational coefficient reads the gradients of the columns
      MFEM_VERIFY(!coef->is_variational() || coef->is_explicit() || uses_gradients<Physics>(),
                  "Error in " + this->integrator_name_ +
                      ": a variational coefficient requires a physics with uses_gradients.");
      // At the previous state: explicit copy, evaluated at u_old (values {., u_old})
      if (decl.previous_state() && (coef->is_implicit() || coef->is_semi_implicit())) {
        coef->set_scheme(Scheme::Explicit);
      }
      const std::size_t c = resolved.coefficients.size() % static_cast<std::size_t>(nc);
      resolved.coefficients.push_back(*coef);
      const bool with_values = !coef->is_scalar() && !coef->is_file() && !coef->is_variational();
      this->needs_element_values_ = this->needs_element_values_ || with_values;
      const bool in_jacobian = resolved.jacobian_outputs[c] != 0u;
      this->jacobian_needs_element_values_ =
          this->jacobian_needs_element_values_ || (with_values && in_jacobian);
      resolved.var_blk.push_back(decl.variable().has_value() ? decl.variable()->block(r) : row);
    }
  }
  resolved.at_points.resize(resolved.coefficients.size());
  resolved.views.resize(resolved.coefficients.size());
  resolved.variational.resize(resolved.coefficients.size());
  resolved.point_data.resize(static_cast<std::size_t>(n));
  if (equations.velocity.has_value()) this->resolve_velocity(*equations.velocity, resolved);
  // Auxiliary variables: index among the auxiliary variables of the integrator, of each member
  // of a family; the families of the equations have the same qualifiers
  std::optional<std::vector<std::string>> qualifiers;
  for (const AuxDecl& aux : equations.aux) {
    resolved.aux_offsets.push_back(static_cast<int>(resolved.aux_indices.size()));
    if (!aux.is_family()) {
      resolved.aux_indices.push_back(resolve_aux(aux, this->aux_infos_, this->integrator_name_));
      continue;
    }
    std::vector<std::string> names;
    for (const auto& [name, index] :
         resolve_aux_family(aux, this->aux_infos_, this->integrator_name_)) {
      names.push_back(name);
      resolved.aux_indices.push_back(index);
    }
    MFEM_VERIFY(!qualifiers.has_value() || *qualifiers == names,
                "Error in " + this->integrator_name_ +
                    ": the families of auxiliary variables must have the same qualifiers.");
    qualifiers = std::move(names);
  }
  resolved.aux_offsets.push_back(static_cast<int>(resolved.aux_indices.size()));
  if (!equations.aux.empty()) {
    MFEM_VERIFY(!on_boundary<Physics>(), "Error in " + this->integrator_name_ +
                                             ": auxiliary variables are not available on a "
                                             "boundary.");
    MFEM_VERIFY(this->aux_old_gf_.size() == this->aux_gf_.size(),
                "Error in " + this->integrator_name_ +
                    ": the auxiliary variables at the beginning of the step are required.");
    this->needs_aux_ = true;
    this->jacobian_needs_aux_ = this->jacobian_needs_aux_ || has_jacobian<Integrand>();
  }

  // Variational free energy: variables = the first blocks of the integrator (see
  // variational_at_points), coefficient of the first block of the family
  if (equations.energy.has_value()) {
    const EnergyDecl& decl = *equations.energy;
    MFEM_VERIFY(decl.variables.begin == 0,
                "Error in " + this->integrator_name_ +
                    ": the variables of a variational free energy must be the first blocks.");
    resolved.energy = this->get_coefficient(decl.variables.begin, decl.type, decl.id);
    MFEM_VERIFY(resolved.energy.has_value() && resolved.energy->is_variational(),
                "Error in " + this->integrator_name_ +
                    ": a variational free energy is expected on block " +
                    std::to_string(decl.variables.begin) + ".");
    resolved.energy_variables = decl.variables;
    this->expect_type(decl.type);
    this->needs_element_values_ = true;
    this->jacobian_needs_element_values_ = true;
    resolved.energy_isotropic = resolved.energy->is_isotropic() && !resolved.energy->is_explicit();
    // The theta-scheme acts on the interpolated fields: an energy which is not isotropic is
    // evaluated with u and cannot follow it
    MFEM_VERIFY(this->theta_ == 1. || resolved.energy_isotropic,
                "Error in " + this->integrator_name_ +
                    ": the theta-scheme requires an isotropic gradient energy.");
  }
}

/// Type required in the data of each block, added if new
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::expect_type(const GlossaryType type) {
  if (std::ranges::find(this->expected_types_, type) == this->expected_types_.end()) {
    this->expected_types_.push_back(type);
  }
}

/// Interpolated field of the block at the instant, added if new
template <class VARS, PhysicsSystem Physics>
int PointIntegrator<VARS, Physics>::slot_of(const int block, const Instant instant) {
  const auto found = std::ranges::find_if(
      this->slots_, [&](const Slot& s) { return s.block == block && s.instant == instant; });
  if (found != this->slots_.end()) return static_cast<int>(found - this->slots_.begin());
  this->slots_.push_back(Slot{block, instant});
  this->slot_dofs_.emplace_back();
  this->slot_ptr_.push_back(nullptr);
  return static_cast<int>(this->slots_.size()) - 1;
}

/// Values of the variables given to a coefficient
template <class VARS, PhysicsSystem Physics>
typename SlothNLFormIntegrator<VARS>::ValuesAt
PointIntegrator<VARS, Physics>::coefficient_values_at(const CoefficientValues values) const {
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
 * @brief Advection velocity of each replica (see VelocityField), from the domain coefficients of
 * its row block or of the block given by VelocityDecl::of. At least one replica is advected.
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::resolve_velocity(const VelocityDecl& decl,
                                                      ResolvedEquations& resolved) {
  const int n = resolved.rows.size();
  this->velocity_dim_ = this->u_old_[0].ParFESpace()->GetParMesh()->SpaceDimension();
  std::string grad_symbol;
  if (this->params_.has_parameter("velocity_gradient")) {
    grad_symbol = this->params_.template get_param_value<std::string>("velocity_gradient");
  }
  // Sized once: prepare_on_mesh keeps the address of the coefficients
  resolved.velocity.assign(static_cast<std::size_t>(n), VelocityField());
  resolved.velocity_values.resize(static_cast<std::size_t>(n));
  bool advected = false;
  for (int r = 0; r < n; ++r) {
    const int block = decl.block().has_value() ? decl.block()->block(r) : resolved.rows.block(r);
    // Domain coefficients, also on a boundary (no bdr_id)
    const auto get_coef = [this, block](GlossaryType type, int id) {
      return this->get_coefficient(block, type, static_cast<unsigned int>(id));
    };
    VelocityField& velocity = resolved.velocity[static_cast<std::size_t>(r)];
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

/// Calls f(coefficient) for the velocity components (Components mode) or the prefactor
/// (Gradient mode); nothing for an inactive velocity
template <class VARS, PhysicsSystem Physics>
template <class F>
void PointIntegrator<VARS, Physics>::for_each_velocity_coefficient(VelocityField& velocity,
                                                                   F&& f) {
  if (velocity.mode() == VelocityField::Mode::Components) {
    for (int d = 0; d < this->velocity_dim_; ++d) f(velocity.component(d));
  } else if (velocity.active()) {
    f(velocity.prefactor());
  }
}

template <class VARS, PhysicsSystem Physics>
template <class F>
void PointIntegrator<VARS, Physics>::for_each_equations(F&& f) {
  this->for_each_equations(std::forward<F>(f), std::make_index_sequence<kNbEquations>{});
}

template <class VARS, PhysicsSystem Physics>
template <class F, std::size_t... I>
void PointIntegrator<VARS, Physics>::for_each_equations(F&& f, std::index_sequence<I...>) {
  (f(std::get<I>(this->system_->equations), this->resolved_[I]), ...);
}

//////////////////////////////////////////////////////////////////////////////
// Values on the element and at the points
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Integration rule of the element, shared by all the blocks of the operator: the rule
 * (integration_rule) of the block with the highest order p, i.e. order 2 p + order of the
 * transformation. The products of the shape functions of two blocks, of order p_row + p_column,
 * are integrated as accurately as those of this block. If all the blocks have the same order,
 * this is the rule of the first block, used to prepare the coefficients on the mesh.
 */
template <class VARS, PhysicsSystem Physics>
const mfem::IntegrationRule& PointIntegrator<VARS, Physics>::shared_integration_rule(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr) const {
  const mfem::FiniteElement* highest = el[0];
  for (int b = 1; b < el.Size(); ++b) {
    if (el[b]->GetOrder() > highest->GetOrder()) highest = el[b];
  }
  return this->integration_rule(*highest, Tr);
}

/**
 * @brief Coefficients of all the equations at the points of the element (outputs of the residual
 * or of the Jacobian),
 * element dofs of the interpolated fields and data of the points of each replica.
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::prepare_element(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::IntegrationRule& ir,
    const bool jacobian) {
  // BDF2: coefficients at the previous state, before prepare_element_values (their evaluation
  // with the dofs of u^n and u^{n-1} invalidates its tables)
  if (!jacobian && this->multistep_history_.has_value()) {
    this->previous_state_at_points(el, Tr, ir);
  }
  // {u, u_old} and auxiliary fields at the points: not needed if the coefficients are constant,
  // from a file or prepared on the mesh
  const bool needs_element_values =
      jacobian ? this->jacobian_needs_element_values_ : this->needs_element_values_;
  if (needs_element_values && !this->values_prepared_on_mesh(Tr.ElementNo, ir)) {
    this->prepare_element_values(el, Tr, elfun, this->aux_gf_, ir);
  }
  this->set_theta_time();
  for (ResolvedEquations& resolved : this->resolved_) {
    const auto nc = static_cast<std::size_t>(resolved.nb_coefficients);
    for (std::size_t i = 0; i < resolved.coefficients.size(); ++i) {
      const int row = resolved.rows.block(static_cast<int>(i / nc));
      CoefficientAtPoints& out = resolved.at_points[i];
      const unsigned int outputs =
          jacobian ? resolved.jacobian_outputs[i % nc] : resolved.residual_outputs[i % nc];
      if (outputs == 0u) continue;  // residual_only: not read by the Jacobian
      if (resolved.coefficients[i].is_variational()) {
        this->variational_coefficient_view(resolved, i, el, Tr, ir, elfun, outputs);
        continue;
      }
      if (!resolved.previous_state_values.empty() && resolved.previous_state[i % nc]) {
        // BDF2: previous state of the element (previous_state_at_points)
        const StateValues& state =
            resolved.previous_state_values[i][static_cast<std::size_t>(Tr.ElementNo)];
        out.nb = state.nb;
        out.is_explicit = true;
        out.F = state.F;
        out.dF = state.dF;
        resolved.views[i] = CoefficientView{out.F.data(), out.dF.data(),       out.d2F.data(),
                                            out.nb,       resolved.var_blk[i], out.is_explicit};
        continue;
      }
      this->eval_coefficient_at_points(resolved.coefficients[i], resolved.var_blk[i], outputs,
                                       *el[row], Tr, ir, elfun,
                                       this->coefficient_aux(resolved, i % nc), out,
                                       resolved.values_at[i % nc]);
      resolved.views[i] = CoefficientView{out.F.data(), out.dF.data(),       out.d2F.data(),
                                          out.nb,       resolved.var_blk[i], out.is_explicit};
    }
  }
  this->restore_time();
  this->velocity_at_points(el, Tr, ir, elfun);
  // Auxiliary variables at the points, current and at the beginning of the step
  const bool needs_aux = jacobian ? this->jacobian_needs_aux_ : this->needs_aux_;
  if (needs_aux) {
    // Gradients of the current values if the physics uses gradients
    mfem::Vector* aux_gradients = uses_gradients<Physics>() ? &this->aux_gradients_ : nullptr;
    this->auxiliary_fields_at_points(*el[0], Tr, ir, this->aux_gf_, this->aux_values_,
                                     aux_gradients);
    this->auxiliary_fields_at_points(*el[0], Tr, ir, this->aux_old_gf_, this->aux_old_values_,
                                     nullptr);
  }
  // Variational free energies (all the blocks on the same finite element)
  for (ResolvedEquations& resolved : this->resolved_) {
    if (!resolved.energy.has_value()) continue;
    MFEM_VERIFY(this->same_finite_elements(el),
                "Error in " + this->integrator_name_ +
                    ": all the blocks must be on the same finite element space.");
    VariationalAtPoints& v = resolved.energy_at_points;
    this->variational_at_points(*resolved.energy, resolved.energy_variables.size(),
                                resolved.energy_isotropic, *el[0], Tr, ir, elfun, this->aux_gf_,
                                jacobian, v);
    EnergyView& e = resolved.energy_view;
    e.df_dvar = v.df_dvar.HostRead();
    e.df_dgrad = v.df_dgrad.HostRead();
    e.d2f_dvar2 = v.d2f_dvar2.HostRead();
    e.d2f_dvar_dgrad = v.d2f_dvar_dgrad.HostRead();
    e.d2f_dgrad2 = v.d2f_dgrad2.HostRead();
    e.kappa = v.kappa.HostRead();
    e.nb = v.nb;
    e.dim = v.dim;
    e.first_block = resolved.energy_variables.begin;
    e.isotropic = v.isotropic;
    e.with_second_derivatives = v.with_second_derivatives;
  }
  for (std::size_t s = 0; s < this->slots_.size(); ++s) {
    this->slot_ptr_[s] = &this->slot_dofs(static_cast<int>(s), Tr, elfun);
  }

  // Data of the points, the same for all the points of the element (values and gradients of the
  // slots sized here: their addresses do not change during the loop over the points)
  const int dim = Tr.GetSpaceDim();
  const int ns = static_cast<int>(this->slots_.size());
  this->values_.SetSize(ns);
  this->gradients_.SetSize(ns * dim);
  const double dt = this->get_physical_time_step();
  for (ResolvedEquations& resolved : this->resolved_) {
    for (int r = 0; r < resolved.rows.size(); ++r) {
      PointData& d = resolved.point_data[static_cast<std::size_t>(r)];
      d.dim = dim;
      d.values = this->values_.GetData();
      d.gradients = uses_gradients<Physics>() ? this->gradients_.GetData() : nullptr;
      d.field_slots = resolved.field_slots.data() + r * resolved.nb_members;
      d.field_blocks = resolved.field_blocks.data() + r * resolved.nb_members;
      d.field_offsets = resolved.field_offsets.data();
      d.nb_fields = resolved.nb_fields;
      d.coefficients = resolved.views.data() + r * resolved.nb_coefficients;
      d.nb_coefficients = resolved.nb_coefficients;
      d.energy = resolved.energy.has_value() ? &resolved.energy_view : nullptr;
      const auto ur = static_cast<std::size_t>(r);
      const bool advected = ur < resolved.velocity.size() && resolved.velocity[ur].active();
      d.velocity = advected ? resolved.velocity_values[ur].data() : nullptr;
      d.normals = this->normals_.empty() ? nullptr : this->normals_.data();
      d.aux_values = needs_aux ? this->aux_values_.HostRead() : nullptr;
      d.aux_old_values = needs_aux ? this->aux_old_values_.HostRead() : nullptr;
      d.nb_aux_fields = static_cast<int>(this->aux_gf_.size());
      d.aux_gradients =
          needs_aux && uses_gradients<Physics>() ? this->aux_gradients_.HostRead() : nullptr;
      d.aux_indices = resolved.aux_indices.data();
      d.aux_offsets = resolved.aux_offsets.data();
      d.nb_aux = static_cast<int>(resolved.aux_offsets.size()) - 1;
      d.theta = this->theta_;
      d.dt = dt;
      d.time_step = this->time_step_;
      d.replica = r;
    }
  }
}

/// Element dofs of each block of the state (state_dofs_, state_ptr_), as
/// mfem::BlockNonlinearForm
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::state_dofs(const std::vector<mfem::ParGridFunction>& state,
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
 * @brief BDF2 (history of the step): coefficients at the previous state (at_previous_state),
 * a F(u^n) - b F(u^{n-1}) at the points of the element (value and first derivatives, outputs of
 * the residual), computed at the first assembly of the element in the step and kept for the
 * Newton iterations (the integrator is built for each step). Since a - b = 1, a quantity
 * conserved by the scheme at the points is conserved by its integral.
 *
 * @remark The auxiliary fields are those given to the integrator (t^n), for u^n and u^{n-1}.
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::previous_state_at_points(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir) {
  const auto& history = *this->multistep_history_;
  const auto elem = static_cast<std::size_t>(Tr.ElementNo);
  for (ResolvedEquations& resolved : this->resolved_) {
    if (resolved.previous_state_values.empty()) continue;
    const auto nc = static_cast<std::size_t>(resolved.nb_coefficients);
    for (std::size_t i = 0; i < resolved.coefficients.size(); ++i) {
      if (!resolved.previous_state[i % nc]) continue;
      MFEM_VERIFY(elem < resolved.previous_state_values[i].size(),
                  "Error in " + this->integrator_name_ + ": element out of the mesh.");
      StateValues& state = resolved.previous_state_values[i][elem];
      if (!state.F.empty() || !state.dF.empty()) continue;  // computed for this step
      const int row = resolved.rows.block(static_cast<int>(i / nc));
      const unsigned int outputs = resolved.residual_outputs[i % nc];
      const std::pair<const std::vector<mfem::ParGridFunction>*, double> states[] = {
          {&history.u_n, history.a}, {&history.u_nm1, -history.b}};
      for (const auto& [u, factor] : states) {
        this->state_dofs(*u, Tr.ElementNo);
        this->eval_coefficient_with_dofs(resolved.coefficients[i], resolved.var_blk[i], outputs,
                                         *el[row], Tr, ir, this->state_ptr_,
                                         this->coefficient_aux(resolved, i % nc),
                                         this->state_at_points_);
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
 * @brief Variational coefficient i (or_variational) at the points of the element and its view:
 * value and, for the Jacobian of a coefficient which is not explicit, derivatives with respect
 * to the blocks (dF, zero for the blocks which are not variables) and to their gradients
 * (dF_dgrad). Variables: the first blocks, with the values of the coefficient (values_at).
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::variational_coefficient_view(
    ResolvedEquations& resolved, const std::size_t i,
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir, const mfem::Array<const mfem::Vector*>& elfun,
    const unsigned int outputs) {
  const auto nc = static_cast<std::size_t>(resolved.nb_coefficients);
  const ::Coefficient& coef = resolved.coefficients[i];
  VariationalAtPoints& v = resolved.variational[i];
  const bool derivatives = (outputs & Base::CoefFirstDerivative) != 0u;
  this->variational_coefficient_at_points(coef, *el[0], Tr, ir, elfun, this->aux_gf_,
                                          resolved.values_at[i % nc], derivatives, v);

  // Outputs with the layout of eval_coefficient_at_points: F [q], dF [q nb + b]
  CoefficientAtPoints& out = resolved.at_points[i];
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
  CoefficientView view{out.F.data(),  out.dF.data(),        out.d2F.data(),
                       out.nb,        resolved.var_blk[i], out.is_explicit};
  if (with_derivatives) {
    view.dF_dgrad = v.df_dgrad.HostRead();
    view.grad_nb = v.nb;
    view.dim = v.dim;
  }
  resolved.views[i] = view;
}

/**
 * @brief Element dofs of the interpolated field s: u (current, or theta = 1),
 * theta u + (1 - theta) u_old (theta-scheme) or u_old.
 */
template <class VARS, PhysicsSystem Physics>
const mfem::Vector& PointIntegrator<VARS, Physics>::slot_dofs(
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
 * @brief Theta-scheme: time of the coefficients declared at_theta_time shifted to
 * t - (1 - theta) dt, t being the time of the step (end of the step), until restore_time.
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::set_theta_time() {
  this->saved_times_.clear();
  if (this->theta_ == 1.) return;
  const double shift = (1. - this->theta_) * this->get_physical_time_step();
  for (ResolvedEquations& resolved : this->resolved_) {
    const auto nc = static_cast<std::size_t>(resolved.nb_coefficients);
    for (std::size_t i = 0; i < resolved.coefficients.size(); ++i) {
      if (!resolved.theta_time[i % nc]) continue;
      ::Coefficient& coef = resolved.coefficients[i];
      const double t = coef.get_time();
      this->saved_times_.push_back(t);
      coef.set_time(t - shift);
    }
  }
}

/// Times of the coefficients shifted by set_theta_time restored (same order)
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::restore_time() {
  if (this->saved_times_.empty()) return;
  std::size_t k = 0;
  for (ResolvedEquations& resolved : this->resolved_) {
    const auto nc = static_cast<std::size_t>(resolved.nb_coefficients);
    for (std::size_t i = 0; i < resolved.coefficients.size(); ++i) {
      if (!resolved.theta_time[i % nc]) continue;
      resolved.coefficients[i].set_time(this->saved_times_[k++]);
    }
  }
  this->saved_times_.clear();
}

/**
 * @brief Advection velocity of each advected replica at the points of the element (see
 * VelocityField), as the former advection integrators: components, or prefactor times the
 * gradient of the auxiliary field (taken in the adjacent element on a boundary). On a boundary
 * element of an advection physics, unit outward normals n = (CalcOrtho normal) / |J|, |J| being
 * carried by the weight of the point.
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::velocity_at_points(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir, const mfem::Array<const mfem::Vector*>& elfun) {
  const int nip = ir.GetNPoints();
  const int dim = this->velocity_dim_;
  bool has_velocity = false;
  for (ResolvedEquations& resolved : this->resolved_) {
    for (std::size_t r = 0; r < resolved.velocity.size(); ++r) {
      VelocityField& velocity = resolved.velocity[r];
      if (!velocity.active()) continue;
      has_velocity = true;
      std::vector<double>& v = resolved.velocity_values[r];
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
  if constexpr (on_boundary<Physics>()) {
    if (!has_velocity) return;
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

template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::prepare_quadrature_points(
    const mfem::Array<mfem::FiniteElementSpace*>& fes, const mfem::BlockVector& x,
    const typename SlothNLFormIntegrator<VARS>::Assembly assembly,
    const mfem::Array<int>* bdr_marker) {
  this->set_theta_time();
  Base::prepare_quadrature_points(fes, x, assembly, bdr_marker);
  this->restore_time();
}

/// Values and physical gradients of the slots at the current point (shape functions of the
/// blocks computed by calc_block_shapes, values_ and gradients_ sized by prepare_element)
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::interpolate_slots(const int dim) {
  const int ns = static_cast<int>(this->slots_.size());
  for (int s = 0; s < ns; ++s) {
    const int block = this->slots_[static_cast<std::size_t>(s)].block;
    const mfem::Vector& dofs = *this->slot_ptr_[static_cast<std::size_t>(s)];
    this->values_(s) = this->block_shape(block) * dofs;
    if constexpr (uses_gradients<Physics>()) {
      mfem::Vector grad(this->gradients_.GetData() + s * dim, dim);
      this->block_dshape(block).MultTranspose(dofs, grad);
    }
  }
}

//////////////////////////////////////////////////////////////////////////////
// Assembly
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Residual of all the equations: at each point, R(psi) of each replica added to its row,
 * elvect += w (R.psi psi + R.grad_psi . grad(psi)).
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  const int dim = Tr.GetSpaceDim();
  const mfem::IntegrationRule& ir = this->shared_integration_rule(el, Tr);
  for (int b = 0; b < el.Size(); ++b) {
    elvect[b]->SetSize(el[b]->GetDof());
    *elvect[b] = 0.;
  }
  this->prepare_element(el, Tr, elfun, ir, false);
  this->prepare_block_shapes(el, dim);
  this->start_lumped_masses(el);

  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    this->set_int_point(Tr, ip);
    this->calc_block_shapes(el, Tr, ip);
    this->interpolate_slots(dim);
    const double w = this->point_weight(Tr, ip);
    this->for_each_equations([&](const auto& equations, const ResolvedEquations& resolved) {
      using Integrand = typename std::decay_t<decltype(equations)>::IntegrandType;
      for (int r = 0; r < resolved.rows.size(); ++r) {
        const int row = resolved.rows.block(r);
        const Point<Integrand> p(resolved.point_data[static_cast<std::size_t>(r)], q);
        if (resolved.lumped) {
          this->add_lumped_mass(p, resolved, r, w);
          continue;
        }
        WeakForm R;
        Integrand::residual(p, R);
        elvect[row]->Add(w * R.psi, this->block_shape(row));
        if constexpr (uses_gradients<Physics>()) {
          mfem::Vector f(R.grad_psi.c, dim);
          this->block_dshape(row).AddMult_a(w, f, *elvect[row]);
        }
      }
    });
  }
  // Lumped mass terms: R_a += m_a u_a, u the field of the replica
  for (const ResolvedEquations& resolved : this->resolved_) {
    if (!resolved.lumped) continue;
    for (int r = 0; r < resolved.rows.size(); ++r) {
      const auto ur = static_cast<std::size_t>(r);
      const int slot = resolved.field_slots[ur * static_cast<std::size_t>(resolved.nb_members)];
      const mfem::Vector& u = *this->slot_ptr_[static_cast<std::size_t>(slot)];
      const mfem::Vector& m = resolved.lumped_mass[ur];
      mfem::Vector& y = *elvect[resolved.rows.block(r)];
      for (int a = 0; a < m.Size(); ++a) y(a) += m(a) * u(a);
    }
  }
}

/**
 * @brief Jacobian of all the equations: at each point, for each replica and each column block,
 * the derivative dR given by Integrand::jacobian is added to the block (row, column) if it returns
 * true. The element matrices are emptied first and sized at their first contribution; the
 * blocks which may receive a contribution (structural_coupling) are sized even without one, so
 * that the sparsity does not depend on the values. The other blocks stay empty and are not
 * assembled by mfem::BlockNonlinearForm.
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun,
    const mfem::Array2D<mfem::DenseMatrix*>& elmats) {
  const int nb = el.Size();
  const int dim = Tr.GetSpaceDim();
  const mfem::IntegrationRule& ir = this->shared_integration_rule(el, Tr);
  for (int b = 0; b < nb; ++b) {
    for (int j = 0; j < nb; ++j) elmats(b, j)->SetSize(0, 0);
  }
  this->prepare_element(el, Tr, elfun, ir, true);
  this->prepare_block_shapes(el, dim);
  this->start_lumped_masses(el);

  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    this->set_int_point(Tr, ip);
    this->calc_block_shapes(el, Tr, ip);
    this->interpolate_slots(dim);
    const double w = this->point_weight(Tr, ip);
    this->for_each_equations([&](const auto& equations, const ResolvedEquations& resolved) {
      using Integrand = typename std::decay_t<decltype(equations)>::IntegrandType;
      if constexpr (has_jacobian<Integrand>()) {
        for (int r = 0; r < resolved.rows.size(); ++r) {
          const int row = resolved.rows.block(r);
          const Point<Integrand> p(resolved.point_data[static_cast<std::size_t>(r)], q);
          if (resolved.lumped) {
            this->add_lumped_mass(p, resolved, r, w);
            continue;
          }
          const int* field_blocks = resolved.field_blocks.data() + r * resolved.nb_members;
          const int* field_offsets = resolved.field_offsets.data();
          for (int j = 0; j < nb; ++j) {
            WeakFormDerivative dR;
            const Column<Integrand> col(j, field_blocks, field_offsets, resolved.nb_fields);
            if (!Integrand::jacobian(p, col, dR)) continue;
            mfem::DenseMatrix& elmat = *elmats(row, j);
            if (elmat.Height() == 0) {
              elmat.SetSize(el[row]->GetDof(), el[j]->GetDof());
              elmat = 0.;
            }
            this->add_point_jacobian(dR, w, this->block_shape(row), this->block_dshape(row),
                                     this->block_shape(j), this->block_dshape(j), elmat);
          }
        }
      }
    });
  }
  // Lumped mass terms: diagonal m_a in the block (row, row)
  for (const ResolvedEquations& resolved : this->resolved_) {
    if (!resolved.lumped) continue;
    for (int r = 0; r < resolved.rows.size(); ++r) {
      const int row = resolved.rows.block(r);
      const mfem::Vector& m = resolved.lumped_mass[static_cast<std::size_t>(r)];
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

/// Lumped mass terms: factors m_a of each replica set to zero on the element
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::start_lumped_masses(
    const mfem::Array<const mfem::FiniteElement*>& el) {
  for (const ResolvedEquations& resolved : this->resolved_) {
    if (!resolved.lumped) continue;
    for (int r = 0; r < resolved.rows.size(); ++r) {
      mfem::Vector& m = resolved.lumped_mass[static_cast<std::size_t>(r)];
      m.SetSize(el[resolved.rows.block(r)]->GetDof());
      m = 0.;
    }
  }
}

/// Lumped mass term at the point: m_a += w c psi_a, c = dR.psi.du given by Integrand::jacobian on
/// the column of the field of the replica r
template <class VARS, PhysicsSystem Physics>
template <class Integrand>
void PointIntegrator<VARS, Physics>::add_lumped_mass(const Point<Integrand>& p,
                                                     const ResolvedEquations& resolved,
                                                     const int r, const double w) {
  if constexpr (has_jacobian<Integrand>()) {
    const int* field_blocks = resolved.field_blocks.data() + r * resolved.nb_members;
    const Column<Integrand> col(field_blocks[0], field_blocks, resolved.field_offsets.data(),
                                resolved.nb_fields);
    WeakFormDerivative dR;
    if (!Integrand::jacobian(p, col, dR)) return;
    resolved.lumped_mass[static_cast<std::size_t>(r)].Add(
        w * dR.psi.du, this->block_shape(resolved.rows.block(r)));
  }
}

//////////////////////////////////////////////////////////////////////////////
// Variants of a physics
//////////////////////////////////////////////////////////////////////////////

inline const ::Coefficient* find_coefficient(const std::vector<Coefficients>& coefficients,
                                             const int block, const GlossaryType type,
                                             const unsigned int id) {
  if (block < 0 || static_cast<std::size_t>(block) >= coefficients.size()) return nullptr;
  const Coefficients& c = coefficients[static_cast<std::size_t>(block)];
  for (std::size_t i = 0; i < c.size(); ++i) {
    if (c[i].get_type() == type && c[i].get_id() == id) return &c[i];
  }
  return nullptr;
}

template <class VARS, PhysicsSystem First, PhysicsSystem... Others>
SlothNLFormIntegrator<VARS>* make_integrator(Geometry geometry, const double time_step,
                                             const std::vector<mfem::ParGridFunction>& u_old,
                                             const std::vector<mfem::ParGridFunction>& aux_old,
                                             const Parameters& params, std::vector<VARS*> auxvars,
                                             const std::vector<Coefficients>& coefficients) {
  if constexpr (sizeof...(Others) == 0) {
    return new PointIntegrator<VARS, First>(geometry, time_step, u_old, aux_old, params, auxvars,
                                            coefficients);
  } else {
    if (First::applies(coefficients)) {
      return new PointIntegrator<VARS, First>(geometry, time_step, u_old, aux_old, params, auxvars,
                                              coefficients);
    }
    return make_integrator<VARS, Others...>(geometry, time_step, u_old, aux_old, params, auxvars,
                                            coefficients);
  }
}

}  // namespace weak_form
