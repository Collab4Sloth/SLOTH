/**
 * @file PointIntegratorBaseMesh.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Residual of all the elements computed before the assembly: choice and data of the
 * equations
 * @version 0.1
 * @date 2026-12-29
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
#include <vector>

#include "Integrators/WeakForm/PointIntegratorBase.hpp"

namespace weak_form {

/**
 * @brief True if the residual of all the equations can be computed by residual_on_mesh. The mesh
 * and the spaces are checked before each residual (prepare_residual_on_mesh).
 *
 * Otherwise the residual is computed element by element: boundary, axisymmetric geometry, lumped
 * mass, variational energy, velocity, auxiliary variables read by the integrand, coefficient from a
 * file, variational or without evaluation structure, coefficient at the previous state with BDF2.
 *
 * @tparam VARS Variables of the problem
 */
template <class VARS>
bool PointIntegratorBase<VARS>::supports_residual_on_mesh() const {
  if (this->on_boundary_ || this->geometry_ != Geometry::Cartesian) return false;
  if (this->slots_.size() > static_cast<std::size_t>(kMaxKernelFields)) return false;
  const bool bdf2 = this->multistep_history_.has_value();
  for (const EquationsData& data : this->equations_data_) {
    if (data.lumped || data.energy.has_value() || !data.velocity.empty() ||
        !data.aux_indices.empty()) {
      return false;
    }
    const auto nc = static_cast<std::size_t>(data.nb_coefficients);
    for (std::size_t i = 0; i < data.coefficients.size(); ++i) {
      if (data.residual_outputs[i % nc] == 0u) continue;  // not read by the residual
      const ::Coefficient& coef = data.coefficients[i];
      if (coef.is_file() || coef.is_variational()) return false;
      if (!coef.is_scalar() && !coef.has_batch()) return false;
      if (bdf2 && data.previous_state[i % nc]) return false;
    }
  }
  return true;
}

/**
 * @brief End of init(): chooses if the residual is computed on the mesh and, in this case, sets the
 * arrays of the equations which do not change.
 *
 * @tparam VARS Variables of the problem
 */
template <class VARS>
void PointIntegratorBase<VARS>::setup_residual_on_mesh() {
  this->residual_on_mesh_ = residual_on_mesh_enabled() && this->supports_residual_on_mesh();
  if (!this->residual_on_mesh_) return;
  const auto copy = [](const std::vector<int>& from, mfem::Array<int>& to) {
    to.SetSize(static_cast<int>(from.size()));
    std::ranges::copy(from, to.HostWrite());
  };
  for (EquationsData& data : this->equations_data_) {
    EquationsOnMesh& eq_on_mesh = data.eq_on_mesh;
    eq_on_mesh.rows.SetSize(data.rows.size());
    for (int r = 0; r < data.rows.size(); ++r) eq_on_mesh.rows[r] = data.rows.block(r);
    copy(data.field_offsets, eq_on_mesh.field_offsets);
    copy(data.field_slots, eq_on_mesh.field_slots);
    copy(data.field_blocks, eq_on_mesh.field_blocks);
    const int n = static_cast<int>(data.coefficients.size());
    eq_on_mesh.views.SetSize(n);
    eq_on_mesh.constants.SetSize(n * (1 + static_cast<int>(this->nb_blk_)));
  }
}

/**
 * @brief Views on the values of the coefficients at all the points of the mesh.
 *
 * @tparam VARS Variables of the problem
 * @param data Data of the equations
 * @param ir Integration rule of the elements
 * @param ne Number of elements
 * @return False if a coefficient is not prepared with this rule on all the elements
 */
template <class VARS>
bool PointIntegratorBase<VARS>::set_coefficients_on_mesh(EquationsData& data,
                                                         const mfem::IntegrationRule& ir,
                                                         const int ne) {
  const int n = static_cast<int>(data.coefficients.size());
  if (n == 0) return true;
  const int nc = data.nb_coefficients;
  const int nb = static_cast<int>(this->nb_blk_);
  EquationsOnMesh& eq_on_mesh = data.eq_on_mesh;

  // Constant coefficients: value and zero derivatives, the same at all the points
  double* values = eq_on_mesh.constants.HostWrite();
  std::fill_n(values, eq_on_mesh.constants.Size(), 0.);
  for (int i = 0; i < n; ++i) {
    ::Coefficient& coef = data.coefficients[static_cast<std::size_t>(i)];
    if (coef.is_scalar()) values[i * (1 + nb)] = coef.compute();
  }
  const double* constants = eq_on_mesh.constants.Read();

  const auto pointer = [](const mfem::Vector& v) { return v.Size() > 0 ? v.Read() : nullptr; };
  CoefficientView* views = eq_on_mesh.views.HostWrite();
  for (int i = 0; i < n; ++i) {
    const auto ui = static_cast<std::size_t>(i);
    const auto c = static_cast<std::size_t>(i % nc);
    const ::Coefficient& coef = data.coefficients[ui];
    CoefficientView view{};  // null pointers, zero, false
    view.nb = nb;
    view.var_blk = data.var_blk[ui];
    view.is_explicit = coef.is_explicit();
    if (coef.is_scalar()) {
      view.F = constants + i * (1 + nb);
      view.dF = view.F + 1;
      view.uniform = true;
    } else if (data.residual_outputs[c] != 0u) {
      const auto* prepared =
          this->prepared_coefficient(coef, data.var_blk[ui], data.residual_outputs[c],
                                     this->coefficient_aux(data, c), data.values_at[c]);
      if (prepared == nullptr || !this->prepared_with_rule(ir, ne)) return false;
      view.F = pointer(prepared->F);
      view.dF = pointer(prepared->dF);
      view.d2F = pointer(prepared->d2F);
    }
    views[i] = view;
  }
  return true;
}

/**
 * @brief Gives the coefficients and the fields to the residual on the mesh. Called before each
 * residual, after the preparation of the coefficients.
 *
 * @tparam VARS Variables of the problem
 * @param fes Finite element space of each block
 * @param x Local dofs of each block
 * @return False if the residual must be computed element by element (see supports_residual_on_mesh
 * and MeshResidual::supports)
 */
template <class VARS>
bool PointIntegratorBase<VARS>::prepare_residual_on_mesh(
    const mfem::Array<mfem::FiniteElementSpace*>& fes, const mfem::BlockVector& x) {
  if (!this->residual_on_mesh_ || !MeshResidual::supports(fes)) return false;

  // A field at the beginning of the step: u_old on the same space as u
  const auto is_current = [this](const Slot& slot) {
    return slot.instant == Instant::Current ||
           (slot.instant == Instant::Theta && this->theta_ == 1.);
  };
  for (const Slot& slot : this->slots_) {
    const auto b = static_cast<std::size_t>(slot.block);
    if (!is_current(slot) &&
        (b >= this->u_old_.size() || this->u_old_[b].Size() != x.GetBlock(slot.block).Size())) {
      return false;
    }
  }

  // Same rule for all the elements and all the blocks (one type of element, see supports)
  const mfem::IntegrationRule& ir =
      this->integration_rule(*fes[0]->GetFE(0), *fes[0]->GetElementTransformation(0));
  for (EquationsData& data : this->equations_data_) {
    if (!this->set_coefficients_on_mesh(data, ir, fes[0]->GetNE())) return false;
  }

  // Arrays of the mesh and fields at the beginning of the step: once
  const bool new_mesh =
      this->mesh_residual_ir_ != &ir || this->mesh_residual_sequence_ != fes[0]->GetSequence();
  if (new_mesh) {
    this->mesh_residual_.setup(fes, ir, this->point_gradients_,
                               static_cast<int>(this->slots_.size()));
    this->mesh_residual_ir_ = &ir;
    this->mesh_residual_sequence_ = fes[0]->GetSequence();
  }
  for (std::size_t s = 0; s < this->slots_.size(); ++s) {
    const Slot& slot = this->slots_[s];
    const int is = static_cast<int>(s);
    if (is_current(slot)) {
      this->mesh_residual_.set_field(is, slot.block, x.GetBlock(slot.block));
      continue;
    }
    const mfem::Vector& u_old = this->u_old_[static_cast<std::size_t>(slot.block)];
    if (slot.instant == Instant::Theta) {
      this->mesh_residual_.set_field(is, slot.block, this->theta_, x.GetBlock(slot.block),
                                     1. - this->theta_, u_old);
    } else if (new_mesh) {
      this->mesh_residual_.set_field(is, slot.block, u_old);
    }
  }
  return true;
}

/**
 * @brief Data of the kernel for one Equations of the system.
 *
 * @tparam VARS Variables of the problem
 * @param mesh Data of the mesh, of the fields and of the residual (MeshResidual::start)
 * @param data Data of the equations
 * @return Data of the kernel
 */
template <class VARS>
ResidualKernelData PointIntegratorBase<VARS>::residual_kernel_data(
    const ResidualKernelData& mesh, const EquationsData& data) const {
  const EquationsOnMesh& eq_on_mesh = data.eq_on_mesh;
  ResidualKernelData kernel = mesh;
  kernel.nb_replicas = data.rows.size();
  kernel.nb_members = data.nb_members;
  kernel.row_blocks = eq_on_mesh.rows.Read();
  PointData& point = kernel.point;
  point.field_offsets = eq_on_mesh.field_offsets.Read();
  point.field_slots = eq_on_mesh.field_slots.Size() > 0 ? eq_on_mesh.field_slots.Read() : nullptr;
  point.field_blocks =
      eq_on_mesh.field_blocks.Size() > 0 ? eq_on_mesh.field_blocks.Read() : nullptr;
  point.nb_fields = data.nb_fields;
  point.coefficients = eq_on_mesh.views.Size() > 0 ? eq_on_mesh.views.Read() : nullptr;
  point.nb_coefficients = data.nb_coefficients;
  point.theta = this->theta_;
  point.dt = this->get_physical_time_step();
  point.time_step = this->time_step_;
  return kernel;
}

/**
 * @brief End of the assembly: the coefficients and the residual of the mesh are no longer used.
 *
 * @tparam VARS Variables of the problem
 */
template <class VARS>
void PointIntegratorBase<VARS>::clear_quadrature_points() {
  Base::clear_quadrature_points();
  this->mesh_residual_.clear();
}

}  // namespace weak_form
