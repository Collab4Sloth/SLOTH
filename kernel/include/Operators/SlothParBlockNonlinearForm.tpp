/**
 * @file SlothParBlockNonlinearForm.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Block nonlinear form calling the integrators before each assembly
 * @version 0.1
 * @date 2026-11-14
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

#include <algorithm>
#include <memory>
#include <utility>
#include <vector>

#include "Operators/SlothParBlockNonlinearForm.hpp"

template <class VARS>
SlothParBlockNonlinearForm<VARS>::SlothParBlockNonlinearForm(
    mfem::Array<mfem::ParFiniteElementSpace*>& fes)
    : mfem::ParBlockNonlinearForm(fes) {}

/**
 * @brief Adds a domain integrator (owned by the form, as in mfem::ParBlockNonlinearForm), on all
 * the elements
 */
template <class VARS>
void SlothParBlockNonlinearForm<VARS>::AddDomainIntegrator(SlothNLFormIntegrator<VARS>* nlfi) {
  // Size expected by mfem::BlockNonlinearForm
  const mfem::Array<int>& attributes = this->fes[0]->GetMesh()->attributes;
  auto elem_marker =
      std::make_unique<mfem::Array<int>>(attributes.Size() > 0 ? attributes.Max() : 0);
  *elem_marker = 1;
  mfem::ParBlockNonlinearForm::AddDomainIntegrator(nlfi, *elem_marker);
  this->integrators_.push_back({nlfi, nullptr, std::move(elem_marker)});
}

/**
 * @brief Adds a boundary integrator restricted to bdr_marker (owned by the form, as in
 * mfem::ParBlockNonlinearForm)
 */
template <class VARS>
void SlothParBlockNonlinearForm<VARS>::AddBoundaryIntegrator(SlothNLFormIntegrator<VARS>* nlfi,
                                                             mfem::Array<int>& bdr_marker) {
  this->integrators_.push_back({nlfi, &bdr_marker, nullptr});
  mfem::ParBlockNonlinearForm::AddBoundaryIntegrator(nlfi, bdr_marker);
}

/**
 * @brief Residual: integrators prepared at x, assembly of mfem::ParBlockNonlinearForm, then
 * residuals already computed on the mesh
 */
template <class VARS>
void SlothParBlockNonlinearForm<VARS>::Mult(const mfem::Vector& x, mfem::Vector& y) const {
  Catch_Time_Section("SlothParBlockNonlinearForm::Mult");
  const bool prepared = this->prepare_quadrature_points(x, Assembly::Residual);
  // Same decision on all the ranks: adding the residuals on the mesh needs communications
  // (prolongation) and, on a mixed mesh, some ranks only may have one type of element
  int on_mesh = this->skip_residuals_on_mesh() ? 1 : 0;
  MPI_Allreduce(MPI_IN_PLACE, &on_mesh, 1, MPI_INT, MPI_LOR, this->ParFESpace(0)->GetComm());
  if (on_mesh == 1) y.Write();  // y stays where the loops run (host or device)
  mfem::ParBlockNonlinearForm::Mult(x, y);
  if (on_mesh == 1) this->add_residuals_on_mesh(y);
  if (prepared) this->clear_quadrature_points();
}

/**
 * @brief Jacobian: integrators prepared at x, then assembly of mfem::ParBlockNonlinearForm
 */
template <class VARS>
mfem::BlockOperator& SlothParBlockNonlinearForm<VARS>::GetGradient(const mfem::Vector& x) const {
  Catch_Time_Section("SlothParBlockNonlinearForm::GetGradient");
  const bool prepared = this->prepare_quadrature_points(x, Assembly::Jacobian);
  this->skip_residuals_on_mesh();  // none for a Jacobian: all the integrators are assembled
  mfem::BlockOperator& gradient = mfem::ParBlockNonlinearForm::GetGradient(x);
  if (prepared) this->clear_quadrature_points();
  return gradient;
}

/**
 * @brief Gives the local dofs of each block (same values as the element vectors of the
 * assembly) to the integrators using the integration points of the mesh.
 *
 * @param x True dofs of each block
 * @param assembly Residual or Jacobian
 * @return false if no integrator uses the integration points (nothing is done)
 */
template <class VARS>
bool SlothParBlockNonlinearForm<VARS>::prepare_quadrature_points(const mfem::Vector& x,
                                                                 const Assembly assembly) const {
  const auto uses_quadrature_points = [](const Entry& entry) {
    return entry.nlfi->uses_quadrature_points();
  };
  if (std::ranges::none_of(this->integrators_, uses_quadrature_points)) {
    return false;
  }

  // As in mfem::ParBlockNonlinearForm::Mult: x is not modified
  this->x_true_.Update(const_cast<mfem::Vector&>(x), this->block_trueOffsets);
  this->x_local_.Update(this->block_offsets);
  for (int s = 0; s < this->fes.Size(); ++s) {
    this->fes[s]->GetProlongationMatrix()->Mult(this->x_true_.GetBlock(s),
                                                this->x_local_.GetBlock(s));
  }
  for (const Entry& entry : this->integrators_) {
    if (uses_quadrature_points(entry)) {
      entry.nlfi->prepare_quadrature_points(this->fes, this->x_local_, assembly, entry.bdr_marker);
    }
  }
  return true;
}

/**
 * @brief End of the assembly: the prepared values are no longer used by the integrators
 */
template <class VARS>
void SlothParBlockNonlinearForm<VARS>::clear_quadrature_points() const {
  for (const Entry& entry : this->integrators_) {
    if (entry.nlfi->uses_quadrature_points()) {
      entry.nlfi->clear_quadrature_points();
    }
  }
}

/**
 * @brief Markers of the domain integrators for the next assembly: 0 if the residual of all the
 * elements is already computed (integrator skipped by mfem::ParBlockNonlinearForm), 1 otherwise.
 *
 * @return True if at least one integrator is skipped
 */
template <class VARS>
bool SlothParBlockNonlinearForm<VARS>::skip_residuals_on_mesh() const {
  bool skipped = false;
  for (const Entry& entry : this->integrators_) {
    if (entry.elem_marker == nullptr) continue;  // boundary integrator
    const bool on_mesh = entry.nlfi->residual_available_on_mesh();
    *entry.elem_marker = on_mesh ? 0 : 1;
    skipped = skipped || on_mesh;
  }
  return skipped;
}

/**
 * @brief Adds the residuals already computed on the mesh, as at the end of
 * mfem::ParBlockNonlinearForm::Mult: sum over the elements (local dofs), true dofs, then zero on
 * the essential dofs given to the form.
 *
 * @param y Residual given by mfem::ParBlockNonlinearForm::Mult without these integrators
 */
template <class VARS>
void SlothParBlockNonlinearForm<VARS>::add_residuals_on_mesh(mfem::Vector& y) const {
  this->y_local_.UseDevice(true);
  this->y_true_.UseDevice(true);
  for (int s = 0; s < this->fes.Size(); ++s) {
    this->y_local_.SetSize(this->fes[s]->GetVSize());
    this->y_local_ = 0.;
    for (const Entry& entry : this->integrators_) {
      if (entry.nlfi->residual_available_on_mesh()) {
        entry.nlfi->add_residual_on_mesh(s, this->y_local_);
      }
    }
    const int size = this->block_trueOffsets[s + 1] - this->block_trueOffsets[s];
    this->y_true_.SetSize(size);
    this->fes[s]->GetProlongationMatrix()->MultTranspose(this->y_local_, this->y_true_);

    mfem::Vector y_s;
    y_s.MakeRef(y, this->block_trueOffsets[s], size);
    y_s += this->y_true_;
    y_s.SetSubVector(*this->ess_tdofs[s], 0.0);
    y_s.SyncAliasMemory(y);  // y sees the values written into y_s
  }
}
