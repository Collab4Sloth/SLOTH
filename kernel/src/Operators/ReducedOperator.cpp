/**
 * @file ReducedOperator.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief UnSteady version of the linear system resulting from the NonLinear algorithm
 * @version 0.1
 * @date 2025-09-05
 *
 * @copyright CEA (C) 2025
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

#include "Operators/ReducedOperator.hpp"

#include <memory>
#include <vector>

#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Construct a new Phase Field Reduced Operator:: Phase Field Reduced Operator object
 *
 * @param LHS
 * @param RHS
 * @param ess_tdof
 */
PhaseFieldReducedOperator::PhaseFieldReducedOperator(mfem::ParBlockNonlinearForm* LHS,
                                                     mfem::ParBlockNonlinearForm* RHS,
                                                     const std::vector<mfem::Array<int>>& ess_tdof)
    : Operator(RHS->Height()),
      // : Operator(N->ParFESpace()->TrueVSize()),
      LHS_(LHS),
      RHS_(RHS),
      dt_(0.0),
      unk_(NULL),
      z(height),
      ess_tdof_list(ess_tdof) {
  const mfem::Array<int>& offsets = this->RHS_->GetBlockOffsets();
  this->fes_size_ = offsets.Size() - 1;
  this->tmp_blocks_.SetSize(this->fes_size_, this->fes_size_);
  this->blocks_to_delete_.resize(this->fes_size_ * this->fes_size_);
}

/**
 * @brief  Set current dt, unk values - needed to compute action and Jacobian.
 *
 * @param dt
 * @param unk
 */
void PhaseFieldReducedOperator::SetParameters(double dt, const mfem::Vector* unk) {
  this->dt_ = dt;
  this->unk_ = unk;
}

/**
 * @brief  Compute y = N(unk + dt*k) + M k
 *
 * @param k
 * @param y
 */
void PhaseFieldReducedOperator::Mult(const mfem::Vector& k, mfem::Vector& y) const {
  add(*this->unk_, this->dt_, k, z);
  this->RHS_->Mult(z, y);
  this->LHS_->AddMult(k, y);

  // Dirichlet rows: zero residual
  const mfem::Array<int>& offsets = this->RHS_->GetBlockTrueOffsets();
  for (int i = 0; i < this->fes_size_; ++i) {
    mfem::Vector y_i;
    y_i.MakeRef(y, offsets[i], offsets[i + 1] - offsets[i]);
    y_i.SetSubVector(this->ess_tdof_list[i], 0.0);
    y_i.SyncAliasMemory(y);  // y sees the values written into y_i
  }
}

/**
 * @brief  Compute Jacobian
 *
 * @param k
 * @return mfem::Operator&
 */
mfem::Operator& PhaseFieldReducedOperator::GetGradient(const mfem::Vector& k) const {
  Jacobian.reset();

  add(*this->unk_, this->dt_, k, z);

  // Gets gradients of RHS_ and LHS_, at the same points as in Mult: the integrators of the time
  // derivative (LHS_) take k = du/dt as unknown, the spatial ones (RHS_) u = unk + dt k
  mfem::BlockOperator& LHS_grad = this->LHS_->GetGradient(k);
  mfem::BlockOperator& RHS_grad = this->RHS_->GetGradient(z);

  for (int i = 0; i < this->fes_size_; ++i) {
    for (int j = 0; j < this->fes_size_; ++j) {
      const mfem::Operator& LHS_block = LHS_grad.GetBlock(i, j);
      const mfem::Operator& RHS_block = RHS_grad.GetBlock(i, j);

      const mfem::HypreParMatrix* LHS_sparse_block =
          dynamic_cast<const mfem::HypreParMatrix*>(&LHS_block);
      const mfem::HypreParMatrix* RHS_sparse_block =
          dynamic_cast<const mfem::HypreParMatrix*>(&RHS_block);

      if (!LHS_sparse_block || !RHS_sparse_block)
        MFEM_ABORT("Failed to cast operator blocks to mfem::HypreParMatrix");

      // LHS + dt RHS with the union of the sparsity patterns. The in-place
      // HypreParMatrix::Add requires the pattern of the RHS block to be contained in the one of
      // the LHS block, which fails when a block of the time derivative is empty (the
      // PointIntegrator assembles only the blocks with a contribution).
      this->blocks_to_delete_[i * this->fes_size_ + j].reset(
          mfem::Add(1., *LHS_sparse_block, this->dt_, *RHS_sparse_block));

      // Dirichlet conditions (rows of variable i, columns of variable j):
      //  - diagonal block: zero rows and columns, 1 on the diagonal;
      //  - off-diagonal block: zero rows of variable i and columns of
      //    variable j, without any 1 (EliminateRowsCols would put a 1 on the
      //    diagonal of the off-diagonal block, coupling the Dirichlet rows of
      //    variable i with variable j).
      auto& block = this->blocks_to_delete_[i * this->fes_size_ + j];
      if (i == j) {
        std::unique_ptr<mfem::HypreParMatrix> Ae(block->EliminateRowsCols(this->ess_tdof_list[i]));
      } else {
        block->EliminateRows(this->ess_tdof_list[i]);
        std::unique_ptr<mfem::HypreParMatrix> Ae(block->EliminateCols(this->ess_tdof_list[j]));
      }

      this->tmp_blocks_(i, j) = this->blocks_to_delete_[i * this->fes_size_ + j].get();
    }
  }
  Jacobian.reset(mfem::HypreParMatrixFromBlocks(this->tmp_blocks_));

  return *Jacobian;
}
