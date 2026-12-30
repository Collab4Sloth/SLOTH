/**
 * @file MeshResidual.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Data and result of the residual computed on all the elements of the mesh
 * @version 0.1
 * @date 2026-12-29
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
#include "Integrators/WeakForm/MeshResidual.hpp"

#include <algorithm>
#include <cstdlib>
#include <string>

#include "Integrators/ReferenceShapes.hpp"

namespace weak_form {

/**
 * @brief False if the environment variable SLOTH_RESIDUAL_ON_MESH is 0: the residual is then
 * computed element by element by all the integrators. Read once.
 *
 * @remark Temporary: comparison of the two calculations (results and speed).
 */
bool residual_on_mesh_enabled() {
  static const bool enabled = [] {
    const char* env = std::getenv("SLOTH_RESIDUAL_ON_MESH");
    return env == nullptr || std::string(env) != "0";
  }();
  return enabled;
}

/**
 * @brief True if the residual can be computed on all the elements at once: H1 spaces of one
 * component on the same mesh, one type of element, same finite element for all the blocks, elements
 * of the dimension of the space.
 *
 * False without element (process with an empty part of the mesh): nothing to compute.
 *
 * @param fes Finite element space of each block
 */
bool MeshResidual::supports(const mfem::Array<mfem::FiniteElementSpace*>& fes) {
  if (fes.Size() == 0 || fes[0]->GetNE() == 0) return false;
  const mfem::Mesh* mesh = fes[0]->GetMesh();
  const int dim = mesh->Dimension();
  if (mesh->SpaceDimension() != dim || mesh->GetNumGeometries(dim) != 1) return false;
  for (const mfem::FiniteElementSpace* space : fes) {
    if (space->GetMesh() != mesh || space->GetVDim() != 1 || space->IsVariableOrder()) return false;
    // H1: the dofs of the elements have no sign
    if (dynamic_cast<const mfem::H1_FECollection*>(space->FEColl()) == nullptr) return false;
    if (!same_finite_element(*fes[0]->GetFE(0), *space->GetFE(0))) return false;
  }
  return true;
}

/**
 * @brief Arrays which depend on the mesh, on the spaces and on the rule only. To be called again if
 * one of them changes.
 *
 * @param fes Finite element space of each block (see supports)
 * @param ir Integration rule of the elements
 * @param with_gradients Gradients of the fields and of the test functions
 * @param nb_fields Number of fields (slots)
 */
void MeshResidual::setup(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                         const mfem::IntegrationRule& ir, const bool with_gradients,
                         const int nb_fields) {
  MFEM_VERIFY(supports(fes), "Error in MeshResidual::setup: spaces or mesh not supported.");
  this->clear();
  mfem::Mesh& mesh = *fes[0]->GetMesh();
  const int dim = mesh.Dimension();
  mfem::IsoparametricTransformation Tr;
  mesh.GetElementTransformation(0, &Tr);
  const ReferenceShapes shapes(*fes[0]->GetFE(0), ir, with_gradients);
  const ReferenceShapes mesh_shapes(*Tr.GetFE(), ir, true);
  this->ne_ = mesh.GetNE();
  this->nq_ = ir.GetNPoints();
  this->nd_ = shapes.dof();
  this->nd_mesh_ = mesh_shapes.dof();
  this->nb_blocks_ = fes.Size();
  this->nb_fields_ = nb_fields;

  // Tables of the reference element
  const int nd_dim = with_gradients ? this->nd_ * dim : 0;
  const int nd_mesh_dim = this->nd_mesh_ * dim;
  this->weights_.SetSize(this->nq_);
  this->shape_.SetSize(this->nd_ * this->nq_);
  this->dshape_.SetSize(nd_dim * this->nq_);
  this->mesh_dshape_.SetSize(nd_mesh_dim * this->nq_);
  double* weights = this->weights_.HostWrite();
  double* shape = this->shape_.HostWrite();
  double* dshape = with_gradients ? this->dshape_.HostWrite() : nullptr;
  double* mesh_dshape = this->mesh_dshape_.HostWrite();
  for (int q = 0; q < this->nq_; ++q) {
    weights[q] = ir.IntPoint(q).weight;
    std::copy_n(shapes.shape(q), this->nd_, shape + this->nd_ * q);
    if (with_gradients) std::copy_n(shapes.dshape(q).GetData(), nd_dim, dshape + nd_dim * q);
    std::copy_n(mesh_shapes.dshape(q).GetData(), nd_mesh_dim, mesh_dshape + nd_mesh_dim * q);
  }

  // Coordinates of the nodes: as in the transformation of each element
  this->nodes_.SetSize(nd_mesh_dim * this->ne_);
  double* nodes = this->nodes_.HostWrite();
  for (int e = 0; e < this->ne_; ++e) {
    mesh.GetElementTransformation(e, &Tr);
    std::copy_n(Tr.GetPointMat().GetData(), nd_mesh_dim, nodes + nd_mesh_dim * e);
  }

  // Dofs of the elements
  this->restrictions_.SetSize(this->nb_blocks_);
  for (int b = 0; b < this->nb_blocks_; ++b) {
    const auto* restriction = dynamic_cast<const mfem::ElementRestriction*>(
        fes[b]->GetElementRestriction(mfem::ElementDofOrdering::NATIVE));
    MFEM_VERIFY(restriction != nullptr,
                "Error in MeshResidual::setup: mfem::ElementRestriction expected.");
    this->restrictions_[b] = restriction;
  }

  this->fields_.SetSize(this->nd_ * this->ne_ * this->nb_fields_);
  this->fields_.UseDevice(true);
  this->fields_ = 0.;
  this->residual_.SetSize(this->nd_ * this->ne_ * this->nb_blocks_);
  this->residual_.UseDevice(true);
}

/**
 * @brief Field equal to u.
 *
 * @param slot Slot of the field
 * @param block Block whose space holds u
 * @param u Local dofs
 */
void MeshResidual::set_field(const int slot, const int block, const mfem::Vector& u) {
  MFEM_VERIFY(slot >= 0 && slot < this->nb_fields_ && block >= 0 && block < this->nb_blocks_,
              "Error in MeshResidual::set_field: slot or block out of range.");
  const int n = this->nd_ * this->ne_;
  const int* dofs = this->restrictions_[block]->GatherMap().Read();
  const double* from = u.Read();
  double* to = this->fields_.ReadWrite() + n * slot;
  mfem::forall(n, [=] MFEM_HOST_DEVICE(int i) { to[i] = from[dofs[i]]; });
}

/**
 * @brief Field equal to a u + b v, e.g. theta u + (1 - theta) u_old.
 *
 * @param slot Slot of the field
 * @param block Block whose space holds u and v
 * @param a Factor of u
 * @param u Local dofs
 * @param b Factor of v
 * @param v Local dofs
 */
void MeshResidual::set_field(const int slot, const int block, const double a, const mfem::Vector& u,
                             const double b, const mfem::Vector& v) {
  MFEM_VERIFY(slot >= 0 && slot < this->nb_fields_ && block >= 0 && block < this->nb_blocks_,
              "Error in MeshResidual::set_field: slot or block out of range.");
  const int n = this->nd_ * this->ne_;
  const int* dofs = this->restrictions_[block]->GatherMap().Read();
  const double* from_u = u.Read();
  const double* from_v = v.Read();
  double* to = this->fields_.ReadWrite() + n * slot;
  mfem::forall(n,
               [=] MFEM_HOST_DEVICE(int i) { to[i] = a * from_u[dofs[i]] + b * from_v[dofs[i]]; });
}

/**
 * @brief Sets the residual to zero and gives the arrays to the kernel.
 *
 * @return Data of the mesh, of the fields and of the residual. The caller adds those of its
 * equations: nb_replicas, nb_members, row_blocks and point.
 */
ResidualKernelData MeshResidual::start() {
  this->clear();
  this->residual_ = 0.;
  ResidualKernelData data;
  data.ne = this->ne_;
  data.nq = this->nq_;
  data.nd = this->nd_;
  data.nd_mesh = this->nd_mesh_;
  data.weights = this->weights_.Read();
  data.shape = this->shape_.Read();
  data.dshape = this->dshape_.Size() > 0 ? this->dshape_.Read() : nullptr;
  data.mesh_dshape = this->mesh_dshape_.Read();
  data.nodes = this->nodes_.Read();
  data.nb_fields = this->nb_fields_;
  data.fields = this->nb_fields_ > 0 ? this->fields_.Read() : nullptr;
  data.residual = this->residual_.ReadWrite();
  return data;
}

/**
 * @brief The residual is complete.
 */
void MeshResidual::finish() { this->available_ = true; }

/**
 * @brief The residual is no longer valid (the arrays of setup are kept).
 */
void MeshResidual::clear() { this->available_ = false; }

/**
 * @brief Adds the residuals of all the elements to the local dofs, on the host or on the device.
 *
 * @param block Block of the row
 * @param y Local dofs of the block
 */
void MeshResidual::add_to(const int block, mfem::Vector& y) const {
  MFEM_VERIFY(this->available() && block >= 0 && block < this->nb_blocks_,
              "Error in MeshResidual::add_to: no residual (see finish) or block out of range.");
  const int n = this->nd_ * this->ne_;
  mfem::Vector residual;  // view on the block; not modified, const_cast for MakeRef only
  residual.MakeRef(const_cast<mfem::Vector&>(this->residual_), n * block, n);
  this->restrictions_[block]->AddMultTranspose(residual, y);
}

}  // namespace weak_form
