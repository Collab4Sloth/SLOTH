/**
 * @file MeshResidual.hpp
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
#pragma once

#include "Integrators/WeakForm/ResidualKernel.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

namespace weak_form {

bool residual_on_mesh_enabled();

/**
 * @brief Arrays read by residual_on_mesh (reference shape functions, nodes, dofs of the fields) and
 * residual of each element. Does not depend on the physics: the equations are given by the caller.
 *
 * Use, for each residual:
 * @code
 *   set_field(slot, block, u);                      // each field read by the equations
 *   ResidualKernelData data = start();              // residual = 0
 *   ...                                             // replicas and data.point of the equations
 *   residual_on_mesh<Integrand, DIM, DIM>(data);    // once per Equations
 *   finish();
 *   copy_element(block, e, elvect);                 // each element, on the host
 *   clear();
 * @endcode
 *
 * @remark From MFEM: the numbering of the dofs of the elements (mfem::ElementRestriction, native
 * ordering: the one of FiniteElementSpace::GetElementVDofs) and the memory on the host and on the
 * device (mfem::Vector). The tables of ReferenceShapes are copied: the other calculations read them
 * on the host, which is not possible after a reading on the device with the debug device of MFEM.
 */
class MeshResidual {
 public:
  static bool supports(const mfem::Array<mfem::FiniteElementSpace*>& fes);

  void setup(const mfem::Array<mfem::FiniteElementSpace*>& fes, const mfem::IntegrationRule& ir,
             const bool with_gradients, const int nb_fields);

  void set_field(const int slot, const int block, const mfem::Vector& u);
  void set_field(const int slot, const int block, const double a, const mfem::Vector& u,
                 const double b, const mfem::Vector& v);

  ResidualKernelData start();
  void finish();
  void clear();

  /// True between finish() and clear(): copy_element can be called
  bool available() const { return this->host_residual_ != nullptr; }

  void copy_element(const int block, const int e, mfem::Vector& elvect) const;

 private:
  int ne_ = 0;         ///< number of elements
  int nq_ = 0;         ///< number of points of an element
  int nd_ = 0;         ///< number of dofs of an element, for one block
  int nd_mesh_ = 0;    ///< number of nodes of an element of the mesh
  int nb_blocks_ = 0;  ///< number of blocks
  int nb_fields_ = 0;  ///< number of fields (slots)

  // Layouts: see ResidualKernelData
  mfem::Vector weights_;
  mfem::Vector shape_;
  mfem::Vector dshape_;  ///< empty without gradients
  mfem::Vector mesh_dshape_;
  mfem::Vector nodes_;
  mfem::Vector fields_;
  mfem::Vector residual_;

  /// Local dof of each dof of the elements, for each block: [i + nd e] (owned by the spaces)
  mfem::Array<const mfem::Array<int>*> dofs_;

  const double* host_residual_ = nullptr;  ///< residual_ on the host, nullptr if not available
};

}  // namespace weak_form
