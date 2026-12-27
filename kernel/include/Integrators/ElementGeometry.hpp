/**
 * @file ElementGeometry.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Geometry of an element at all the points of an integration rule
 * @version 0.1
 * @date 2026-12-27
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

#include "Integrators/ReferenceShapes.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Weights and inverses of the Jacobian of an element at all the points of an integration
 * rule.
 *
 * Computed once for each element (compute), then read by all the calculations on this element. The
 * derivatives of the shape functions of the mesh are read on the reference element. Same
 * calculation for all the elements, straight or curved.
 *
 * @remark MFEM has two tools for the geometry of the elements. Neither fits a code shared by CPU
 * and GPU:
 * - mfem::ElementTransformation works point by point, on the host only. At each point, it computes
 *   again the shape functions of the mesh, although they are the same for all the elements of the
 *   same type.
 * - mfem::GeometricFactors is made for the GPU. It stores the Jacobians at all the points of the
 *   whole mesh, which is a lot of memory to read again on CPU: for a hexahedron with 27 points, 270
 *   values, instead of 24 for the coordinates of its 8 nodes.
 *
 * ElementGeometry is between the two: the shape functions of the mesh are computed once, and the
 * Jacobians are computed for one element at a time, from the coordinates of its nodes. On GPU, the
 * speed of this choice compared with GeometricFactors is still to be measured.
 */
class ElementGeometry {
 public:
  void compute(const mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir);

  /// Integration rule of the last call to compute, nullptr before the first one
  const mfem::IntegrationRule* rule() const { return this->ir_; }

  /// Dimension of the space
  int space_dimension() const { return this->space_dim_; }

  /// Weight of the point q: ip.weight |J|
  double weight(const int q) const { return this->weights_[q]; }

  /// Inverse of the Jacobian at the point q (dimension of the element x dimension of the space),
  /// valid until the next call. Not available for a point (boundary of a 1D mesh)
  const mfem::DenseMatrix& inverse_jacobian(const int q) const { return this->inverses_(q); }

 private:
  const mfem::IntegrationRule* ir_ = nullptr;
  int space_dim_ = 0;

  ReferenceShapesTables mesh_shapes_;  ///< shape functions of the elements of the mesh
  mfem::Vector weights_;               ///< [q]
  mfem::DenseTensor inverses_;         ///< dimension of the element x space x points

  template <int SDIM, int DIM>
  void compute_points(const mfem::FiniteElement& fe, const mfem::DenseMatrix& nodes);
};
