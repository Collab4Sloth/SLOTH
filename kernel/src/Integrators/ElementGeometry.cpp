/**
 * @file ElementGeometry.cpp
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
#include "Integrators/ElementGeometry.hpp"

#include <string>

#include "Integrators/PointGeometry.hpp"

/**
 * @brief Weights and inverses of the Jacobian at all the points of the rule.
 *
 * To be called for each element, before the calculations which read them.
 *
 * @param Tr Transformation of the element, of the domain or of its boundary
 * @param ir Integration rule
 */
void ElementGeometry::compute(const mfem::ElementTransformation& Tr,
                              const mfem::IntegrationRule& ir) {
  const auto* transformation = dynamic_cast<const mfem::IsoparametricTransformation*>(&Tr);
  MFEM_VERIFY(transformation != nullptr,
              "Error in ElementGeometry: isoparametric transformation required.");
  const mfem::FiniteElement& fe = *transformation->GetFE();
  const mfem::DenseMatrix& nodes = transformation->GetPointMat();
  this->ir_ = &ir;
  this->space_dim_ = Tr.GetSpaceDim();
  this->weights_.SetSize(ir.GetNPoints());

  const int dim = fe.GetDim();
  if (dim == 0) {
    // Point, boundary of a 1D mesh: no Jacobian
    for (int q = 0; q < ir.GetNPoints(); ++q) this->weights_[q] = ir.IntPoint(q).weight;
    return;
  }
  this->inverses_.SetSize(dim, this->space_dim_, ir.GetNPoints());
  switch (10 * this->space_dim_ + dim) {
    case 11:
      return this->compute_points<1, 1>(fe, nodes);
    case 21:
      return this->compute_points<2, 1>(fe, nodes);
    case 22:
      return this->compute_points<2, 2>(fe, nodes);
    case 32:
      return this->compute_points<3, 2>(fe, nodes);
    case 33:
      return this->compute_points<3, 3>(fe, nodes);
    default:
      MFEM_ABORT("Error in ElementGeometry: element of dimension " + std::to_string(dim) +
                 " in a space of dimension " + std::to_string(this->space_dim_) + ".");
  }
}

/**
 * @brief Loop of compute on the points, for given dimensions.
 *
 * @tparam SDIM Dimension of the space
 * @tparam DIM Dimension of the element
 * @param fe Finite element of the mesh
 * @param nodes Coordinates of the nodes of the element (SDIM x nodes)
 */
template <int SDIM, int DIM>
void ElementGeometry::compute_points(const mfem::FiniteElement& fe,
                                     const mfem::DenseMatrix& nodes) {
  const ReferenceShapes& shapes = this->mesh_shapes_.find(fe, *this->ir_, true);
  for (int q = 0; q < this->ir_->GetNPoints(); ++q) {
    const double det = point_geometry<SDIM, DIM>(
        shapes.dof(), nodes.GetData(), shapes.dshape(q).GetData(), this->inverses_.GetData(q));
    this->weights_[q] = this->ir_->IntPoint(q).weight * det;
  }
}
