/**
 * @file ReferenceShapes.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Shape functions of a finite element at the points of an integration rule
 * @version 0.1
 * @date 2026-12-26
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

#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Shape functions of a finite element, and their derivatives on the reference element, at
 * all the points of an integration rule.
 *
 * They do not depend on the element of the mesh: computed once, then read for all the elements with
 * this finite element and this rule. The values are contiguous for each point.
 */
class ReferenceShapes {
 public:
  /**
   * @param fe Finite element (scalar, values not mapped)
   * @param ir Integration rule
   * @param with_derivatives Derivatives also computed (not for a point, boundary of a 1D mesh)
   */
  ReferenceShapes(const mfem::FiniteElement& fe, const mfem::IntegrationRule& ir,
                  const bool with_derivatives)
      : fe_(&fe), ir_(&ir), shapes_(fe.GetDof(), ir.GetNPoints()) {
    if (with_derivatives) this->dshapes_.SetSize(fe.GetDof(), fe.GetDim(), ir.GetNPoints());
    for (int q = 0; q < ir.GetNPoints(); ++q) {
      const mfem::IntegrationPoint& ip = ir.IntPoint(q);
      mfem::Vector shape(this->shapes_.GetColumn(q), fe.GetDof());
      fe.CalcShape(ip, shape);
      if (with_derivatives) fe.CalcDShape(ip, this->dshapes_(q));
    }
  }

  /// True if these are the shape functions of fe at the points of ir
  bool is_for(const mfem::FiniteElement& fe, const mfem::IntegrationRule& ir) const {
    return this->fe_ == &fe && this->ir_ == &ir;
  }

  /// Shape functions at the point q: dof values
  const double* shape(const int q) const { return this->shapes_.GetColumn(q); }

  /// Derivatives on the reference element at the point q (dof x dim), valid until the next call
  const mfem::DenseMatrix& dshape(const int q) const { return this->dshapes_(q); }

 private:
  const mfem::FiniteElement* fe_;
  const mfem::IntegrationRule* ir_;

  mfem::DenseMatrix shapes_;   ///< dof x points
  mfem::DenseTensor dshapes_;  ///< dof x dim x points
};
