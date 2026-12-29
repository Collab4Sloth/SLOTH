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

#include <list>

#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

bool same_finite_element(const mfem::FiniteElement& a, const mfem::FiniteElement& b);

/**
 * @brief Shape functions of a finite element, and their derivatives on the reference element, at
 * all the points of an integration rule.
 *
 * They do not depend on the element of the mesh: computed once, then read for all the elements with
 * this finite element and this rule. The values are contiguous for each point.
 *
 * @remark MFEM has similar tables, given by mfem::FiniteElement::GetDofToQuad. They are not used
 * here for two reasons (MFEM 4.9 and 4.10):
 * - GetDofToQuad does not handle the point element, which is the boundary of a 1D mesh. SLOTH
 *   assembles this boundary with the same code as the others.
 * - The derivatives are not contiguous for each point: the product by the inverse of the Jacobian
 *   cannot be written with mfem::Mult.
 */
class ReferenceShapes {
 public:
  ReferenceShapes(const mfem::FiniteElement& fe, const mfem::IntegrationRule& ir,
                  const bool with_derivatives);

  bool is_for(const mfem::FiniteElement& fe, const mfem::IntegrationRule& ir,
              const bool with_derivatives) const;

  /// Integration rule
  const mfem::IntegrationRule& rule() const { return *this->ir_; }

  /// Number of shape functions
  int dof() const { return this->shapes_.Height(); }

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

/**
 * @brief Shape functions on the reference element for each finite element and integration rule
 * already met: computed the first time, then read.
 */
class ReferenceShapesTables {
 public:
  const ReferenceShapes& find(const mfem::FiniteElement& fe, const mfem::IntegrationRule& ir,
                              const bool with_derivatives);

 private:
  std::list<ReferenceShapes> tables_;
};
