/**
 * @file ReferenceShapes.cpp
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
#include "Integrators/ReferenceShapes.hpp"

#include <typeinfo>

/**
 * @brief True if two finite elements have the same shape functions (same type, geometry, order,
 * number of dofs and map/range types).
 *
 * @param a First finite element
 * @param b Second finite element
 * @return True if they are interchangeable
 */
bool same_finite_element(const mfem::FiniteElement& a, const mfem::FiniteElement& b) {
  if (&a == &b) return true;
  return typeid(a) == typeid(b) && a.GetGeomType() == b.GetGeomType() &&
         a.GetOrder() == b.GetOrder() && a.GetDof() == b.GetDof() &&
         a.GetMapType() == b.GetMapType() && a.GetRangeType() == b.GetRangeType();
}

/**
 * @brief Computes the shape functions, and their derivatives if with_derivatives is true, at all
 * the points of the rule.
 *
 * @param fe Finite element (scalar, values not mapped, the same functions for all the elements)
 * @param ir Integration rule
 * @param with_derivatives Derivatives also computed (not for a point, boundary of a 1D mesh)
 */
ReferenceShapes::ReferenceShapes(const mfem::FiniteElement& fe, const mfem::IntegrationRule& ir,
                                 const bool with_derivatives)
    : fe_(&fe), ir_(&ir), shapes_(fe.GetDof(), ir.GetNPoints()) {
  MFEM_VERIFY(dynamic_cast<const mfem::NURBSFiniteElement*>(&fe) == nullptr,
              "Error in ReferenceShapes: the shape functions of a NURBS depend on the element.");
  if (with_derivatives) this->dshapes_.SetSize(fe.GetDof(), fe.GetDim(), ir.GetNPoints());
  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    mfem::Vector shape(this->shapes_.GetColumn(q), fe.GetDof());
    fe.CalcShape(ip, shape);
    if (with_derivatives) fe.CalcDShape(ip, this->dshapes_(q));
  }
}

/**
 * @brief Checks the finite element, the rule and the derivatives of the table.
 *
 * The number of dofs is also compared: the finite elements of a mesh are replaced with its nodes,
 * and a new one may have the address of a deleted one.
 *
 * @param fe Finite element
 * @param ir Integration rule
 * @param with_derivatives Derivatives needed
 * @return True if these are the shape functions of fe at the points of ir, with their derivatives
 * if they are needed
 */
bool ReferenceShapes::is_for(const mfem::FiniteElement& fe, const mfem::IntegrationRule& ir,
                             const bool with_derivatives) const {
  return this->fe_ == &fe && this->ir_ == &ir && this->dof() == fe.GetDof() &&
         (!with_derivatives || this->dshapes_.TotalSize() > 0);
}

/**
 * @brief Shape functions of a finite element at the points of a rule: computed the first time,
 * then read.
 *
 * @param fe Finite element
 * @param ir Integration rule
 * @param with_derivatives Derivatives also needed
 * @return Shape functions (address kept during the life of the tables)
 */
const ReferenceShapes& ReferenceShapesTables::find(const mfem::FiniteElement& fe,
                                                   const mfem::IntegrationRule& ir,
                                                   const bool with_derivatives) {
  for (const ReferenceShapes& shapes : this->tables_) {
    if (shapes.is_for(fe, ir, with_derivatives)) return shapes;
  }
  return this->tables_.emplace_back(fe, ir, with_derivatives);
}
