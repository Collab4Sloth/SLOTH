/**
 * @file SlothNLFormIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Class prodiving common methods to all NLFormIntegrators
 * @version 0.1
 * @date 2025-09-05
 *
 * @copyright CEA (C) 2025
 *
 * @anchor SlothNLFormIntegrator
 *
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
#include <list>
#include <optional>
#include <span>
#include <string>
#include <typeinfo>
#include <utility>
#include <vector>

#include "Coefficients/AxiCylindricalCoefficient.hpp"
#include "Coefficients/Coefficient.hpp"
#include "Coefficients/Coefficients.hpp"
#include "Coefficients/FieldsAtPoints.hpp"
#include "Integrators/QuadraturePointsKernels.hpp"
#include "MAToolsProfiling/MATimersAPI.hxx"
#include "Options/ProblemsOptions.hpp"
#include "Parameters/Parameters.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Construct a new SlothNLFormIntegrator::SlothNLFormIntegrator object
 *
 * @tparam VARS
 * @param params
 * @param auxvars
 */
template <class VARS>
SlothNLFormIntegrator<VARS>::SlothNLFormIntegrator(Geometry geometry, const double time_step,
                                                   const std::vector<mfem::ParGridFunction> u_old,
                                                   const std::vector<mfem::ParGridFunction> aux_old,
                                                   const Parameters& params,
                                                   std::vector<VARS*> auxvars,
                                                   const std::vector<Coefficients>& coefficients)
    : geometry_(geometry),
      time_step_(time_step),
      u_old_(u_old),
      aux_old_gf_(aux_old),
      params_(params),
      coefficients_(coefficients) {
  this->nb_blk_ = this->u_old_.size();

  this->manage_auxiliary_variables(auxvars);

  this->aux_gf_ = this->get_aux_gf();
  this->aux_infos_ = this->get_aux_infos();
}

/**
 * @brief Return the vector of grid functions associated with the auxiliary variables
 *
 * @tparam VARS
 * @return std::vector<mfem::ParGridFunction>
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::manage_auxiliary_variables(std::vector<VARS*> auxvars) {
  this->auxvariables_ = auxvars;
  for (const auto& auxvar_vec : this->auxvariables_) {
    for (const auto& auxvar : auxvar_vec->getVariables()) {
      this->vect_aux_gf_.emplace_back(std::move(auxvar.get_gf()));

      std::vector<std::string> var_info = auxvar.get_additional_variable_info();

      this->vect_aux_infos_.emplace_back(std::move(var_info));
    }
  }

  this->nb_vaux_ = this->vect_aux_gf_.size();
}

/**
 * @brief Return a vector of GridFunction associated with auxiliary variables
 * @remark Order of the vector is implicitly the same as the order of auxiliary variables
 *
 * @tparam VARS
 * @return std::vector<mfem::ParGridFunction>
 */
template <class VARS>
std::vector<mfem::ParGridFunction> SlothNLFormIntegrator<VARS>::get_aux_gf() {
  return vect_aux_gf_;
}

/**
 * @brief Return a vector of the additional information (vector of string) associated with auxiliary
 * variables.
 * @remark Order of the vector is implicitly the same as the order of auxiliary variables
 * @remark The last element of the vector is the name of the variable
 *
 * @tparam VARS
 * @return std::vector<std::vector<std::string>>
 */
template <class VARS>
std::vector<std::vector<std::string>> SlothNLFormIntegrator<VARS>::get_aux_infos() {
  return this->vect_aux_infos_;
}

/**
 * @brief Verify that the coefficients associated with the integrator match the expected glossary
 *        types.
 *
 * The check is order-independent and ignores duplicates. If any required glossary type is missing,
 * the function aborts execution via MFEM_VERIFY.
 *
 * @tparam VARS Template parameter defining the variable set handled by the integrator.
 *
 * @param expected_types List of glossary types required by the current SLOTH-based integrator.
 *
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::check_coefficient_types(std::list<GlossaryType> expected_types) {
  for (const auto& coefficients : this->coefficients_) {
    auto vect_types = coefficients.get_types();
    std::list<GlossaryType> TestedGlossaryType;
    TestedGlossaryType.assign(vect_types.begin(), vect_types.end());
    expected_types.sort();
    TestedGlossaryType.sort();

    bool expected_types_found = std::ranges::includes(TestedGlossaryType, expected_types);

    MFEM_VERIFY(expected_types_found,
                "Error in " + this->integrator_name_ +
                    " at least one coefficient does not match with the expected list of "
                    "GlossaryType for the current SLOTH-based Integrator. Please check your data.");
  }
}

/**
 * @brief Verify that the coefficients associated with the integrator contain the expected custom
 *        quantities (see CustomQuantity()).
 *
 * @details To be called by custom integrators, as check_coefficient_types() for the built-in
 *          quantities. Aborts via MFEM_VERIFY if a name is missing in at least one block.
 *
 * @tparam VARS Template parameter defining the variable set handled by the integrator.
 * @param expected_names Names of the custom quantities required by the integrator.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::check_custom_coefficient_names(
    const std::list<std::string>& expected_names) {
  for (const auto& coefficients : this->coefficients_) {
    for (const auto& name : expected_names) {
      bool found = false;
      for (unsigned int i = 0; i < coefficients.size() && !found; i++) {
        found = coefficients[i].get_type() == GlossaryType::Custom &&
                coefficients[i].get_custom_name() == name;
      }
      MFEM_VERIFY(found, "Error in " + this->integrator_name_ + ": custom quantity '" + name +
                             "' not found in the coefficients. Please check your data.");
    }
  }
}

/**
 * @brief Retrieve a coefficient of a custom quantity by name and identifier.
 *
 * @tparam VARS Template parameter defining the variable set handled by the integrator.
 * @param blk          Index of the block.
 * @param custom_name  Name of the custom quantity (see CustomQuantity()).
 * @param id           Identifier of the coefficient.
 * @param bdr_id       Optional boundary id for boundary coefficients.
 * @return An std::optional containing the matching Coefficient if found; std::nullopt otherwise.
 */
template <class VARS>
std::optional<Coefficient> SlothNLFormIntegrator<VARS>::get_coefficient(
    const int blk, const std::string& custom_name, unsigned int id, std::optional<int> bdr_id) {
  const Coefficients& coefficients = this->coefficients_[blk];
  for (unsigned int i = 0; i < coefficients.size(); i++) {
    const auto& coef = coefficients[i];
    if (coef.get_type() != GlossaryType::Custom || coef.get_custom_name() != custom_name ||
        coef.get_id() != id) {
      continue;
    }
    if (!bdr_id.has_value()) {
      return coef;
    }
    const auto bdr_index = coef.get_bdr_index_coef();
    if (std::find(bdr_index.begin(), bdr_index.end(), bdr_id) != bdr_index.end()) {
      return coef;
    }
  }
  return std::nullopt;
}

/**
 * @brief Retrieve a coefficient by type and identifier.
 *
 * This function searches the list of coefficients associated with the
 * specified block (blk) and returns the coefficient that matches
 * the given glossary type, identifier and if given, the boundary id.
 *
 * @tparam VARS Template parameter defining the variables.
 *
 * @param blk     Index of the block.
 * @param type    Type of coefficient.
 * @param id      Identifier of the coefficient.
 * @param bdr_id  Optional boundary id for boundary coefficients.
 *
 * @return An std::optional containing the matching Coefficient if found;
 *         std::nullopt otherwise.
 */
template <class VARS>
std::optional<Coefficient> SlothNLFormIntegrator<VARS>::get_coefficient(const int blk,
                                                                        GlossaryType type,
                                                                        unsigned int id,
                                                                        std::optional<int> bdr_id) {
  const Coefficients& coefficients = this->coefficients_[blk];

  for (unsigned int i = 0; i < coefficients.size(); i++) {
    const auto& coef = coefficients[i];
    if (coef.get_type() == type && coef.get_id() == id) {
      if (bdr_id.has_value()) {
        auto bdr_index = coef.get_bdr_index_coef();
        bool bdr_id_found =
            std::find(bdr_index.begin(), bdr_index.end(), bdr_id) != bdr_index.end();
        if (bdr_id_found) return coef;
      } else {
        return coef;
      }
    }
  }
  return std::nullopt;
}

/**
 * @brief Set the current integration point.
 *
 * Wraps Tr.SetIntPoint(&ip) and keeps a pointer to the transformation so that
 * file-based coefficients can retrieve the physical coordinates of the point.
 * The physical coordinates are computed lazily (only if requested).
 *
 * @tparam VARS Template parameter defining the variables.
 * @param Tr Element transformation.
 * @param ip Integration point (reference coordinates).
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::set_int_point(mfem::ElementTransformation& Tr,
                                                const mfem::IntegrationPoint& ip) {
  Tr.SetIntPoint(&ip);
  this->current_tr_ = &Tr;
  this->x_ip_valid_ = false;
}

/**
 * @brief Return the physical coordinates of the current integration point.
 *
 * Computed once per integration point, then cached until the next call to set_int_point().
 *
 * @tparam VARS Template parameter defining the variables.
 * @return Physical coordinates of the current integration point.
 */
template <class VARS>
std::span<const double> SlothNLFormIntegrator<VARS>::get_physical_point() {
  MFEM_VERIFY(this->current_tr_ != nullptr,
              "Error in " + this->integrator_name_ +
                  ": no integration point set. Use set_int_point(Tr, ip) instead of "
                  "Tr.SetIntPoint(&ip).");
  if (!this->x_ip_valid_) {
    this->current_tr_->Transform(this->current_tr_->GetIntPoint(), this->x_ip_);
    this->x_ip_valid_ = true;
  }
  return std::span<const double>(this->x_ip_.GetData(), this->x_ip_.Size());
}

//////////////////////////////////////////////////////////////////////////////
// Assembly from the description of a term at an integration point
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Weight of an integration point: ip.weight |J|, times the axisymmetric factor if any.
 *
 * @tparam VARS Template parameter defining the variables.
 * @param Tr Element transformation (integration point already set).
 * @param ip Integration point.
 * @return Weight of the integration point.
 */
template <class VARS>
double SlothNLFormIntegrator<VARS>::point_weight(mfem::ElementTransformation& Tr,
                                                 const mfem::IntegrationPoint& ip) {
  double w = ip.weight * Tr.Weight();
  if (this->isAxisymmetric()) {
    w *= AxiCylindricalCoefficient().Eval(Tr, ip);
  }
  return w;
}

/**
 * @brief Values and physical gradients at the current integration point of fields given by their
 * element dofs (shape functions and their gradients already computed in pt_shape_, pt_dshape_).
 *
 * @tparam VARS Template parameter defining the variables.
 * @param fields Element dofs of the fields (same finite element as pt_shape_).
 * @param dim Space dimension.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::interpolate_fields(std::span<const mfem::Vector* const> fields,
                                                     const int dim) {
  const int n = static_cast<int>(fields.size());
  this->pt_values_.SetSize(n);
  this->pt_grad_.SetSize(this->point_gradients_ ? n * dim : 0);
  int k = 0;
  for (const mfem::Vector* dofs : fields) {
    MFEM_ASSERT(dofs->Size() == this->pt_shape_.Size(),
                "Interpolated field and finite element with different numbers of dofs");
    this->pt_values_(k) = this->pt_shape_ * (*dofs);
    if (this->point_gradients_) {
      mfem::Vector grad(this->pt_grad_.GetData() + k * dim, dim);
      this->pt_dshape_.MultTranspose(*dofs, grad);
    }
    ++k;
  }
}

/**
 * @brief Add to an element vector the residual of a term described at the integration points.
 *
 * At each point, the fields given by their element dofs and their physical gradients are
 * interpolated and passed to term.residual(QuadraturePoint, WeakForm&), which gives the factors
 * R.psi and R.grad_psi of the test function and of its gradient. Then
 * elvect += w (R.psi psi + R.grad_psi . grad(psi)).
 *
 * @tparam VARS Template parameter defining the variables.
 * @tparam Term Term with a method residual(const QuadraturePoint&, WeakForm&).
 * @param fe Finite element.
 * @param Tr Element transformation.
 * @param ir Integration rule.
 * @param fields Element dofs of the interpolated fields (on fe).
 * @param term Description of the term at an integration point.
 * @param elvect Element vector (sized by the caller).
 */
template <class VARS>
template <class Term>
void SlothNLFormIntegrator<VARS>::add_element_vector(
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    std::initializer_list<const mfem::Vector*> fields, Term&& term, mfem::Vector& elvect) {
  const int nd = fe.GetDof();
  const int dim = Tr.GetSpaceDim();
  this->pt_shape_.SetSize(nd);
  this->pt_dshape_.SetSize(nd, dim);
  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    this->set_int_point(Tr, ip);
    fe.CalcShape(ip, this->pt_shape_);
    if (this->point_gradients_) fe.CalcPhysDShape(Tr, this->pt_dshape_);
    this->interpolate_fields({fields.begin(), fields.size()}, dim);
    const QuadraturePoint p{q, dim, this->pt_values_.GetData(), this->pt_grad_.GetData()};
    WeakForm R;
    term.residual(p, R);
    const double w = this->point_weight(Tr, ip);
    elvect.Add(w * R.psi, this->pt_shape_);
    if (this->point_gradients_) {
      mfem::Vector f(R.grad_psi.c, dim);
      this->pt_dshape_.AddMult_a(w, f, elvect);
    }
  }
}

/**
 * @brief Add to an element matrix the derivative of a term described at the integration points.
 *
 * At each point, term.jacobian(QuadraturePoint, WeakFormDerivative&) gives the derivative dR of
 * the factors of psi and grad(psi) with respect to the unknown of the column block and to its
 * gradient (see add_point_jacobian), psi being the shape functions of the row element and phi
 * those of the column element.
 *
 * @tparam VARS Template parameter defining the variables.
 * @tparam Term Term with a method jacobian(const QuadraturePoint&, WeakFormDerivative&).
 * @param fe_row Finite element of the row block (test functions).
 * @param fe_col Finite element of the column block (unknown).
 * @param Tr Element transformation.
 * @param ir Integration rule.
 * @param fields Element dofs of the fields interpolated in QuadraturePoint (on fe_row).
 * @param term Description of the derivative of the term at an integration point.
 * @param elmat Element matrix (sized by the caller).
 */
template <class VARS>
template <class Term>
void SlothNLFormIntegrator<VARS>::add_element_grad(
    const mfem::FiniteElement& fe_row, const mfem::FiniteElement& fe_col,
    mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    std::initializer_list<const mfem::Vector*> fields, Term&& term,
    mfem::DenseMatrix& elmat) {
  const int nd_row = fe_row.GetDof();
  const int nd_col = fe_col.GetDof();
  const int dim = Tr.GetSpaceDim();
  this->pt_shape_.SetSize(nd_row);
  this->pt_dshape_.SetSize(nd_row, dim);
  this->pt_shape_col_.SetSize(nd_col);
  this->pt_dshape_col_.SetSize(nd_col, dim);
  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    this->set_int_point(Tr, ip);
    fe_row.CalcShape(ip, this->pt_shape_);
    fe_col.CalcShape(ip, this->pt_shape_col_);
    if (this->point_gradients_) {
      fe_row.CalcPhysDShape(Tr, this->pt_dshape_);
      fe_col.CalcPhysDShape(Tr, this->pt_dshape_col_);
    }
    this->interpolate_fields({fields.begin(), fields.size()}, dim);
    const QuadraturePoint p{q, dim, this->pt_values_.GetData(), this->pt_grad_.GetData()};
    WeakFormDerivative dR;
    term.jacobian(p, dR);
    const double w = this->point_weight(Tr, ip);
    this->add_point_jacobian(dR, w, this->pt_shape_, this->pt_dshape_, this->pt_shape_col_,
                             this->pt_dshape_col_, elmat);
  }
}

/**
 * @brief Prepares the shape functions of the blocks for add_blocks_vector / add_blocks_grad: the
 * blocks with the same finite element (same object) share their shape functions, computed for
 * the first of them (pt_group_). Group 0 uses pt_shape_ and pt_dshape_ (see point_shape).
 *
 * @tparam VARS Template parameter defining the variables.
 * @param el Finite elements of the blocks.
 * @param dim Space dimension.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::prepare_block_shapes(
    const mfem::Array<const mfem::FiniteElement*>& el, const int dim) {
  const int nb = el.Size();
  this->pt_group_.assign(static_cast<std::size_t>(nb), 0);
  this->pt_shapes_.resize(static_cast<std::size_t>(nb));
  this->pt_dshapes_.resize(static_cast<std::size_t>(nb));
  for (int b = 0; b < nb; ++b) {
    int g = b;
    for (int c = 0; c < b; ++c) {
      if (el[c] == el[b]) {
        g = c;
        break;
      }
    }
    this->pt_group_[static_cast<std::size_t>(b)] = g;
    if (g != b) continue;
    const int nd = el[b]->GetDof();
    if (b == 0) {
      this->pt_shape_.SetSize(nd);
      this->pt_dshape_.SetSize(nd, dim);
    } else {
      this->pt_shapes_[static_cast<std::size_t>(b)].SetSize(nd);
      this->pt_dshapes_[static_cast<std::size_t>(b)].SetSize(nd, dim);
    }
  }
}

/**
 * @brief Shape functions and their physical gradients at ip of each distinct finite element of
 * the blocks (see prepare_block_shapes). The integration point of Tr must be ip.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::calc_block_shapes(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationPoint& ip) {
  for (int b = 0; b < el.Size(); ++b) {
    if (this->pt_group_[static_cast<std::size_t>(b)] != b) continue;
    mfem::Vector& shape = b == 0 ? this->pt_shape_ : this->pt_shapes_[static_cast<std::size_t>(b)];
    mfem::DenseMatrix& dshape =
        b == 0 ? this->pt_dshape_ : this->pt_dshapes_[static_cast<std::size_t>(b)];
    el[b]->CalcShape(ip, shape);
    if (this->point_gradients_) el[b]->CalcPhysDShape(Tr, dshape);
  }
}

/// Shape functions of block b at the current point (see calc_block_shapes)
template <class VARS>
const mfem::Vector& SlothNLFormIntegrator<VARS>::block_shape(const int b) const {
  const int g = this->pt_group_[static_cast<std::size_t>(b)];
  return g == 0 ? this->pt_shape_ : this->pt_shapes_[static_cast<std::size_t>(g)];
}

/// Physical gradients of the shape functions of block b at the current point
template <class VARS>
const mfem::DenseMatrix& SlothNLFormIntegrator<VARS>::block_dshape(const int b) const {
  const int g = this->pt_group_[static_cast<std::size_t>(b)];
  return g == 0 ? this->pt_dshape_ : this->pt_dshapes_[static_cast<std::size_t>(g)];
}

/**
 * @brief Values and physical gradients at the current point of fields given by series of nb:
 * field k interpolated with the shape functions of block k % nb.
 *
 * @tparam VARS Template parameter defining the variables.
 * @param fields Element dofs of the fields.
 * @param nb Number of blocks.
 * @param dim Space dimension.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::interpolate_block_fields(
    std::span<const mfem::Vector* const> fields, const int nb, const int dim) {
  const int n = static_cast<int>(fields.size());
  MFEM_ASSERT(n % nb == 0, "Fields given by series of the number of blocks expected");
  this->pt_values_.SetSize(n);
  this->pt_grad_.SetSize(this->point_gradients_ ? n * dim : 0);
  for (int k = 0; k < n; ++k) {
    const mfem::Vector& dofs = *fields[static_cast<std::size_t>(k)];
    const mfem::Vector& shape = this->block_shape(k % nb);
    MFEM_ASSERT(dofs.Size() == shape.Size(),
                "Interpolated field and finite element with different numbers of dofs");
    this->pt_values_(k) = shape * dofs;
    if (this->point_gradients_) {
      mfem::Vector grad(this->pt_grad_.GetData() + k * dim, dim);
      this->block_dshape(k % nb).MultTranspose(dofs, grad);
    }
  }
}

/**
 * @brief Add to the element vectors the residual of each block, in one pass over the points of
 * ir (shape functions computed once per point and per distinct finite element of the blocks).
 *
 * @tparam VARS Template parameter defining the variables.
 * @tparam Term Term with a method residual(const QuadraturePoint&, int b, WeakForm&).
 * @param el Finite elements of the blocks (possibly different).
 * @param Tr Element transformation.
 * @param ir Integration rule (common to the blocks).
 * @param fields Element dofs of the interpolated fields, by series of nb: field k on the element
 * of block k % nb.
 * @param term Description of the term of block b at an integration point.
 * @param elvect Element vectors of the blocks (sized by the caller).
 */
template <class VARS>
template <class Term>
void SlothNLFormIntegrator<VARS>::add_blocks_vector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir, std::span<const mfem::Vector* const> fields,
    Term&& term, const mfem::Array<mfem::Vector*>& elvect) {
  const int nb = elvect.Size();
  const int dim = Tr.GetSpaceDim();
  this->prepare_block_shapes(el, dim);
  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    this->set_int_point(Tr, ip);
    this->calc_block_shapes(el, Tr, ip);
    this->interpolate_block_fields(fields, nb, dim);
    const QuadraturePoint p{q, dim, this->pt_values_.GetData(), this->pt_grad_.GetData()};
    const double w = this->point_weight(Tr, ip);
    for (int b = 0; b < nb; ++b) {
      WeakForm R;
      term.residual(p, b, R);
      elvect[b]->Add(w * R.psi, this->block_shape(b));
      if (this->point_gradients_) {
        mfem::Vector f(R.grad_psi.c, dim);
        this->block_dshape(b).AddMult_a(w, f, *elvect[b]);
      }
    }
  }
}

/**
 * @brief Add to the element matrices the derivative of the residual of each block (b, j), in one
 * pass over the points of ir (shape functions computed once per point and per distinct finite
 * element of the blocks). A block (b, j) for which jacobian returns false is skipped.
 *
 * @tparam VARS Template parameter defining the variables.
 * @tparam Term Term with a method
 *         jacobian(const QuadraturePoint&, int b, int j, WeakFormDerivative&) -> bool.
 * @param el Finite elements of the blocks (possibly different).
 * @param Tr Element transformation.
 * @param ir Integration rule (common to the blocks).
 * @param fields Element dofs of the interpolated fields (see add_blocks_vector).
 * @param term Description of the derivative of the term of block b with respect to block j.
 * @param elmats Element matrices of the blocks (sized by the caller).
 */
template <class VARS>
template <class Term>
void SlothNLFormIntegrator<VARS>::add_blocks_grad(const mfem::Array<const mfem::FiniteElement*>& el,
                                                  mfem::ElementTransformation& Tr,
                                                  const mfem::IntegrationRule& ir,
                                                  std::span<const mfem::Vector* const> fields,
                                                  Term&& term,
                                                  const mfem::Array2D<mfem::DenseMatrix*>& elmats) {
  const int nb = elmats.NumRows();
  const int dim = Tr.GetSpaceDim();
  this->prepare_block_shapes(el, dim);
  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    this->set_int_point(Tr, ip);
    this->calc_block_shapes(el, Tr, ip);
    this->interpolate_block_fields(fields, nb, dim);
    const QuadraturePoint p{q, dim, this->pt_values_.GetData(), this->pt_grad_.GetData()};
    const double w = this->point_weight(Tr, ip);
    for (int b = 0; b < nb; ++b) {
      for (int j = 0; j < nb; ++j) {
        WeakFormDerivative dR;
        if (!term.jacobian(p, b, j, dR)) continue;
        this->add_point_jacobian(dR, w, this->block_shape(b), this->block_dshape(b),
                                 this->block_shape(j), this->block_dshape(j), *elmats(b, j));
      }
    }
  }
}

/**
 * @brief Add to the element matrices of the row block b the derivative of its residual with
 * respect to each block j, the blocks being possibly on different finite elements: at each point,
 * term.jacobian(QuadraturePoint, j, WeakFormDerivative&) gives the derivative with respect to
 * block j. A block (b, j) for which jacobian returns false is skipped, without computing the
 * shape functions of the element of block j.
 *
 * @tparam VARS Template parameter defining the variables.
 * @tparam Term Term with a method
 *         jacobian(const QuadraturePoint&, int j, WeakFormDerivative&) -> bool.
 * @param b Row block.
 * @param el Finite elements of the blocks.
 * @param Tr Element transformation.
 * @param ir Integration rule.
 * @param fields Element dofs of the fields interpolated in QuadraturePoint (on el[b]).
 * @param term Description of the derivative of the term at an integration point.
 * @param elmats Element matrices of the blocks (sized by the caller).
 */
template <class VARS>
template <class Term>
void SlothNLFormIntegrator<VARS>::add_row_grad(
    const int b, const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir, std::initializer_list<const mfem::Vector*> fields,
    Term&& term, const mfem::Array2D<mfem::DenseMatrix*>& elmats) {
  const mfem::FiniteElement& fe = *el[b];
  const int nb = elmats.NumCols();
  const int nd = fe.GetDof();
  const int dim = Tr.GetSpaceDim();
  this->pt_shape_.SetSize(nd);
  this->pt_dshape_.SetSize(nd, dim);
  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    this->set_int_point(Tr, ip);
    fe.CalcShape(ip, this->pt_shape_);
    if (this->point_gradients_) fe.CalcPhysDShape(Tr, this->pt_dshape_);
    this->interpolate_fields({fields.begin(), fields.size()}, dim);
    const QuadraturePoint p{q, dim, this->pt_values_.GetData(), this->pt_grad_.GetData()};
    const double w = this->point_weight(Tr, ip);
    for (int j = 0; j < nb; ++j) {
      WeakFormDerivative dR;
      if (!term.jacobian(p, j, dR)) continue;
      if (el[j] == el[b]) {
        this->add_point_jacobian(dR, w, this->pt_shape_, this->pt_dshape_, this->pt_shape_,
                                 this->pt_dshape_, *elmats(b, j));
        continue;
      }
      const mfem::FiniteElement& fe_col = *el[j];
      this->pt_shape_col_.SetSize(fe_col.GetDof());
      this->pt_dshape_col_.SetSize(fe_col.GetDof(), dim);
      fe_col.CalcShape(ip, this->pt_shape_col_);
      if (this->point_gradients_) fe_col.CalcPhysDShape(Tr, this->pt_dshape_col_);
      this->add_point_jacobian(dR, w, this->pt_shape_, this->pt_dshape_, this->pt_shape_col_,
                               this->pt_dshape_col_, *elmats(b, j));
    }
  }
}

/**
 * @brief Add to an element matrix the contribution of one integration point:
 * elmat(i, j) += w (psi_i dR_psi[phi_j] + grad(psi_i) . dR_grad_psi[phi_j]), with
 * dR_psi[du] = dR.psi.du du + dR.psi.grad_du . grad(du) and
 * dR_grad_psi[du] = dR.grad_psi.du du + dR.grad_psi.grad_du grad(du).
 *
 * @tparam VARS Template parameter defining the variables.
 * @param dR Derivative of the weak form at the point.
 * @param w Weight of the point.
 * @param shape Shape functions psi of the row element at the point.
 * @param dshape Physical gradients of psi.
 * @param shape_col Shape functions phi of the column element at the point.
 * @param dshape_col Physical gradients of phi.
 * @param elmat Element matrix.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::add_point_jacobian(const WeakFormDerivative& dR, const double w,
                                                     const mfem::Vector& shape,
                                                     const mfem::DenseMatrix& dshape,
                                                     const mfem::Vector& shape_col,
                                                     const mfem::DenseMatrix& dshape_col,
                                                     mfem::DenseMatrix& elmat) {
  const int nd_col = shape_col.Size();
  this->pt_row_.SetSize(nd_col);
  if (!this->point_gradients_) {
    // Values only: dR_psi[du] = dR.psi.du du
    this->pt_row_.Set(dR.psi.du, shape_col);
    mfem::AddMult_a_VWt(w, shape, this->pt_row_, elmat);
    return;
  }
  const int dim = dshape.Width();
  this->pt_col_.SetSize(nd_col, dim);
  // dR_psi[phi_j] and dR_grad_psi[phi_j] for each column dof j
  for (int j = 0; j < nd_col; ++j) {
    double ds = dR.psi.du * shape_col(j);
    for (int e = 0; e < dim; ++e) ds += dR.psi.grad_du[e] * dshape_col(j, e);
    this->pt_row_(j) = ds;
    for (int d = 0; d < dim; ++d) {
      double df = dR.grad_psi.du[d] * shape_col(j);
      for (int e = 0; e < dim; ++e) df += dR.grad_psi.grad_du(d, e) * dshape_col(j, e);
      this->pt_col_(j, d) = df;
    }
  }
  mfem::AddMult_a_VWt(w, shape, this->pt_row_, elmat);
  mfem::AddMult_a_ABt(w, dshape, this->pt_col_, elmat);
}

//////////////////////////////////////////////////////////////////////////////
// Coefficient evaluation (by reference: no copy of the Coefficient object)
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Return the value of the coefficient
 * @remark by default values = {u,un} and aux_variables remain accessible in the method with the
 * class variable aux_gf_
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param coef   Coefficient (may be modified: coordinates are set before evaluation).
 * @param values Vector of current and previous solution values (default: {u, u_old}).
 *
 * @return The computed scalar value of the coefficient.
 */
template <class VARS>
double SlothNLFormIntegrator<VARS>::eval_coefficient(Coefficient& coef,
                                                     const std::span<const double>& values,
                                                     const std::span<const double>& aux_values,
                                                     const int var_blk) {
  if (coef.uses_coordinates()) {
    coef.set_coordinates(this->get_physical_point());
  }
  if (coef.is_file()) {
    return coef.compute(this->get_physical_point(), std::span<const double>());
  }
  if (coef.is_scalar()) {
    return coef.compute();
  } else {
    const auto [u, un] = this->coefficient_inputs(coef, values, var_blk);
    if (coef.is_semi_implicit()) {
      return coef.compute(u, un, aux_values);
    } else {
      return coef.compute(coef.is_implicit() ? u : un, aux_values);
    }
  }
}

/**
 * @brief Compute the value of a specific component of the gradient of a coefficient.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param coef   Coefficient whose gradient is to be computed.
 * @param blk    Index of the gradient.
 * @param values Vector of current and previous solution values (default: {u, u_old}).
 *
 * @return The computed scalar value of the gradient component of the coefficient.
 */
template <class VARS>
double SlothNLFormIntegrator<VARS>::eval_gradient_coefficient(
    Coefficient& coef, const int blk, const std::span<const double>& values,
    const std::span<const double>& aux_values, const int var_blk) {
  if (coef.uses_coordinates()) {
    coef.set_coordinates(this->get_physical_point());
  }
  if (coef.is_scalar() || coef.is_explicit() || coef.is_file()) {
    return 0.0;
  }
  // Coefficient of one variable: derivative with respect to its own block only
  const bool single = coef.is_single_variable();
  if (single && blk != var_blk) return 0.0;
  const int i = single ? 0 : blk;
  const auto [u, un] = this->coefficient_inputs(coef, values, var_blk);
  if (coef.is_semi_implicit()) {
    return coef.compute_gradient(i, u, un, aux_values);
  } else {
    return coef.compute_gradient(i, coef.is_implicit() ? u : un, aux_values);
  }
}

/**
 * @brief Compute the value of a specific component of the gradient of an energy coefficient.
 *
 * This method must be applied when the time discretization concerns the first derivative of the
 * coefficient (as the free energy and the interpolation function). In that case, when time scheme
 * is explicit, first derivative are not equal to zero.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param coef   Coefficient whose gradient is to be computed.
 * @param blk    Index of the gradient.
 * @param values Vector of current and previous solution values (default: {u, u_old}).
 *
 * @return The computed scalar value of the gradient component of the coefficient.
 */
template <class VARS>
double SlothNLFormIntegrator<VARS>::eval_gradient_energy_coefficient(
    Coefficient& coef, const int blk, const std::span<const double>& values,
    const std::span<const double>& aux_values, const int var_blk) {
  if (coef.uses_coordinates()) {
    coef.set_coordinates(this->get_physical_point());
  }
  if (coef.is_scalar() || coef.is_file()) {
    return 0.0;
  }
  // Coefficient of one variable: derivative with respect to its own block only
  const bool single = coef.is_single_variable();
  if (single && blk != var_blk) return 0.0;
  const int i = single ? 0 : blk;
  const auto [u, un] = this->coefficient_inputs(coef, values, var_blk);
  if (coef.is_semi_implicit()) {
    return coef.compute_gradient(i, u, un, aux_values);
  } else {
    return coef.compute_gradient(i, coef.is_implicit() ? u : un, aux_values);
  }
}

/**
 * @brief Compute the value of a specific component of the Hessian of a  coefficient.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param coef   Coefficient whose Hessian is to be computed.
 * @param iblk   Index of the row  of the Hessian component.
 * @param jblk   Index of the column of the Hessian component.
 * @param values Vector of current and previous solution values (default: {u, u_old}).
 *
 * @return The computed scalar value of the Hessian component for the given coefficient.
 */
template <class VARS>
double SlothNLFormIntegrator<VARS>::eval_hessian_coefficient(
    Coefficient& coef, const int iblk, const int jblk, const std::span<const double>& values,
    const std::span<const double>& aux_values, const int var_blk) {
  if (coef.uses_coordinates()) {
    coef.set_coordinates(this->get_physical_point());
  }
  if (coef.is_scalar() || coef.is_explicit() || coef.is_file()) {
    return 0.0;
  }
  // Coefficient of one variable: only the second derivative with respect to its own block
  const bool single = coef.is_single_variable();
  if (single && (iblk != var_blk || jblk != var_blk)) return 0.0;
  const int i = single ? 0 : iblk;
  const int j = single ? 0 : jblk;
  const auto [u, un] = this->coefficient_inputs(coef, values, var_blk);
  if (coef.is_semi_implicit()) {
    return coef.compute_hessian(i, j, u, un, aux_values);
  } else {
    return coef.compute_hessian(i, j, u, aux_values);
  }
}

/**
 * @brief {u_old + dt k, u_old} from {k, u_old}, for the integrators of the time derivative
 * (see the declaration).
 */
template <class VARS>
std::span<const double> SlothNLFormIntegrator<VARS>::values_at_end_of_step(
    const std::span<const double>& values) {
  const std::size_t nb = static_cast<std::size_t>(this->nb_blk_);
  MFEM_VERIFY(values.size() == 2 * nb, "Error in " + this->integrator_name_ +
                                           ": {k, u_old} expected at the integration point.");
  this->u_end_.resize(2 * nb);
  for (std::size_t b = 0; b < nb; ++b) {
    this->u_end_[b] = values[nb + b] + this->time_step_ * values[b];
    this->u_end_[nb + b] = values[nb + b];
  }
  return std::span<const double>(this->u_end_);
}

/**
 * @brief Values given to a coefficient at the current point: all the blocks {u, u_old}, or
 * only the values of block var_blk for a coefficient of one variable.
 *
 * @param values {u, u_old} at the current point (u_old may be absent)
 */
template <class VARS>
std::pair<std::span<const double>, std::span<const double>>
SlothNLFormIntegrator<VARS>::coefficient_inputs(const Coefficient& coef,
                                                const std::span<const double>& values,
                                                const int var_blk) const {
  const std::size_t nb = std::min(static_cast<std::size_t>(this->nb_blk_), values.size());
  std::span<const double> u = values.first(nb);
  std::span<const double> un = values.subspan(nb);
  if (coef.is_single_variable()) {
    const auto k = static_cast<std::size_t>(var_blk);
    MFEM_VERIFY(k < u.size(), "Error in " + this->integrator_name_ +
                                  ": coefficient of one variable evaluated for block " +
                                  std::to_string(var_blk) + ", which does not exist.");
    u = u.subspan(k, 1);
    un = k < un.size() ? un.subspan(k, 1) : std::span<const double>();
  }
  return {u, un};
}

//////////////////////////////////////////////////////////////////////////////
// Evaluation of {u, u_old} and of the auxiliary fields at integration points
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief True if two finite elements are interchangeable for the evaluation of a field
 *        (same type, geometry, order, number of dofs and map/range types).
 *
 * @tparam VARS Template parameter defining the variables.
 */
template <class VARS>
bool SlothNLFormIntegrator<VARS>::same_finite_element(const mfem::FiniteElement& a,
                                                      const mfem::FiniteElement& b) {
  if (&a == &b) return true;
  return typeid(a) == typeid(b) && a.GetGeomType() == b.GetGeomType() &&
         a.GetOrder() == b.GetOrder() && a.GetDof() == b.GetDof() &&
         a.GetMapType() == b.GetMapType() && a.GetRangeType() == b.GetRangeType();
}

/**
 * @brief True if all the blocks share the same finite element.
 *
 * @tparam VARS Template parameter defining the variables.
 */
template <class VARS>
bool SlothNLFormIntegrator<VARS>::same_finite_elements(
    const mfem::Array<const mfem::FiniteElement*>& el) {
  for (int b = 1; b < el.Size(); ++b) {
    if (!same_finite_element(*el[0], *el[b])) return false;
  }
  return true;
}

/**
 * @brief Prepare the evaluation of {u, u_old} and of the auxiliary fields on the current element.
 *
 * Must be called at the beginning of each AssembleElementVector/AssembleElementGrad that uses
 * values_at_ip().
 *
 * When all the blocks share the same finite element, the values at every point of `ir` are
 * computed here once for all the blocks: the element dofs of u_old and of the auxiliary fields
 * are extracted once per element, and the value at a point is the dot product with the shape
 * functions, i.e. exactly what GridFunction::GetValue(Tr, ip) computes. An auxiliary field whose
 * finite element differs from the one of the blocks is evaluated with GetValue.
 *
 * Otherwise nothing is cached and values_at_ip() evaluates the fields at each call.
 *
 * @tparam VARS Template parameter defining the variables.
 * @param el     Finite elements of the blocks.
 * @param Tr     Element transformation (its integration point is modified).
 * @param elfun  Current element dofs of the blocks.
 * @param aux_gf Auxiliary fields, in the order expected by the coefficients.
 * @param ir     Integration rule used by the caller.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::prepare_element_values(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const std::vector<mfem::ParGridFunction>& aux_gf,
    const mfem::IntegrationRule& ir) {
  this->ipv_ir_ = nullptr;
  this->ipv_element_ = Tr.ElementNo;

  const int nb = el.Size();
  const std::size_t unb = static_cast<std::size_t>(nb);
  const std::size_t naux = aux_gf.size();
  if (!same_finite_elements(el) || this->u_old_.size() < unb) return;

  const mfem::FiniteElement& fe = *el[0];
  // Shape functions in reference space (GetValue uses CalcPhysShape otherwise)
  if (fe.GetMapType() != mfem::FiniteElement::VALUE) return;
  const int elem = Tr.ElementNo;

  // Element dofs of u_old (u_old lives on the finite element space of its block)
  this->ipv_uold_dofs_.resize(unb);
  for (std::size_t b = 0; b < unb; ++b) {
    const mfem::FiniteElementSpace* fes = this->u_old_[b].FESpace();
    if (elem >= fes->GetNE() || !same_finite_element(*fes->GetFE(elem), fe)) return;
    this->u_old_[b].GetElementDofValues(elem, this->ipv_uold_dofs_[b]);
  }

  // Element dofs of the auxiliary fields sharing the finite element of the blocks
  this->ipv_aux_dofs_.resize(naux);
  this->ipv_aux_dot_.assign(naux, 0);
  bool any_getvalue = false;
  for (std::size_t k = 0; k < naux; ++k) {
    const mfem::FiniteElementSpace* fes = aux_gf[k].FESpace();
    if (elem < fes->GetNE() && same_finite_element(*fes->GetFE(elem), fe)) {
      aux_gf[k].GetElementDofValues(elem, this->ipv_aux_dofs_[k]);
      this->ipv_aux_dot_[k] = 1;
    } else {
      any_getvalue = true;
    }
  }

  // Values at every integration point
  const int nip = ir.GetNPoints();
  this->ipv_shape_.SetSize(fe.GetDof());
  this->ipv_u_table_.resize(static_cast<std::size_t>(nip) * 2 * unb);
  this->ipv_aux_table_.resize(static_cast<std::size_t>(nip) * naux);
  for (int i = 0; i < nip; ++i) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(i);
    fe.CalcShape(ip, this->ipv_shape_);

    double* u = this->ipv_u_table_.data() + static_cast<std::size_t>(i) * 2 * unb;
    for (std::size_t b = 0; b < unb; ++b) {
      u[b] = (*elfun[static_cast<int>(b)]) * this->ipv_shape_;
      u[b + unb] = this->ipv_uold_dofs_[b] * this->ipv_shape_;
    }

    if (any_getvalue) this->set_int_point(Tr, ip);
    double* aux = this->ipv_aux_table_.data() + static_cast<std::size_t>(i) * naux;
    for (std::size_t k = 0; k < naux; ++k) {
      aux[k] = this->ipv_aux_dot_[k] ? this->ipv_aux_dofs_[k] * this->ipv_shape_
                                     : aux_gf[k].GetValue(Tr, ip);
    }
  }

  this->ipv_ir_ = &ir;
  this->ipv_nb_ = nb;
  this->ipv_naux_ = naux;
}

/**
 * @brief {u, u_old} and auxiliary values at the integration point `i` of `ir`.
 *
 * Returns the values computed by prepare_element_values() when available. Otherwise the values
 * are evaluated here: current values with the shape functions `Psi` of the
 * current block, u_old and auxiliary fields with GridFunction::GetValue (the integration point of
 * Tr must then be set by the caller).
 *
 * The returned spans remain valid until the next call to values_at_ip() or
 * prepare_element_values().
 *
 * @tparam VARS Template parameter defining the variables.
 */
template <class VARS>
typename SlothNLFormIntegrator<VARS>::IpValues SlothNLFormIntegrator<VARS>::values_at_ip(
    const mfem::IntegrationRule& ir, const int i, const mfem::Vector& Psi,
    const mfem::Array<const mfem::Vector*>& elfun, const std::vector<mfem::ParGridFunction>& aux_gf,
    mfem::ElementTransformation& Tr) {
  const int nb = elfun.Size();
  const std::size_t unb = static_cast<std::size_t>(nb);
  const std::size_t naux = aux_gf.size();

  if (this->ipv_ir_ == &ir && this->ipv_element_ == Tr.ElementNo && this->ipv_nb_ == nb &&
      this->ipv_naux_ == naux) {
    const std::size_t ui = static_cast<std::size_t>(i);
    return {std::span<const double>(this->ipv_u_table_.data() + ui * 2 * unb, 2 * unb),
            std::span<const double>(this->ipv_aux_table_.data() + ui * naux, naux)};
  }

  // No values cached for this element: evaluation at the point
  const mfem::IntegrationPoint& ip = ir.IntPoint(i);
  this->ipv_u_.resize(2 * unb);
  this->ipv_aux_.resize(naux);
  for (std::size_t k = 0; k < naux; ++k) {
    this->ipv_aux_[k] = aux_gf[k].GetValue(Tr, ip);
  }
  for (std::size_t b = 0; b < unb; ++b) {
    this->ipv_u_[b] = (*elfun[static_cast<int>(b)]) * Psi;
    this->ipv_u_[b + unb] = this->u_old_[b].GetValue(Tr, ip);
  }
  return {std::span<const double>(this->ipv_u_), std::span<const double>(this->ipv_aux_)};
}

/**
 * @brief Gradient of a field at the current integration point of the current element.
 *
 * Same computation as SlothGridFunction::GetGradient (element dofs times the physical gradients
 * of the shape functions), without copying the field into a SlothGridFunction.
 *
 * @tparam VARS Template parameter defining the variables.
 * @param gf      Field (defined on the mesh of the current element).
 * @param Tr      Element transformation (only the element number is used).
 * @param gradPsi Physical gradients of the shape functions at the current integration point.
 * @param grad    Gradient of the field (output).
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::element_gradient(const mfem::ParGridFunction& gf,
                                                   const mfem::ElementTransformation& Tr,
                                                   const mfem::DenseMatrix& gradPsi,
                                                   mfem::Vector& grad) {
  gf.GetElementDofValues(Tr.ElementNo, this->grad_dofs_);
  gradPsi.MultTranspose(this->grad_dofs_, grad);
}

/**
 * @brief Indicates whether the Problem uses an axisymmetric geometry.
 *
 * @tparam VAR Type representing the problem variables.
 *
 * @retval true The problem geometry is axisymmetric.
 * @retval false The problem geometry is not axisymmetric.
 */
template <class VARS>
bool SlothNLFormIntegrator<VARS>::isAxisymmetric() const noexcept {
  return this->geometry_ == Geometry::Axisymmetric;
}

/**
 * @brief Set the physical time step of the current step
 *
 * @tparam VAR Type representing the problem variables.
 * @param dt the physical time
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::set_physical_time_step(const double dt) {
  this->physical_time_step_ = dt;
}

/**
 * @brief Return the physical time step of the current step
 *
 * @tparam VAR Type representing the problem variables.
 */
template <class VARS>
double SlothNLFormIntegrator<VARS>::get_physical_time_step() const {
  return this->physical_time_step_ > 0. ? this->physical_time_step_ : this->time_step_;
}

/**
 * @brief Set the weight of the theta-scheme (see theta_)
 *
 * @tparam VAR Type representing the problem variables.
 * @param theta weight in [0, 1]; a value different from 1 requires supports_theta()
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::set_theta(const double theta) {
  MFEM_VERIFY(theta >= 0. && theta <= 1.,
              "Error in " + this->integrator_name_ + ": theta must be in [0, 1].");
  MFEM_VERIFY(theta == 1. || this->supports_theta(),
              "Error in " + this->integrator_name_ +
                  ": the theta-scheme is not implemented in this integrator (theta must be 1).");
  this->theta_ = theta;
}
/**
 * @brief Evaluates a coefficient at all the integration points of an element.
 *
 * The coefficient is evaluated by batch with its evaluation structure when it has one
 * (FunctionCoefficient::eval_batch: coefficients generated from a JSON file), and point by point
 * otherwise (hand-written FunctionCoefficient...). A constant coefficient is evaluated once, a
 * coefficient from a file at the physical points of the element (eval_file_at_points).
 * In all cases, out holds the same values as the point by point evaluation (eval_coefficient,
 * eval_gradient_coefficient, eval_gradient_energy_coefficient, eval_hessian_coefficient):
 *  - the values of the variables are selected according to the scheme of the coefficient: u
 *    (implicit), u_old (explicit), u and u_old (semi-implicit);
 *  - a coefficient of one variable is evaluated on the block var_blk only, and its derivatives
 *    with respect to the other blocks are zero;
 *  - the second derivatives of an explicit coefficient are zero.
 *
 * @param coef Coefficient to evaluate
 * @param var_blk Block of the variable of a coefficient of one variable (see eval_coefficient)
 * @param outputs Requested outputs: CoefValue, CoefFirstDerivative, CoefSecondDerivative (with |)
 * @param fe Finite element of the blocks
 * @param Tr Transformation of the element
 * @param ir Integration rule
 * @param elfun Values of the dofs of each block on the element
 * @param aux_gf Auxiliary fields
 * @param out Values at the points
 * @param values_at Values of the variables: unknowns {u, u_old}, or end of the step
 *        {u_old + dt k, u_old} for the integrators of the time derivative
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::eval_coefficient_at_points(
    Coefficient& coef, const int var_blk, const unsigned int outputs, const mfem::FiniteElement& fe,
    mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    const mfem::Array<const mfem::Vector*>& elfun, const std::vector<mfem::ParGridFunction>& aux_gf,
    CoefficientAtPoints& out, const ValuesAt values_at) {
  const auto np = static_cast<std::size_t>(ir.GetNPoints());
  const auto nb = static_cast<std::size_t>(elfun.Size());
  const bool want_value = (outputs & CoefValue) != 0u;
  const bool want_first_derivative = (outputs & CoefFirstDerivative) != 0u;
  const bool want_second_derivative = (outputs & CoefSecondDerivative) != 0u;

  // Values prepared at all the points of the local mesh (see prepare_quadrature_points)
  if (this->read_prepared_coefficient(coef, var_blk, outputs, aux_gf, values_at, Tr.ElementNo, ir,
                                      out)) {
    return;
  }

  out.nb = elfun.Size();
  out.is_explicit = coef.is_explicit();
  out.by_batch = false;
  out.F.assign(want_value ? np : 0, 0.);
  out.dF.assign(want_first_derivative ? np * nb : 0, 0.);
  out.d2F.assign(want_second_derivative ? np * nb * nb : 0, 0.);

  // Constant coefficient: same value at all the points, zero derivatives
  if (coef.is_scalar()) {
    if (want_value) std::ranges::fill(out.F, coef.compute());
    return;
  }
  // Coefficient from a file: tabulated values at the physical points, zero derivatives
  if (coef.is_file()) {
    if (want_value) this->eval_file_at_points(coef, Tr, ir, out);
    return;
  }

  const ElementValues values = this->values_at_points(fe, Tr, ir, elfun, aux_gf, values_at);
  const bool coordinates = coef.uses_coordinates() && coef.batch_nb_variables() > 0;
  out.by_batch = this->eval_by_batch(
      coef, var_blk, outputs, ir.GetNPoints(), values,
      coordinates ? this->element_coordinates(Tr, ir) : std::span<const double>(), out);
  if (!out.by_batch) {
    this->eval_point_by_point(coef, var_blk, outputs, Tr, ir, values, out);
  }
}

/**
 * @brief Values {u, u_old} and auxiliary fields at the integration points of an element.
 *
 * Tables of prepare_element_values if they are prepared for this element and this rule (same
 * layout, no copy), computed point by point with values_at_ip otherwise. For the integrators of
 * the time derivative (ValuesAt::EndOfStep), {k, u_old} is replaced by {u_old + dt k, u_old}, as
 * in values_at_end_of_step. For the energies of the system (ValuesAt::Current), {u, u_old} is
 * replaced by {u, u}.
 *
 * @return Views on the values: valid until the next evaluation
 */
template <class VARS>
typename SlothNLFormIntegrator<VARS>::ElementValues SlothNLFormIntegrator<VARS>::values_at_points(
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    const mfem::Array<const mfem::Vector*>& elfun, const std::vector<mfem::ParGridFunction>& aux_gf,
    const ValuesAt values_at) {
  ElementValues values;
  values.nb = static_cast<std::size_t>(elfun.Size());
  values.naux = aux_gf.size();
  const int nip = ir.GetNPoints();
  const auto np = static_cast<std::size_t>(nip);
  const std::size_t width = 2 * values.nb;  // [u, u_old] at one point

  const bool table = this->ipv_ir_ == &ir && this->ipv_element_ == Tr.ElementNo &&
                     this->ipv_nb_ == elfun.Size() && this->ipv_naux_ == values.naux;
  if (table) {
    values.u_uold = std::span<const double>(this->ipv_u_table_).first(np * width);
    values.aux = std::span<const double>(this->ipv_aux_table_).first(np * values.naux);
  } else {
    this->ipv_shape_.SetSize(fe.GetDof());
    this->cap_u_.resize(np * width);
    this->cap_aux_.resize(np * values.naux);
    for (int q = 0; q < nip; ++q) {
      const mfem::IntegrationPoint& ip = ir.IntPoint(q);
      this->set_int_point(Tr, ip);
      fe.CalcShape(ip, this->ipv_shape_);
      const auto ipv = this->values_at_ip(ir, q, this->ipv_shape_, elfun, aux_gf, Tr);
      const auto uq = static_cast<std::size_t>(q);
      std::ranges::copy(ipv.u, this->cap_u_.begin() + static_cast<std::ptrdiff_t>(uq * width));
      std::ranges::copy(ipv.aux,
                        this->cap_aux_.begin() + static_cast<std::ptrdiff_t>(uq * values.naux));
    }
    values.u_uold = this->cap_u_;
    values.aux = this->cap_aux_;
  }

  if (values_at == ValuesAt::EndOfStep) {
    // [k, u_old] -> [u_old + dt k, u_old], as values_at_end_of_step
    this->cap_u_end_of_step_.resize(np * width);
    const std::size_t nb = values.nb;
    for (std::size_t q = 0; q < np; ++q) {
      const std::span<const double> k_uold = values.u_uold_at(q);
      const std::span<double> u_end_of_step =
          std::span<double>(this->cap_u_end_of_step_).subspan(q * width, width);
      for (std::size_t b = 0; b < nb; ++b) {
        u_end_of_step[b] = k_uold[nb + b] + this->time_step_ * k_uold[b];
        u_end_of_step[nb + b] = k_uold[nb + b];
      }
    }
    values.u_uold = this->cap_u_end_of_step_;
  } else if (values_at == ValuesAt::Current) {
    // [u, u_old] -> [u, u] (same work array as the end of the step)
    this->cap_u_end_of_step_.resize(np * width);
    const std::size_t nb = values.nb;
    for (std::size_t q = 0; q < np; ++q) {
      const std::span<const double> u_uold = values.u_uold_at(q);
      const std::span<double> u_u =
          std::span<double>(this->cap_u_end_of_step_).subspan(q * width, width);
      for (std::size_t b = 0; b < nb; ++b) {
        u_u[b] = u_uold[b];
        u_u[nb + b] = u_uold[b];
      }
    }
    values.u_uold = this->cap_u_end_of_step_;
  }
  return values;
}

/**
 * @brief Evaluation by batch of a coefficient with an evaluation structure (see
 * FunctionCoefficient::eval_batch), at npts points: the integration points of an element, or all
 * the points of the local mesh (see prepare_quadrature_points).
 *
 * The values given to the coefficient are selected according to its scheme and, for a
 * coefficient of one variable, its block; the derivatives returned with respect to its variables
 * are then stored with respect to the blocks of the integrator. out.F, out.dF and out.d2F are
 * sized by the caller.
 *
 * @param npts Number of points
 * @param values {u, u_old} and auxiliary fields at the points
 * @param coordinates Physical coordinates of the points (dim per point), empty if the coefficient
 *        does not use them
 * @return false if the coefficient has no evaluation structure (nothing is computed)
 */
template <class VARS>
bool SlothNLFormIntegrator<VARS>::eval_by_batch(const Coefficient& coef, const int var_blk,
                                                const unsigned int outputs, const int npts,
                                                const ElementValues& values,
                                                const std::span<const double>& coordinates,
                                                CoefficientAtPoints& out) {
  if (coef.batch_nb_variables() <= 0) {
    return false;
  }
  const bool want_value = (outputs & CoefValue) != 0u;
  const bool want_first_derivative = (outputs & CoefFirstDerivative) != 0u;
  const bool want_second_derivative = (outputs & CoefSecondDerivative) != 0u;
  const int nip = npts;
  const auto np = static_cast<std::size_t>(nip);
  const std::size_t nb = values.nb;

  const bool single = coef.is_single_variable();
  MFEM_VERIFY(!single || (var_blk >= 0 && static_cast<std::size_t>(var_blk) < nb),
              "Error in " + this->integrator_name_ +
                  ": coefficient of one variable evaluated for block " + std::to_string(var_blk) +
                  ", which does not exist.");
  // Values given to the coefficient: n per point, as in the point by point evaluation; its
  // derivatives are taken with respect to its nc first variables
  const std::size_t n = single ? 1 : nb;
  const auto nc = static_cast<std::size_t>(coef.batch_nb_variables());
  MFEM_VERIFY(nc <= n, "Error in " + this->integrator_name_ + ": coefficient of " +
                           std::to_string(nc) + " variables evaluated with " + std::to_string(n) +
                           " values.");
  const bool semi = coef.is_semi_implicit();
  const bool previous = coef.is_explicit();
  // Block of the k-th variable of the coefficient
  const auto block = [single, var_blk](const std::size_t k) {
    return single ? static_cast<std::size_t>(var_blk) : k;
  };

  // Inputs written on the host (HostWrite: the device copy, if any, is no longer valid)
  out.values.SetSize(static_cast<int>(np * n));
  out.explicit_values.SetSize(semi ? static_cast<int>(np * n) : 0);
  const std::span<double> h_values(out.values.HostWrite(), np * n);
  const std::span<double> h_explicit(semi ? out.explicit_values.HostWrite() : nullptr,
                                     semi ? np * n : 0);
  for (std::size_t q = 0; q < np; ++q) {
    const std::span<const double> u_uold = values.u_uold_at(q);
    for (std::size_t k = 0; k < n; ++k) {
      const std::size_t b = block(k);
      h_values[q * n + k] = previous ? u_uold[nb + b] : u_uold[b];
      if (semi) h_explicit[q * n + k] = u_uold[nb + b];
    }
  }
  out.auxiliary_values.SetSize(static_cast<int>(values.aux.size()));
  if (!values.aux.empty()) {
    std::ranges::copy(values.aux, out.auxiliary_values.HostWrite());
  }
  out.coordinates.SetSize(static_cast<int>(coordinates.size()));
  if (!coordinates.empty()) {
    std::ranges::copy(coordinates, out.coordinates.HostWrite());
  }

  // Second derivatives of an explicit coefficient: zero, not computed
  const bool batch_second_derivative = want_second_derivative && !previous;
  out.batch_F.SetSize(want_value ? nip : 0);
  out.batch_gradient.SetSize(want_first_derivative ? static_cast<int>(np * nc) : 0);
  out.batch_hessian.SetSize(batch_second_derivative ? static_cast<int>(np * nc * nc) : 0);
  if (!coef.eval_batch(nip, out.values, out.explicit_values, out.auxiliary_values, out.coordinates,
                       want_value ? &out.batch_F : nullptr,
                       want_first_derivative ? &out.batch_gradient : nullptr,
                       batch_second_derivative ? &out.batch_hessian : nullptr)) {
    return false;
  }

  // Outputs written where the loop ran: read on the host, stored with respect to the blocks
  if (want_value) {
    std::ranges::copy(std::span<const double>(out.batch_F.HostRead(), np), out.F.begin());
  }
  if (want_first_derivative) {
    const std::span<const double> gradient(out.batch_gradient.HostRead(), np * nc);
    for (std::size_t q = 0; q < np; ++q) {
      for (std::size_t k = 0; k < nc; ++k) {
        out.dF[q * nb + block(k)] = gradient[q * nc + k];
      }
    }
  }
  if (batch_second_derivative) {
    const std::span<const double> hessian(out.batch_hessian.HostRead(), np * nc * nc);
    for (std::size_t q = 0; q < np; ++q) {
      for (std::size_t k = 0; k < nc; ++k) {
        for (std::size_t l = 0; l < nc; ++l) {
          out.d2F[(q * nb + block(k)) * nb + block(l)] = hessian[(q * nc + k) * nc + l];
        }
      }
    }
  }
  return true;
}

/**
 * @brief Evaluation of a coefficient from a file at all the integration points of an element: one
 * call of FileCoefficient::eval_batch at the physical points, computed as in get_physical_point
 * (same values as eval_coefficient point by point).
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::eval_file_at_points(const Coefficient& coef,
                                                      mfem::ElementTransformation& Tr,
                                                      const mfem::IntegrationRule& ir,
                                                      CoefficientAtPoints& out) {
  const int nip = ir.GetNPoints();
  const int dim = Tr.GetSpaceDim();
  out.coordinates.SetSize(nip * dim);
  double* x = out.coordinates.HostWrite();
  for (int q = 0; q < nip; ++q) {
    this->set_int_point(Tr, ir.IntPoint(q));
    std::ranges::copy(this->get_physical_point(), x + static_cast<std::ptrdiff_t>(q) * dim);
  }
  out.batch_F.SetSize(nip);
  const mfem::Vector none;
  MFEM_VERIFY(
      coef.eval_batch(nip, none, none, none, out.coordinates, &out.batch_F, nullptr, nullptr),
      "Error in " + this->integrator_name_ + ": evaluation of a coefficient from a file.");
  std::ranges::copy(std::span<const double>(out.batch_F.HostRead(), static_cast<std::size_t>(nip)),
                    out.F.begin());
  out.by_batch = true;
}

/**
 * @brief Evaluation point by point of a coefficient without evaluation structure (hand-written
 * FunctionCoefficient...), at all the integration points of an element, with
 * eval_coefficient, eval_gradient_energy_coefficient and eval_hessian_coefficient.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::eval_point_by_point(Coefficient& coef, const int var_blk,
                                                      const unsigned int outputs,
                                                      mfem::ElementTransformation& Tr,
                                                      const mfem::IntegrationRule& ir,
                                                      const ElementValues& values,
                                                      CoefficientAtPoints& out) {
  const bool want_value = (outputs & CoefValue) != 0u;
  const bool want_first_derivative = (outputs & CoefFirstDerivative) != 0u;
  const bool want_second_derivative = (outputs & CoefSecondDerivative) != 0u;
  const int nb = static_cast<int>(values.nb);

  for (int q = 0; q < ir.GetNPoints(); ++q) {
    this->set_int_point(Tr, ir.IntPoint(q));
    const auto uq = static_cast<std::size_t>(q);
    const std::span<const double> u_uold = values.u_uold_at(uq);
    const std::span<const double> aux = values.aux_at(uq);
    if (want_value) {
      out.F[uq] = this->eval_coefficient(coef, u_uold, aux, var_blk);
    }
    for (int i = 0; i < nb && want_first_derivative; ++i) {
      out.dF[uq * values.nb + static_cast<std::size_t>(i)] =
          this->eval_gradient_energy_coefficient(coef, i, u_uold, aux, var_blk);
    }
    for (int i = 0; i < nb && want_second_derivative; ++i) {
      for (int j = 0; j < nb; ++j) {
        out.d2F[(uq * values.nb + static_cast<std::size_t>(i)) * values.nb +
                static_cast<std::size_t>(j)] =
            this->eval_hessian_coefficient(coef, i, j, u_uold, aux, var_blk);
      }
    }
  }
}

//////////////////////////////////////////////////////////////////////////////
// Coefficients evaluated at all the quadrature points of the local mesh
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Physical coordinates of the integration points of an element (dim per point), as
 * ElementTransformation::Transform.
 *
 * @return View valid until the next call
 */
template <class VARS>
std::span<const double> SlothNLFormIntegrator<VARS>::element_coordinates(
    mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir) {
  Tr.Transform(ir, this->cap_points_);  // dim x nip, column q = point q
  return std::span<const double>(this->cap_points_.GetData(),
                                 static_cast<std::size_t>(this->cap_points_.Height()) *
                                     static_cast<std::size_t>(ir.GetNPoints()));
}

/**
 * @brief Integration rule of the element (default: order 2 p + order of the transformation).
 *
 * Must be the rule of the assembly of the integrator: the coefficients prepared on the local mesh
 * are read during the assembly only for this rule.
 */
template <class VARS>
const mfem::IntegrationRule& SlothNLFormIntegrator<VARS>::integration_rule(
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr) const {
  return mfem::IntRules.Get(fe.GetGeomType(), 2 * fe.GetOrder() + Tr.OrderW());
}

/**
 * @brief Declares a coefficient to evaluate at all the quadrature points of the local mesh before
 * each assembly (see prepare_quadrature_points). Called once, in init().
 *
 * During the assembly, eval_coefficient_at_points returns the prepared values of the element for
 * the same arguments (coef, var_blk, aux_gf, values_at) and outputs included in those prepared.
 * Only the coefficients with an evaluation structure (generated from a JSON file) are prepared;
 * the others are evaluated element by element during the assembly, as without declaration.
 *
 * An integrator declaring all the coefficients it evaluates can skip the values at the points of
 * the element during the assembly when they are not needed (see values_prepared_on_mesh).
 *
 * @param coef Coefficient (must remain at the same address: member of the integrator)
 * @param var_blk Block of the variable of a coefficient of one variable (see eval_coefficient)
 * @param residual_outputs Outputs used by the residual (CoefValue, CoefFirstDerivative...)
 * @param jacobian_outputs Outputs used by the Jacobian
 * @param aux_gf Auxiliary fields (must remain at the same address: member of the integrator)
 * @param values_at Values of the variables (see eval_coefficient_at_points)
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::prepare_on_mesh(Coefficient& coef, const int var_blk,
                                                  const unsigned int residual_outputs,
                                                  const unsigned int jacobian_outputs,
                                                  const std::vector<mfem::ParGridFunction>& aux_gf,
                                                  const ValuesAt values_at) {
  // Constant coefficient, coefficient from a file or variational coefficient (evaluated by
  // variational_at_points): no values at the points needed
  if (coef.is_scalar() || coef.is_file() || coef.is_variational()) {
    return;
  }
  // No evaluation structure: evaluated with the values at the points of the element
  if (coef.batch_nb_variables() <= 0) {
    this->mesh_needs_element_values_ = true;
    return;
  }
  MeshCoefficient mesh_coefficient;
  mesh_coefficient.coef = &coef;
  mesh_coefficient.var_blk = var_blk;
  mesh_coefficient.residual_outputs = residual_outputs;
  mesh_coefficient.jacobian_outputs = jacobian_outputs;
  mesh_coefficient.aux_gf = &aux_gf;
  mesh_coefficient.values_at = values_at;
  this->mesh_coefficients_.push_back(std::move(mesh_coefficient));

  // One table of values per set of auxiliary fields and per kind of values
  const bool known = std::ranges::any_of(this->mesh_values_, [&](const MeshValues& v) {
    return v.aux_gf == &aux_gf && v.values_at == values_at;
  });
  if (!known) {
    MeshValues mesh_values;
    mesh_values.aux_gf = &aux_gf;
    mesh_values.values_at = values_at;
    this->mesh_values_.push_back(std::move(mesh_values));
  }
}

/**
 * @brief Evaluates the declared coefficients (see prepare_on_mesh) at all the quadrature points of
 * the local mesh. Called by SlothParBlockNonlinearForm before each assembly.
 *
 * {u, u_old} and the auxiliary fields are first computed at the points of the integration rule:
 *  - in the domain, by interpolation on the whole local mesh (values_by_interpolation:
 *    mfem::QuadratureInterpolator), when the mesh has one type of element; same values as during
 *    the assembly up to the rounding errors;
 *  - otherwise element by element as during the assembly (values_by_element:
 *    prepare_element_values, values_at_points), from the element dofs of x extracted as in
 *    mfem::BlockNonlinearForm.
 * Each coefficient is then evaluated at all the points in one call (eval_by_batch).
 *
 * An element whose blocks do not share the same finite element is not prepared (evaluated during
 * the assembly).
 *
 * Boundary integrator (bdr_marker not null): the boundary elements of the marked attributes are
 * prepared, as in mfem::BlockNonlinearForm::MultBlocked; {u, u_old} and the auxiliary fields are
 * evaluated point by point (values_at_ip), as during the assembly of the boundary integrators.
 *
 * @param fes Finite element spaces of the blocks
 * @param x Values at the local dofs of each block
 * @param assembly Residual or Jacobian: outputs to prepare
 * @param bdr_marker Boundary attributes of a boundary integrator, nullptr for a domain integrator
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::prepare_quadrature_points(
    const mfem::Array<mfem::FiniteElementSpace*>& fes, const mfem::BlockVector& x,
    const Assembly assembly, const mfem::Array<int>* bdr_marker) {
  Catch_Time_Section("SlothNLFormIntegrator::prepare_quadrature_points");
  const int nb = fes.Size();
  const bool boundary = bdr_marker != nullptr;
  // Element tables (prepare_element_values) of a previous assembly: never read again (values of
  // another iterate)
  this->ipv_ir_ = nullptr;

  // Outputs of a coefficient for this assembly: the values at the points (and the coordinates) are
  // computed only if used by a coefficient
  const auto outputs_of = [assembly](const MeshCoefficient& m) {
    return assembly == Assembly::Residual ? m.residual_outputs : m.jacobian_outputs;
  };
  const bool coordinates =
      std::ranges::any_of(this->mesh_coefficients_, [&outputs_of](const MeshCoefficient& m) {
        return outputs_of(m) != 0u && m.coef->uses_coordinates();
      });
  this->mesh_prepared_ = false;
  for (auto& m : this->mesh_coefficients_) {
    m.prepared_outputs = 0u;
  }
  for (auto& mesh_values : this->mesh_values_) {
    mesh_values.used = std::ranges::any_of(this->mesh_coefficients_, [&](const MeshCoefficient& m) {
      return outputs_of(m) != 0u && m.aux_gf == mesh_values.aux_gf &&
             m.values_at == mesh_values.values_at;
    });
    mesh_values.nb = static_cast<std::size_t>(nb);
    mesh_values.u_uold.SetSize(0);
    mesh_values.aux.SetSize(0);
  }
  if (std::ranges::none_of(this->mesh_values_, [](const MeshValues& v) { return v.used; })) {
    return;  // nothing to prepare for this assembly
  }

  // {u, u_old}, auxiliary fields (and coordinates) at all the points of the local mesh
  if (boundary || !this->values_by_interpolation(fes, x, coordinates)) {
    this->values_by_element(fes, x, bdr_marker, coordinates);
  }

  // Each coefficient at all the points of the local mesh, in one call (host or device)
  for (auto& m : this->mesh_coefficients_) {
    const unsigned int outputs = outputs_of(m);
    if (outputs == 0u) continue;  // not used by this assembly
    const auto it = std::ranges::find_if(this->mesh_values_, [&m](const MeshValues& v) {
      return v.aux_gf == m.aux_gf && v.values_at == m.values_at;
    });
    this->eval_on_mesh(m, outputs, *it);
  }
  this->mesh_prepared_ = true;
}

/**
 * @brief {u, u_old}, auxiliary fields (and coordinates) at the points of the local mesh, element by
 * element, as during the assembly: element tables (prepare_element_values) in the domain, point
 * by point on the boundary. See prepare_quadrature_points.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::values_by_element(
    const mfem::Array<mfem::FiniteElementSpace*>& fes, const mfem::BlockVector& x,
    const mfem::Array<int>* bdr_marker, const bool coordinates) {
  const int nb = fes.Size();
  const bool boundary = bdr_marker != nullptr;
  const mfem::Mesh& mesh = *fes[0]->GetMesh();
  const int ne = boundary ? fes[0]->GetNBE() : fes[0]->GetNE();

  this->mesh_rules_.assign(static_cast<std::size_t>(ne), nullptr);
  this->mesh_offsets_.assign(static_cast<std::size_t>(ne) + 1, 0);
  // Values appended element by element on the host, then copied in the tables
  std::vector<std::vector<double>> u_uold(this->mesh_values_.size());
  std::vector<std::vector<double>> aux(this->mesh_values_.size());
  std::vector<double> points_coordinates;
  this->mesh_elfun_.resize(static_cast<std::size_t>(nb));
  mfem::Array<const mfem::FiniteElement*> el(nb);
  mfem::Array<const mfem::Vector*> elfun(nb);
  mfem::DofTransformation doftrans;

  for (int e = 0; e < ne; ++e) {
    const auto ue = static_cast<std::size_t>(e);
    this->mesh_offsets_[ue + 1] = this->mesh_offsets_[ue];
    if (boundary && (*bdr_marker)[mesh.GetBdrAttribute(e) - 1] == 0) continue;
    for (int s = 0; s < nb; ++s) el[s] = boundary ? fes[s]->GetBE(e) : fes[s]->GetFE(e);
    if (!same_finite_elements(el)) continue;

    mfem::ElementTransformation& Tr =
        boundary ? *fes[0]->GetBdrElementTransformation(e) : *fes[0]->GetElementTransformation(e);
    const mfem::IntegrationRule& ir = this->integration_rule(*el[0], Tr);
    // Element dofs of each block, as in mfem::BlockNonlinearForm::MultBlocked
    for (int s = 0; s < nb; ++s) {
      mfem::Vector& elfun_s = this->mesh_elfun_[static_cast<std::size_t>(s)];
      if (boundary) {
        fes[s]->GetBdrElementVDofs(e, this->mesh_vdofs_, doftrans);
      } else {
        fes[s]->GetElementVDofs(e, this->mesh_vdofs_, doftrans);
      }
      x.GetBlock(s).GetSubVector(this->mesh_vdofs_, elfun_s);
      doftrans.InvTransformPrimal(elfun_s);
      elfun[s] = &elfun_s;
    }

    // {u, u_old} and auxiliary fields at the points, as during the assembly: element tables in
    // the domain, point by point on the boundary
    for (std::size_t k = 0; k < this->mesh_values_.size(); ++k) {
      const MeshValues& mesh_values = this->mesh_values_[k];
      if (!mesh_values.used) continue;
      if (boundary) {
        this->ipv_ir_ = nullptr;
      } else {
        this->prepare_element_values(el, Tr, elfun, *mesh_values.aux_gf, ir);
      }
      const ElementValues values =
          this->values_at_points(*el[0], Tr, ir, elfun, *mesh_values.aux_gf, mesh_values.values_at);
      u_uold[k].insert(u_uold[k].end(), values.u_uold.begin(), values.u_uold.end());
      aux[k].insert(aux[k].end(), values.aux.begin(), values.aux.end());
    }
    if (coordinates) {
      const std::span<const double> points = this->element_coordinates(Tr, ir);
      points_coordinates.insert(points_coordinates.end(), points.begin(), points.end());
    }
    this->mesh_rules_[ue] = &ir;
    this->mesh_offsets_[ue + 1] += static_cast<std::size_t>(ir.GetNPoints());
  }

  const auto copy = [](const std::vector<double>& from, mfem::Vector& to) {
    to.SetSize(static_cast<int>(from.size()));
    to.UseDevice(true);  // read where the loops run (host or device)
    std::ranges::copy(from, to.HostWrite());
  };
  for (std::size_t k = 0; k < this->mesh_values_.size(); ++k) {
    copy(u_uold[k], this->mesh_values_[k].u_uold);
    copy(aux[k], this->mesh_values_[k].aux);
  }
  copy(points_coordinates, this->mesh_coordinates_);
}

/**
 * @brief {u, u_old} and auxiliary fields at all the points of the local mesh (domain), by
 * interpolation of the local dofs: element restriction (local dofs element by element), then
 * mfem::QuadratureInterpolator, on the host or on the device. u_old is interpolated once (it does
 * not change during the life of the integrator). The coordinates of the points, if needed, are
 * the geometric factors of the mesh (mfem::Mesh::GetGeometricFactors). Same values as element by
 * element (see values_by_element) up to the rounding errors.
 *
 * Requires a mesh with one type of element, the same finite element for all the blocks, and
 * scalar spaces supported by mfem::QuadratureInterpolator: the same integration rule is then used
 * for all the elements.
 *
 * @return false if these conditions are not met (nothing is computed)
 */
template <class VARS>
bool SlothNLFormIntegrator<VARS>::values_by_interpolation(
    const mfem::Array<mfem::FiniteElementSpace*>& fes, const mfem::BlockVector& x,
    const bool coordinates) {
  const int nb = fes.Size();
  const auto unb = static_cast<std::size_t>(nb);
  mfem::Mesh* mesh = fes[0]->GetMesh();
  const int ne = fes[0]->GetNE();
  if (ne == 0 || mesh->GetNumGeometries(mesh->Dimension()) != 1 || this->u_old_.size() < unb) {
    return false;
  }
  const auto supported = [mesh](const mfem::FiniteElementSpace& space) {
    return space.GetMesh() == mesh && space.GetVDim() == 1 && !space.IsVariableOrder() &&
           mfem::QuadratureInterpolator::SupportsFESpace(space);
  };
  mfem::Array<const mfem::FiniteElement*> el(nb);
  for (int s = 0; s < nb; ++s) {
    if (!supported(*fes[s]) || !supported(*this->u_old_[static_cast<std::size_t>(s)].FESpace())) {
      return false;
    }
    el[s] = fes[s]->GetFE(0);
  }
  if (!same_finite_elements(el)) {
    return false;
  }
  for (const auto& mesh_values : this->mesh_values_) {
    if (!mesh_values.used) continue;
    for (const auto& gf : *mesh_values.aux_gf) {
      if (!supported(*gf.FESpace())) return false;
    }
  }

  // Same rule for all the elements (one type of element, same finite element)
  const mfem::IntegrationRule& ir =
      this->integration_rule(*el[0], *fes[0]->GetElementTransformation(0));
  const int nq = ir.GetNPoints();
  const std::size_t np = static_cast<std::size_t>(ne) * static_cast<std::size_t>(nq);

  // Local dofs -> dofs element by element -> values at the points (layout: element by element)
  const auto interpolate = [this, &ir](const mfem::FiniteElementSpace& space,
                                       const mfem::Vector& local, mfem::Vector& at_points) {
    const mfem::ElementDofOrdering ordering = mfem::UsesTensorBasis(space)
                                                  ? mfem::ElementDofOrdering::LEXICOGRAPHIC
                                                  : mfem::ElementDofOrdering::NATIVE;
    const mfem::Operator& restriction = *space.GetElementRestriction(ordering);
    this->mesh_e_vec_.SetSize(restriction.Height());
    this->mesh_e_vec_.UseDevice(true);
    restriction.Mult(local, this->mesh_e_vec_);
    at_points.SetSize(space.GetNE() * ir.GetNPoints());
    at_points.UseDevice(true);
    space.GetQuadratureInterpolator(ir)->Values(this->mesh_e_vec_, at_points);
  };

  this->mesh_q_u_.resize(unb);
  for (int s = 0; s < nb; ++s) {
    interpolate(*fes[s], x.GetBlock(s), this->mesh_q_u_[static_cast<std::size_t>(s)]);
  }
  if (this->mesh_q_uold_ir_ != &ir || this->mesh_q_uold_.size() != unb) {
    this->mesh_q_uold_.resize(unb);
    for (std::size_t b = 0; b < unb; ++b) {
      interpolate(*this->u_old_[b].FESpace(), this->u_old_[b], this->mesh_q_uold_[b]);
    }
    this->mesh_q_uold_ir_ = &ir;
  }

  // Tables of the coefficients, point by point (layout of ElementValues), where the loops run
  // (host or device)
  const int npts = static_cast<int>(np);
  const double dt = this->time_step_;
  for (auto& mesh_values : this->mesh_values_) {
    if (!mesh_values.used) continue;
    // Integrators of the time derivative: {u_old + dt k, u_old} (see values_at_end_of_step)
    const bool end_of_step = mesh_values.values_at == ValuesAt::EndOfStep;
    const int width = 2 * nb;
    mesh_values.u_uold.SetSize(npts * width);
    mesh_values.u_uold.UseDevice(true);
    double* u_uold = mesh_values.u_uold.Write();
    for (int b = 0; b < nb; ++b) {
      const double* u = this->mesh_q_u_[static_cast<std::size_t>(b)].Read();
      const double* u_old = this->mesh_q_uold_[static_cast<std::size_t>(b)].Read();
      QuadraturePointsKernels::fill_u_uold(npts, nb, b, end_of_step, dt, u, u_old, u_uold);
    }
    const std::vector<mfem::ParGridFunction>& aux_gf = *mesh_values.aux_gf;
    const int naux = static_cast<int>(aux_gf.size());
    mesh_values.aux.SetSize(npts * naux);
    mesh_values.aux.UseDevice(true);
    double* aux = mesh_values.aux.Write();
    this->mesh_q_aux_.resize(aux_gf.size());
    for (int k = 0; k < naux; ++k) {
      const auto uk = static_cast<std::size_t>(k);
      interpolate(*aux_gf[uk].FESpace(), aux_gf[uk], this->mesh_q_aux_[uk]);
      const double* aux_k = this->mesh_q_aux_[uk].Read();
      QuadraturePointsKernels::fill_component(npts, naux, k, aux_k, aux);
    }
  }

  this->mesh_rules_.assign(static_cast<std::size_t>(ne), &ir);
  this->mesh_offsets_.resize(static_cast<std::size_t>(ne) + 1);
  for (std::size_t e = 0; e <= static_cast<std::size_t>(ne); ++e) {
    this->mesh_offsets_[e] = e * static_cast<std::size_t>(nq);
  }
  this->mesh_coordinates_.SetSize(0);
  if (coordinates) {
    // Physical coordinates of the points: geometric factors of the mesh (computed once by MFEM for
    // a mesh and a rule; layout NQ x SDIM x NE), arranged point by point
    const int dim = mesh->SpaceDimension();
    const mfem::Vector& x_by_nodes =
        mesh->GetGeometricFactors(ir, mfem::GeometricFactors::COORDINATES)->X;
    x_by_nodes.UseDevice(true);
    const double* x = x_by_nodes.Read();
    this->mesh_coordinates_.SetSize(npts * dim);
    this->mesh_coordinates_.UseDevice(true);
    double* x_points = this->mesh_coordinates_.Write();
    QuadraturePointsKernels::coordinates_by_points(npts, nq, dim, x, x_points);
  }
  return true;
}

/**
 * @brief The values prepared by prepare_quadrature_points are no longer used: the coefficients
 * are evaluated element by element until the next preparation. Called by
 * SlothParBlockNonlinearForm at the end of each assembly.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::clear_quadrature_points() {
  this->mesh_prepared_ = false;
  this->ipv_ir_ = nullptr;  // element tables of this assembly: not read by the next one
  for (auto& m : this->mesh_coefficients_) {
    m.prepared_outputs = 0u;
  }
}

/**
 * @brief Values and physical gradients of the auxiliary fields at the integration points of an
 * element, with the layout of fields_at_points (Coefficients/FieldsAtPoints.hpp)
 *
 * From their element dofs if all of them share the finite element fe, point by point otherwise.
 *
 * @param fe Finite element of the element
 * @param Tr Transformation of the element
 * @param ir Integration rule
 * @param aux_gf Auxiliary fields
 * @param values Values at the points (resized to nip * naux)
 * @param gradients Gradients at the points (resized to nip * naux * dim), or nullptr if they are
 *        not needed
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::auxiliary_fields_at_points(
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    const std::vector<mfem::ParGridFunction>& aux_gf, mfem::Vector& values,
    mfem::Vector* gradients) {
  const int elem = Tr.ElementNo;
  const std::size_t naux = aux_gf.size();
  this->afp_dofs_.resize(naux);
  bool aux_dofs = true;
  for (std::size_t k = 0; k < naux && aux_dofs; ++k) {
    const mfem::FiniteElementSpace* fes = aux_gf[k].FESpace();
    aux_dofs = elem < fes->GetNE() && this->same_finite_element(*fes->GetFE(elem), fe);
    if (aux_dofs) aux_gf[k].GetElementDofValues(elem, this->afp_dofs_[k]);
  }
  if (aux_dofs) {
    fields_at_points(fe, Tr, ir, this->afp_dofs_, values, gradients);
    return;
  }
  const int nip = ir.GetNPoints();
  const int sdim = Tr.GetSpaceDim();
  const auto unip = static_cast<std::size_t>(nip);
  const auto usdim = static_cast<std::size_t>(sdim);
  values.SetSize(static_cast<int>(unip * naux));
  if (gradients != nullptr) gradients->SetSize(static_cast<int>(unip * naux * usdim));
  double* v = values.HostWrite();
  double* g = gradients != nullptr ? gradients->HostWrite() : nullptr;
  this->afp_grad_.SetSize(sdim);
  for (int q = 0; q < nip; ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    this->set_int_point(Tr, ip);
    const auto uq = static_cast<std::size_t>(q);
    for (std::size_t k = 0; k < naux; ++k) {
      v[uq * naux + k] = aux_gf[k].GetValue(Tr, ip);
      if (g == nullptr) continue;
      aux_gf[k].GetGradient(Tr, this->afp_grad_);
      for (std::size_t c = 0; c < usdim; ++c) {
        g[(uq * naux + k) * usdim + c] = this->afp_grad_(static_cast<int>(c));
      }
    }
  }
}

/**
 * @brief True if the declared coefficients (see prepare_on_mesh) are prepared for this element and
 * this rule, and none of them needs the values at the points of the element: an integrator
 * declaring all the coefficients it evaluates then does not compute these values
 * (prepare_element_values) during the assembly.
 */
template <class VARS>
bool SlothNLFormIntegrator<VARS>::values_prepared_on_mesh(const int elem,
                                                          const mfem::IntegrationRule& ir) const {
  const auto ue = static_cast<std::size_t>(elem);
  return this->mesh_prepared_ && !this->mesh_needs_element_values_ && elem >= 0 &&
         ue < this->mesh_rules_.size() && this->mesh_rules_[ue] == &ir;
}

/**
 * @brief {u, u_old} and auxiliary fields at the integration points of an element, read in the
 * values prepared at all the points of the local mesh (see prepare_quadrature_points): same values
 * as values_at_ip, up to the rounding errors when they are interpolated on the whole mesh.
 *
 * Prepared when a coefficient is declared with these auxiliary fields and this kind of values
 * (see prepare_on_mesh).
 *
 * @return Views on the values of the element, valid until the next preparation; std::nullopt if
 * the values are not prepared for this element and this rule
 */
template <class VARS>
std::optional<typename SlothNLFormIntegrator<VARS>::ElementValues>
SlothNLFormIntegrator<VARS>::prepared_values(const int elem, const mfem::IntegrationRule& ir,
                                             const std::vector<mfem::ParGridFunction>& aux_gf,
                                             const ValuesAt values_at) const {
  const auto ue = static_cast<std::size_t>(elem);
  if (!this->mesh_prepared_ || elem < 0 || ue >= this->mesh_rules_.size() ||
      this->mesh_rules_[ue] != &ir) {
    return std::nullopt;
  }
  const auto it = std::ranges::find_if(this->mesh_values_, [&](const MeshValues& v) {
    return v.aux_gf == &aux_gf && v.values_at == values_at;
  });
  if (it == this->mesh_values_.end() || !it->used) {
    return std::nullopt;
  }
  ElementValues values;
  values.nb = it->nb;
  values.naux = aux_gf.size();
  const std::size_t first = this->mesh_offsets_[ue];
  const auto np = static_cast<std::size_t>(ir.GetNPoints());
  // Read on the host (copied from the device once per preparation, if needed)
  values.u_uold =
      std::span<const double>(it->u_uold.HostRead() + first * 2 * values.nb, np * 2 * values.nb);
  values.aux = std::span<const double>(
      values.naux > 0 ? it->aux.HostRead() + first * values.naux : nullptr, np * values.naux);
  return values;
}

/**
 * @brief Values of a coefficient at the integration points of an element, read in the values
 * prepared at all the points of the local mesh (see prepare_quadrature_points).
 *
 * @return false if the coefficient is not prepared for these arguments, these outputs, this
 * element and this rule (out is not modified)
 */
template <class VARS>
bool SlothNLFormIntegrator<VARS>::read_prepared_coefficient(
    const Coefficient& coef, const int var_blk, const unsigned int outputs,
    const std::vector<mfem::ParGridFunction>& aux_gf, const ValuesAt values_at, const int elem,
    const mfem::IntegrationRule& ir, CoefficientAtPoints& out) const {
  const auto ue = static_cast<std::size_t>(elem);
  if (!this->mesh_prepared_ || elem < 0 || ue >= this->mesh_rules_.size() ||
      this->mesh_rules_[ue] != &ir) {
    return false;
  }
  const auto it = std::ranges::find_if(this->mesh_coefficients_, [&](const MeshCoefficient& m) {
    return m.coef == &coef && m.var_blk == var_blk && m.aux_gf == &aux_gf &&
           m.values_at == values_at && (m.prepared_outputs & outputs) == outputs &&
           m.prepared_outputs != 0u;
  });
  if (it == this->mesh_coefficients_.end()) {
    return false;
  }

  // Points of the element: [first, first + np) in the tables of the local mesh, read on the host
  // (copied from the device once per preparation, if needed)
  const MeshCoefficient& prepared = *it;
  const std::size_t first = this->mesh_offsets_[ue];
  const auto np = static_cast<std::size_t>(ir.GetNPoints());
  const auto nb = static_cast<std::size_t>(prepared.nb);
  const auto copy = [](const mfem::Vector& from, const std::size_t begin, const std::size_t size,
                       std::vector<double>& to) {
    const double* b = from.HostRead() + begin;
    to.assign(b, b + size);
  };
  out.nb = prepared.nb;
  out.is_explicit = prepared.is_explicit;
  out.by_batch = true;
  if ((outputs & CoefValue) != 0u) {
    copy(prepared.F, first, np, out.F);
  } else {
    out.F.clear();
  }
  if ((outputs & CoefFirstDerivative) != 0u) {
    copy(prepared.dF, first * nb, np * nb, out.dF);
  } else {
    out.dF.clear();
  }
  if ((outputs & CoefSecondDerivative) != 0u) {
    copy(prepared.d2F, first * nb * nb, np * nb * nb, out.d2F);
  } else {
    out.d2F.clear();
  }
  return true;
}

/**
 * @brief Evaluates a declared coefficient at all the points of the local mesh (see
 * prepare_quadrature_points), with the same rules as eval_by_batch, where the loops run (host or
 * device): selection of the values given to the coefficient (scheme, block of a coefficient of one
 * variable), one call of its evaluation structure (FunctionCoefficient::eval_batch), derivatives
 * stored with respect to the blocks.
 *
 * @param m Declared coefficient (outputs stored in m)
 * @param outputs Requested outputs: CoefValue, CoefFirstDerivative, CoefSecondDerivative (with |)
 * @param values {u, u_old} and auxiliary fields at the points
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::eval_on_mesh(MeshCoefficient& m, const unsigned int outputs,
                                               const MeshValues& values) {
  const Coefficient& coef = *m.coef;
  const int nb = static_cast<int>(values.nb);
  const int npts = this->mesh_offsets_.empty() ? 0 : static_cast<int>(this->mesh_offsets_.back());
  const bool want_value = (outputs & CoefValue) != 0u;
  const bool want_first_derivative = (outputs & CoefFirstDerivative) != 0u;
  // Second derivatives of an explicit coefficient: zero, not computed
  const bool want_second_derivative = (outputs & CoefSecondDerivative) != 0u;

  const bool single = coef.is_single_variable();
  const int var_blk = m.var_blk;
  MFEM_VERIFY(!single || (var_blk >= 0 && var_blk < nb),
              "Error in " + this->integrator_name_ +
                  ": coefficient of one variable evaluated for block " + std::to_string(var_blk) +
                  ", which does not exist.");
  // n values per point; derivatives with respect to the nc first variables of the coefficient
  const int n = single ? 1 : nb;
  const int nc = coef.batch_nb_variables();
  MFEM_VERIFY(nc <= n, "Error in " + this->integrator_name_ + ": coefficient of " +
                           std::to_string(nc) + " variables evaluated with " + std::to_string(n) +
                           " values.");
  const bool semi = coef.is_semi_implicit();
  const bool previous = coef.is_explicit();
  m.nb = nb;
  m.is_explicit = previous;

  // Values given to the coefficient, selected from {u, u_old}
  values.u_uold.UseDevice(true);
  const double* u_uold = values.u_uold.Read();
  m.values.SetSize(npts * n);
  m.values.UseDevice(true);
  double* v = m.values.Write();
  m.explicit_values.SetSize(semi ? npts * n : 0);
  m.explicit_values.UseDevice(true);
  double* v_explicit = semi ? m.explicit_values.Write() : nullptr;
  QuadraturePointsKernels::select_values(npts, nb, n, single, var_blk, previous, semi, u_uold, v,
                                         v_explicit);

  const bool batch_second_derivative = want_second_derivative && !previous;
  m.F.SetSize(want_value ? npts : 0);
  m.gradient.SetSize(want_first_derivative ? npts * nc : 0);
  m.hessian.SetSize(batch_second_derivative ? npts * nc * nc : 0);
  const mfem::Vector none;
  MFEM_VERIFY(
      coef.eval_batch(npts, m.values, m.explicit_values, values.aux,
                      coef.uses_coordinates() ? this->mesh_coordinates_ : none,
                      want_value ? &m.F : nullptr, want_first_derivative ? &m.gradient : nullptr,
                      batch_second_derivative ? &m.hessian : nullptr),
      "Error in " + this->integrator_name_ + ": evaluation of a coefficient on the mesh.");

  // Derivatives with respect to the blocks (zero for the blocks the coefficient does not depend on)
  m.dF.SetSize(want_first_derivative ? npts * nb : 0);
  m.d2F.SetSize(want_second_derivative ? npts * nb * nb : 0);
  m.dF.UseDevice(true);
  m.d2F.UseDevice(true);
  if (want_first_derivative) {
    m.dF = 0.;
    const double* gradient = m.gradient.Read();
    double* dF = m.dF.ReadWrite();
    QuadraturePointsKernels::scatter_first_derivatives(npts, nb, nc, single, var_blk, gradient, dF);
  }
  if (want_second_derivative) {
    m.d2F = 0.;
    if (batch_second_derivative) {
      const double* hessian = m.hessian.Read();
      double* d2F = m.d2F.ReadWrite();
      QuadraturePointsKernels::scatter_second_derivatives(npts, nb, nc, single, var_blk, hessian,
                                                          d2F);
    }
  }
  m.prepared_outputs = outputs;
}

/**
 * @brief Coefficients of the energies of the system: FreeEnergy and, if given, GradientEnergy of
 * block 0. Must be called before system_energies.
 *
 * @return false if there is no FreeEnergy coefficient
 */
template <class VARS>
bool SlothNLFormIntegrator<VARS>::prepare_system_energies() {
  this->system_free_energy_.reset();
  this->system_gradient_energy_.reset();
  if (this->coefficients_.empty()) return false;
  this->system_free_energy_ = this->get_coefficient(0, GlossaryType::FreeEnergy, 0);
  this->system_gradient_energy_ = this->get_coefficient(0, GlossaryType::GradientEnergy, 0);
  if (!this->system_free_energy_.has_value()) return false;
  MFEM_VERIFY(
      !(this->system_free_energy_->is_variational() && this->system_gradient_energy_.has_value()),
      "Error: a variational FreeEnergy coefficient already contains the gradient terms: a "
      "GradientEnergy coefficient must not be given.");
  return true;
}

/**
 * @brief True if the energies of the system have an interface part: variational FreeEnergy, or
 * GradientEnergy given
 */
template <class VARS>
bool SlothNLFormIntegrator<VARS>::has_interface_energy() const {
  return this->system_gradient_energy_.has_value() ||
         (this->system_free_energy_.has_value() && this->system_free_energy_->is_variational());
}

/**
 * @brief Energies of the system on an element, from the coefficients of block 0 (see
 * prepare_system_energies), with the current values of the variables (elfun) and of the
 * auxiliary fields:
 *
 * - FreeEnergy f(u) and GradientEnergy g(grad u):
 *     density = int (f + g),        interface = 2 int g
 * - variational FreeEnergy f(u, grad u):
 *     density = int f(u, grad u),   interface = 2 int (f(u, grad u) - f(u, 0))
 *
 * Explicit and semi-implicit coefficients are evaluated with the current values (explicit
 * variables equal to the variables). Integration rule of order 2 p + 3.
 */
template <class VARS>
typename SlothNLFormIntegrator<VARS>::SystemEnergies SlothNLFormIntegrator<VARS>::system_energies(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun) {
  MFEM_VERIFY(this->system_free_energy_.has_value(),
              "Error: energies of the system without FreeEnergy coefficient (see "
              "prepare_system_energies).");
  MFEM_VERIFY(same_finite_elements(el),
              "Error: energies of the system: the variables must share the same finite element.");
  const mfem::FiniteElement& fe = *el[0];
  const mfem::IntegrationRule& ir = mfem::IntRules.Get(fe.GetGeomType(), 2 * fe.GetOrder() + 3);
  // Tables of prepare_element_values: values of the assembly, not valid here
  this->ipv_ir_ = nullptr;
  this->ipv_element_ = -1;

  // Variables of a variational free energy: the first blocks (Cahn-Hilliard: the concentrations)
  auto nb = static_cast<std::size_t>(elfun.Size());
  if (this->system_free_energy_->is_variational()) {
    const int nb_variables = this->system_free_energy_->variational_nb_variables();
    MFEM_VERIFY(nb_variables >= 1 && nb_variables <= elfun.Size(),
                "Error: energies of the system: variational FreeEnergy of " +
                    std::to_string(nb_variables) + " variables for " +
                    std::to_string(elfun.Size()) + " blocks.");
    nb = static_cast<std::size_t>(nb_variables);
  }
  this->se_dofs_.resize(nb);
  for (std::size_t b = 0; b < nb; ++b) this->se_dofs_[b] = *elfun[static_cast<int>(b)];

  SystemEnergies energies;
  if (this->system_free_energy_->is_variational()) {
    this->variational_system_energies(fe, Tr, ir, energies.density, energies.interface);
  } else {
    this->classic_system_energies(fe, Tr, ir, elfun, energies.density, energies.interface);
  }
  return energies;
}

/**
 * @brief Energies of the system with a FreeEnergy f(u) and, if given, a GradientEnergy g(grad u)
 * (see system_energies)
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::classic_system_energies(
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    const mfem::Array<const mfem::Vector*>& elfun, double& density, double& interface) {
  this->eval_coefficient_at_points(*this->system_free_energy_, 0, CoefValue, fe, Tr, ir, elfun,
                                   this->aux_gf_, this->se_free_energy_, ValuesAt::Current);

  const bool with_gradient = this->system_gradient_energy_.has_value();
  const int dim = Tr.GetSpaceDim();
  const auto ud = static_cast<std::size_t>(dim);
  const std::size_t nb = this->se_dofs_.size();
  const std::size_t naux = this->aux_gf_.size();
  if (with_gradient) {
    fields_at_points(fe, Tr, ir, this->se_dofs_, this->se_values_, &this->se_gradients_);
    this->auxiliary_fields_at_points(fe, Tr, ir, this->aux_gf_, this->se_aux_values_,
                                     &this->se_aux_gradients_);
  }
  const double* grad = with_gradient ? this->se_gradients_.HostRead() : nullptr;
  const double* aux_grad = with_gradient && naux > 0 ? this->se_aux_gradients_.HostRead() : nullptr;

  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    const double w = ip.weight * Tr.Weight();
    double g = 0.;
    if (with_gradient) {
      const auto uq = static_cast<std::size_t>(q);
      const std::span<const double> grad_q(grad + uq * nb * ud, nb * ud);
      const std::span<const double> aux_grad_q(
          aux_grad != nullptr ? aux_grad + uq * naux * ud : nullptr, naux * ud);
      g = this->system_gradient_energy_->compute(grad_q, aux_grad_q, dim);
    }
    density += (this->se_free_energy_.value(q) + g) * w;
    interface += 2. * g * w;
  }
}

/**
 * @brief Energies of the system with a variational FreeEnergy f(u, grad u) (see
 * system_energies). f(u, 0) gathers the terms which do not depend on the gradients: the
 * interface energy is twice the energy of the gradient terms, as with a GradientEnergy
 * coefficient.
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::variational_system_energies(const mfem::FiniteElement& fe,
                                                              mfem::ElementTransformation& Tr,
                                                              const mfem::IntegrationRule& ir,
                                                              double& density, double& interface) {
  const Coefficient& coef = *this->system_free_energy_;
  const int sdim = Tr.GetSpaceDim();
  MFEM_VERIFY(coef.variational_dimension() == sdim,
              "Error: dimension of the variational FreeEnergy coefficient (" +
                  std::to_string(coef.variational_dimension()) +
                  ") different from the dimension of the mesh (" + std::to_string(sdim) + ").");
  const bool semi = coef.is_semi_implicit();
  const bool with_aux_gradients = coef.uses_auxiliary_gradients();
  const bool with_exp_gradients = semi && coef.uses_explicit_gradients();
  const int nip = ir.GetNPoints();

  fields_at_points(fe, Tr, ir, this->se_dofs_, this->se_values_, &this->se_gradients_);
  this->auxiliary_fields_at_points(fe, Tr, ir, this->aux_gf_, this->se_aux_values_,
                                   with_aux_gradients ? &this->se_aux_gradients_ : nullptr);
  if (!with_aux_gradients) this->se_aux_gradients_.SetSize(0);
  if (coef.uses_coordinates()) {
    Tr.Transform(ir, this->se_points_);  // sdim x nip, column q = point q
    this->se_coordinates_.SetSize(this->se_points_.Height() * nip);
    std::copy(this->se_points_.GetData(), this->se_points_.GetData() + this->se_coordinates_.Size(),
              this->se_coordinates_.HostWrite());
  } else {
    this->se_coordinates_.SetSize(0);
  }

  // f(u, grad u), then f(u, 0): gradients set to zero
  const mfem::Vector none;
  this->se_F_.SetSize(nip);
  this->se_F0_.SetSize(nip);
  VariationalBatch outputs;
  outputs.F = &this->se_F_;
  MFEM_VERIFY(coef.eval_variational_batch(nip, this->se_values_, semi ? this->se_values_ : none,
                                          this->se_aux_values_, this->se_gradients_,
                                          with_exp_gradients ? this->se_gradients_ : none,
                                          this->se_aux_gradients_, this->se_coordinates_, outputs),
              "Error: evaluation of the variational FreeEnergy coefficient.");
  this->se_zero_gradients_.SetSize(this->se_gradients_.Size());
  this->se_zero_gradients_ = 0.0;
  this->se_zero_aux_gradients_.SetSize(this->se_aux_gradients_.Size());
  this->se_zero_aux_gradients_ = 0.0;
  outputs.F = &this->se_F0_;
  MFEM_VERIFY(coef.eval_variational_batch(
                  nip, this->se_values_, semi ? this->se_values_ : none, this->se_aux_values_,
                  this->se_zero_gradients_, with_exp_gradients ? this->se_zero_gradients_ : none,
                  this->se_zero_aux_gradients_, this->se_coordinates_, outputs),
              "Error: evaluation of the variational FreeEnergy coefficient.");

  const double* f = this->se_F_.HostRead();
  const double* f0 = this->se_F0_.HostRead();
  for (int q = 0; q < nip; ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    const double w = ip.weight * Tr.Weight();
    density += f[q] * w;
    interface += 2. * (f[q] - f0[q]) * w;
  }
}

/**
 * @brief Derivatives of a variational free energy f at all the integration points of an element,
 * by batch (eval_variational_batch). The variables of f are the first nb_variables blocks:
 * first derivatives with respect to the variables and to the components of their gradients and,
 * for the Jacobian of an energy which is not explicit, second derivatives. Isotropic energy
 * (isotropic true): kappa_b in place of the derivatives with respect to the gradients
 * (kappa_b grad u_b and kappa_b I).
 *
 * Values given to the energy: values and gradients of u (implicit energy) or of u_old (explicit
 * energy); for a semi-implicit energy, variables u and explicit variables u_old. Auxiliary
 * variables: values and gradients of the auxiliary fields.
 *
 * @param f Variational free energy
 * @param nb_variables Number of variables of f (first blocks)
 * @param isotropic Isotropic energy: kappa_b computed in place of the derivatives with respect
 *        to the gradients
 * @param fe Finite element of the blocks
 * @param Tr Transformation of the element
 * @param ir Integration rule
 * @param elfun Values of the dofs of each block
 * @param aux_gf Auxiliary fields
 * @param jacobian Second derivatives required by the Jacobian
 * @param v Derivatives at the points
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::variational_at_points(
    const Coefficient& f, const int nb_variables, const bool isotropic,
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    const mfem::Array<const mfem::Vector*>& elfun, const std::vector<mfem::ParGridFunction>& aux_gf,
    const bool jacobian, VariationalAtPoints& v) {
  const int nb = nb_variables;
  const int nip = ir.GetNPoints();
  const int sdim = Tr.GetSpaceDim();
  MFEM_VERIFY(f.variational_nb_variables() == nb,
              "Error in " + this->integrator_name_ + ": free energy of " +
                  std::to_string(f.variational_nb_variables()) + " variables for " +
                  std::to_string(nb) + " blocks: the variables of the free energy are the blocks.");
  this->variational_inputs(f, nb, "free energy", fe, Tr, ir, elfun, aux_gf, ValuesAt::Unknowns, v);
  const bool explicit_energy = f.is_explicit();
  v.isotropic = isotropic;

  // Derivatives of the free energy (second ones: no contribution of an explicit energy)
  const int nd = nb * sdim;
  v.with_second_derivatives = jacobian && !explicit_energy;
  v.df_dvar.SetSize(nip * nb);
  VariationalBatch outputs;
  outputs.df_dvar = &v.df_dvar;
  if (isotropic) {
    v.kappa.SetSize(nip * nb);
    outputs.d2f_dgrad2_isotropic = &v.kappa;
  } else {
    v.df_dgrad.SetSize(nip * nd);
    outputs.df_dgrad = &v.df_dgrad;
  }
  if (v.with_second_derivatives) {
    v.d2f_dvar2.SetSize(nip * nb * nb);
    outputs.d2f_dvar2 = &v.d2f_dvar2;
    if (!isotropic) {
      v.d2f_dvar_dgrad.SetSize(nip * nb * nd);
      v.d2f_dgrad2.SetSize(nip * nd * nd);
      outputs.d2f_dvar_dgrad = &v.d2f_dvar_dgrad;
      outputs.d2f_dgrad2 = &v.d2f_dgrad2;
    }
  }
  MFEM_VERIFY(
      f.eval_variational_batch(nip, v.values, v.explicit_values, v.auxiliary_values, v.gradients,
                               v.explicit_gradients, v.auxiliary_gradients, v.coordinates, outputs),
      "Error in " + this->integrator_name_ + ": evaluation of the free energy.");
}

/**
 * @brief Inputs of a variational function f(u, grad u) of the first nb blocks at all the
 * integration points of an element (see variational_at_points): values and gradients of u
 * (implicit f) or of u_old (explicit f), explicit variables u_old of a semi-implicit f, auxiliary
 * fields with their gradients and coordinates of the points. For the integrators of the time
 * derivative (ValuesAt::EndOfStep), whose unknown is k, u = u_old + dt k.
 *
 * @param f Variational function
 * @param nb Number of variables of f (first blocks)
 * @param what Name of f in the error messages
 * @param fe Finite element of the blocks
 * @param Tr Transformation of the element
 * @param ir Integration rule
 * @param elfun Values of the dofs of each block (u, or k at the end of the step)
 * @param aux_gf Auxiliary fields
 * @param values_at Values of the variables: unknowns or end of the step
 * @param v Inputs at the points
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::variational_inputs(
    const Coefficient& f, const int nb, const std::string& what, const mfem::FiniteElement& fe,
    mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    const mfem::Array<const mfem::Vector*>& elfun, const std::vector<mfem::ParGridFunction>& aux_gf,
    const ValuesAt values_at, VariationalAtPoints& v) {
  const auto unb = static_cast<std::size_t>(nb);
  const int nip = ir.GetNPoints();
  const int sdim = Tr.GetSpaceDim();
  const int elem = Tr.ElementNo;
  MFEM_VERIFY(values_at != ValuesAt::Current,
              "Error in " + this->integrator_name_ + ": the " + what +
                  " is evaluated with the unknowns or at the end of the step.");
  MFEM_VERIFY(f.variational_dimension() == sdim,
              "Error in " + this->integrator_name_ + ": dimension of the " + what + " (" +
                  std::to_string(f.variational_dimension()) +
                  ") different from the dimension of the mesh (" + std::to_string(sdim) + ").");
  MFEM_VERIFY(nb <= elfun.Size(), "Error in " + this->integrator_name_ +
                                      ": more variables of the " + what + " than blocks.");
  const bool explicit_f = f.is_explicit();
  const bool semi_implicit = f.is_semi_implicit();
  const bool explicit_gradients = semi_implicit && f.uses_explicit_gradients();
  const bool auxiliary_gradients = f.uses_auxiliary_gradients();
  const bool end_of_step = values_at == ValuesAt::EndOfStep;
  v.nb = nb;
  v.dim = sdim;

  // Element dofs of u_old if needed, and of u (u_old + dt k at the end of the step)
  if (explicit_f || semi_implicit || end_of_step) {
    v.dofs_u_old.resize(unb);
    for (std::size_t b = 0; b < unb; ++b) {
      const mfem::FiniteElementSpace* fes = this->u_old_[b].FESpace();
      MFEM_VERIFY(elem < fes->GetNE() && this->same_finite_element(*fes->GetFE(elem), fe),
                  "Error in " + this->integrator_name_ +
                      ": the previous values of the blocks must be on the finite element space of "
                      "the blocks.");
      this->u_old_[b].GetElementDofValues(elem, v.dofs_u_old[b]);
    }
  }
  v.dofs_u.resize(unb);
  for (std::size_t b = 0; b < unb; ++b) {
    v.dofs_u[b] = *elfun[static_cast<int>(b)];
    if (end_of_step) {
      v.dofs_u[b] *= this->time_step_;
      v.dofs_u[b] += v.dofs_u_old[b];
    }
  }

  // Variables (u or u_old) and explicit variables (u_old) with their gradients
  fields_at_points(fe, Tr, ir, explicit_f ? v.dofs_u_old : v.dofs_u, v.values, &v.gradients);
  if (semi_implicit) {
    fields_at_points(fe, Tr, ir, v.dofs_u_old, v.explicit_values,
                     explicit_gradients ? &v.explicit_gradients : nullptr);
  } else {
    v.explicit_values.SetSize(0);
  }
  if (!explicit_gradients) v.explicit_gradients.SetSize(0);

  // Auxiliary variables with their gradients
  this->auxiliary_fields_at_points(fe, Tr, ir, aux_gf, v.auxiliary_values,
                                   auxiliary_gradients ? &v.auxiliary_gradients : nullptr);
  if (!auxiliary_gradients) v.auxiliary_gradients.SetSize(0);

  // Physical coordinates of the points
  if (f.uses_coordinates()) {
    Tr.Transform(ir, v.points);  // sdim x nip, column q = point q
    v.coordinates.SetSize(v.points.Height() * nip);
    std::copy(v.points.GetData(), v.points.GetData() + v.coordinates.Size(),
              v.coordinates.HostWrite());
  } else {
    v.coordinates.SetSize(0);
  }
}

/**
 * @brief Variational coefficient F(u, grad u) of the first blocks at all the integration points
 * of an element, by batch (eval_variational_batch): value and, if derivatives is true and F is
 * not explicit, first derivatives with respect to the variables and to the components of their
 * gradients (v.F, v.df_dvar, v.df_dgrad; empty derivatives otherwise). Inputs: see
 * variational_inputs.
 *
 * @param f Variational coefficient
 * @param fe Finite element of the blocks
 * @param Tr Transformation of the element
 * @param ir Integration rule
 * @param elfun Values of the dofs of each block
 * @param aux_gf Auxiliary fields
 * @param values_at Values of the variables: unknowns or end of the step
 * @param derivatives First derivatives required (Jacobian)
 * @param v Value and derivatives at the points
 */
template <class VARS>
void SlothNLFormIntegrator<VARS>::variational_coefficient_at_points(
    const Coefficient& f, const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir, const mfem::Array<const mfem::Vector*>& elfun,
    const std::vector<mfem::ParGridFunction>& aux_gf, const ValuesAt values_at,
    const bool derivatives, VariationalAtPoints& v) {
  const int nb = f.variational_nb_variables();
  MFEM_VERIFY(nb >= 1, "Error in " + this->integrator_name_ +
                           ": a variational coefficient has at least one variable.");
  this->variational_inputs(f, nb, "variational coefficient", fe, Tr, ir, elfun, aux_gf, values_at,
                           v);
  const int nip = ir.GetNPoints();
  v.isotropic = false;
  v.with_second_derivatives = false;
  VariationalBatch outputs;
  v.F.SetSize(nip);
  outputs.F = &v.F;
  if (derivatives && !f.is_explicit()) {
    v.df_dvar.SetSize(nip * nb);
    v.df_dgrad.SetSize(nip * nb * v.dim);
    outputs.df_dvar = &v.df_dvar;
    outputs.df_dgrad = &v.df_dgrad;
  } else {
    v.df_dvar.SetSize(0);
    v.df_dgrad.SetSize(0);
  }
  MFEM_VERIFY(
      f.eval_variational_batch(nip, v.values, v.explicit_values, v.auxiliary_values, v.gradients,
                               v.explicit_gradients, v.auxiliary_gradients, v.coordinates, outputs),
      "Error in " + this->integrator_name_ + ": evaluation of the variational coefficient.");
}

