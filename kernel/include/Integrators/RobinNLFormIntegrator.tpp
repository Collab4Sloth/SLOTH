/**
 * @file RobinNLFormIntegrator.tpp
 * @author Marine Harel (marine.harel@cea.fr)
 * @brief Robin integrator
 * @version 0.1
 * @date 2026-02-23
 *
 * @copyright CEA (C) 2026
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
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "Coefficients/AxiCylindricalCoefficient.hpp"
#include "Integrators/RobinNLFormIntegrator.hpp"
#include "Integrators/SlothGridFunction.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Options/Options.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////

/**
 * @brief Retrieve and store the coefficients required by the integrator
 *        or raises an error if a coefficient is missing.
 *
 * This method collects coefficients of type RobinA and RobinB and stores them:
 * - 'robin_a' stores the a-coefficient for the Robin boundary condition,
 * - 'robin_b' stores the b-coefficient for the Robin boundary condition.
 *
 * Only coefficients with ID 0 are considered for each block.
 *
 * @remark This method can be overridden in derived classes to provide
 *         custom behavior for retrieving coefficients.
 *
 * @tparam VARS Template parameter defining the variabls used in the integrator.
 *
 */
template <class VARS>
void RobinNLFormIntegrator<VARS>::get_coefficients() {
  auto robin_a_opt = this->get_coefficient(blk_, GlossaryType::RobinA, 0, this->bdr_id_);
  auto robin_b_opt = this->get_coefficient(blk_, GlossaryType::RobinB, 0, this->bdr_id_);

  if (robin_a_opt.has_value() && robin_b_opt.has_value()) {
    this->robin_a = *robin_a_opt;
    this->robin_b = *robin_b_opt;
  } else {
    std::string msg =
        "RobinNLFormIntegrator<VARS>::get_coefficients(): "
        "At least one Robin coefficient not found for boundary " +
        std::to_string(this->bdr_id_);
    mfem::mfem_error(msg.c_str());
  }
}

/**
 * @brief Construct a new RobinNLFormIntegrator object.
 *
 * This constructor initializes the nonlinear form integrator. It forwards the provided previous
 * solution fields, simulation parameters, auxiliary variables, and coefficients to the base SLOTH
 * nonlinear form integrator.
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 *
 * @param u_old        Vector of previous-time-step solution fields.
 * @param params       Paramters that can be used with the integrator.
 * @param auxvars      Auxiliary variables required by the inetgrator.
 * @param coefficients List of coefficients defining material properties.
 * @param block        Block to which apply Robin condition
 * @param bdr_id       Boundary id
 *
 */
template <class VARS>
RobinNLFormIntegrator<VARS>::RobinNLFormIntegrator(
    Geometry geometry, const double time_step, const std::vector<mfem::ParGridFunction>& u_old,
    const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
    std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients,
    const unsigned int block, const unsigned int bdr_id)
    : SlothNLFormIntegrator<VARS>(geometry, time_step, u_old, aux_old, params, auxvars,
                                  coefficients),
      blk_(block),
      bdr_id_(bdr_id),
      robin_a(Coefficient(Glossary::Default, 0.0)),
      robin_b(Coefficient(Glossary::Default, 0.0)) {
  this->integrator_name_ = "Robin";
}

/**
 * @brief Initialize the integrator.
 *
 * This method retrieves and stores the coefficients, or raises an error if they were not provided,
 * and declares a and b evaluated at all the quadrature points of the boundary.
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 */
template <class VARS>
void RobinNLFormIntegrator<VARS>::init() {
  this->get_coefficients();
  for (std::size_t i = 0; i < this->aux_infos_.size(); ++i) {
    this->vaux_gf_.emplace_back(std::move(this->aux_gf_[i]));
  }

  // a and b evaluated at all the quadrature points of the boundary before each assembly, with the
  // outputs of the residual and of the Jacobian
  const unsigned int value = SlothNLBase::CoefValue;
  const unsigned int first = SlothNLBase::CoefFirstDerivative;
  const int blk = static_cast<int>(this->blk_);
  this->prepare_on_mesh(this->robin_a, blk, value, value | first, this->vaux_gf_);
  this->prepare_on_mesh(this->robin_b, blk, value, first, this->vaux_gf_);
}

/**
 * @brief Assemble the element-level residual vector for the nonlinear problem.
 *
 * This method computes the residual vector  by element
 *
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param el      Array of pointers to finite elements.
 * @param Tr      Element transformation.
 * @param elfun   Array of local finite element solution vectors.
 * @param elvect  Array of vectors where the computed element residual contributions
 *                will be stored.
 *
 * @note Users typically do not call this function directly; it is invoked
 *       internally during the assembly of the global nonlinear form.
 */
template <class VARS>
void RobinNLFormIntegrator<VARS>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  int num_blocks = el.Size();
  for (int blk = 0; blk < num_blocks; ++blk) {
    // Set all blocks to zero
    int nd = el[blk]->GetDof();
    Psi.SetSize(nd);
    elvect[blk]->SetSize(nd);
    *elvect[blk] = 0.;

    // Add Robin on the right block
    if (blk == static_cast<int>(blk_)) {
      const mfem::IntegrationRule* ir = &this->integration_rule(*el[blk], Tr);
      // a and b at all the integration points of the boundary element
      this->eval_coefficient_at_points(robin_a, blk, SlothNLBase::CoefValue, *el[blk], Tr, *ir,
                                       elfun, this->vaux_gf_, this->robin_a_at_points_);
      this->eval_coefficient_at_points(robin_b, blk, SlothNLBase::CoefValue, *el[blk], Tr, *ir,
                                       elfun, this->vaux_gf_, this->robin_b_at_points_);

      // Loop over integration points
      for (int i = 0; i < ir->GetNPoints(); i++) {
        const mfem::IntegrationPoint& ip = ir->IntPoint(i);

        el[blk]->CalcShape(ip, Psi);
        this->set_int_point(Tr, ip);
        const double u = (*elfun[blk]) * Psi;

        double weight_coef = ip.weight * Tr.Weight();
        if (this->isAxisymmetric()) {
          weight_coef *= AxiCylindricalCoefficient().Eval(Tr, ip);
        }
        const double val = weight_coef * (this->robin_a_at_points_.value(i) * u -
                                          this->robin_b_at_points_.value(i));

        add(*elvect[blk], val, Psi, *elvect[blk]);
      }
    }
  }
}

/**
 * @brief Assemble the element-level Jacobian matrix for the nonlinear problem.
 *
 * This method computes the Jacobian matrix by element.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param el      Array of pointers to finite elements.
 * @param Tr      Element transformation.
 * @param elfun   Array of local finite element solution vectors.
 * @param elmat   Array of dense matrices where the computed element Jacobian contributions
 *                will be stored.
 *
 * @note Users typically do not call this function directly; it is invoked
 *       internally during the assembly of the global nonlinear form.
 */
template <class VARS>
void RobinNLFormIntegrator<VARS>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array2D<mfem::DenseMatrix*>& elmat) {
  int num_blocks = el.Size();
  // elmat is shared by all the integrators of the nonlinear form and is not reset by MFEM
  // between them: the off-diagonal blocks, not computed here, are emptied so that MFEM skips
  // them (Height() == 0) instead of adding the blocks of another integrator.
  for (int i = 0; i < num_blocks; ++i) {
    for (int j = 0; j < num_blocks; ++j) {
      if (i != j) {
        elmat(i, j)->SetSize(0);
      }
    }
  }
  for (int blk = 0; blk < num_blocks; ++blk) {
    // Set all blocks to zero
    int nd = el[blk]->GetDof();
    int dim = el[blk]->GetDim();
    Psi.SetSize(nd);
    gradPsi.SetSize(nd, dim);
    elmat(blk, blk)->SetSize(nd);
    *elmat(blk, blk) = 0.0;

    // Add Robin on the right block
    if (blk == static_cast<int>(blk_)) {
      const mfem::IntegrationRule* ir = &this->integration_rule(*el[blk], Tr);
      // a, da/du and db/du at all the integration points of the boundary element
      this->eval_coefficient_at_points(
          robin_a, blk, SlothNLBase::CoefValue | SlothNLBase::CoefFirstDerivative, *el[blk], Tr,
          *ir, elfun, this->vaux_gf_, this->robin_a_at_points_);
      this->eval_coefficient_at_points(robin_b, blk, SlothNLBase::CoefFirstDerivative, *el[blk], Tr,
                                       *ir, elfun, this->vaux_gf_, this->robin_b_at_points_);

      for (int i = 0; i < ir->GetNPoints(); i++) {
        const mfem::IntegrationPoint& ip = ir->IntPoint(i);
        el[blk]->CalcShape(ip, Psi);
        const double u = (*elfun[blk]) * Psi;

        this->set_int_point(Tr, ip);
        double weight_coef = ip.weight * Tr.Weight();
        if (this->isAxisymmetric()) {
          weight_coef *= AxiCylindricalCoefficient().Eval(Tr, ip);
        }

        // d/du (a(u) u - b(u)) = a + a'(u) u - b'(u)
        const double coeff_robin =
            (this->robin_a_at_points_.value(i) + this->robin_a_at_points_.derivative(i, blk) * u -
             this->robin_b_at_points_.derivative(i, blk)) *
            weight_coef;
        AddMult_a_VVt(coeff_robin, Psi, *elmat(blk, blk));
      }
    }
  }
}
