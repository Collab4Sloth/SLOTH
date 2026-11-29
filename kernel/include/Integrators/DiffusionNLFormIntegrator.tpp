/**
 * @file DiffusionNLFormIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Nonlinear form integrator for diffusion-type problems
 * @version 0.1
 * @date 2025-09-05
 *
 * Copyright CEA (C) 2025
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
#include <list>
#include <memory>
#include <span>
#include <string>
#include <tuple>
#include <vector>

#include "Coefficients/AxiCylindricalCoefficient.hpp"
#include "Coefficients/SlothBaseCoefficient.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Parameters/Parameter.hpp"
#include "Parameters/Parameters.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Construct a new DiffusionNLFormIntegrator object.
 *
 * This constructor initializes a nonlinear form integrator for diffusion-type
 * problems. It forwards the provided previous solution fields, simulation
 * parameters, auxiliary variables, and coefficients to the base
 * SLOTH nonlinear form integrator.
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 *
 * @param u_old        Vector of previous-time-step solution fields.
 * @param params       Paramters that can be used with the integrator.
 * @param auxvars      Auxiliary variables required by the inetgrator.
 * @param coefficients List of coefficients defining material properties.
 *
 * @note This integrator serves as a base class for specific diffusion
 *       integrators like FickNLFormIntegrator and FourierNLFormIntegrator.
 */
template <class VARS>
DiffusionNLFormIntegrator<VARS>::DiffusionNLFormIntegrator(
    Geometry geometry, const double time_step, const std::vector<mfem::ParGridFunction> u_old,
    const std::vector<mfem::ParGridFunction> aux_old, const Parameters& params,
    std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients)
    : SlothNLFormIntegrator<VARS>(geometry, time_step, u_old, aux_old, params, auxvars,
                                  coefficients) {}

/**
 * @brief Initialize the diffusion integrator.
 *
 * This method performs all necessary setup steps for a diffusion-type
 * nonlinear form integrator:
 * 1. Verifies that the list of expected coefficient types is not empty.
 * 2. Checks that all coefficients contain the expected types.
 * 3. Retrieves and stores the diffusion coefficients internally.
 * 4. Declares the diffusion coefficients evaluated at all the quadrature points of the local mesh.
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 *
 * @pre The integrator's 'expected_list_' must be populated with the
 *      required coefficient types for this diffusion integrator.
 *
 * @post Internal diffusion coefficient storage is initialized.
 *
 * @throws mfem::Error If the expected list of coefficients is empty.
 */
template <class VARS>
void DiffusionNLFormIntegrator<VARS>::init() {
  MFEM_VERIFY(
      !this->expected_list_.empty(),
      "Expected not empty list of coefficients for diffusion integrators. Please check your data.");
  this->check_coefficient_types(this->expected_list_);
  this->get_coefficients();

  for (std::size_t i = 0; i < this->aux_infos_.size(); ++i) {
    this->vaux_gf_.emplace_back(std::move(this->aux_gf_[i]));
  }

  // Diffusion coefficients evaluated at all the quadrature points of the local mesh before each
  // assembly, with the outputs of the residual and of the Jacobian
  const unsigned int value = SlothNLBase::CoefValue;
  const unsigned int first = SlothNLBase::CoefFirstDerivative;
  for (int blk = 0; blk < static_cast<int>(this->nb_blk_); ++blk) {
    this->prepare_on_mesh(this->diffusion[blk], blk, value, value | first, this->vaux_gf_);
  }
}

/**
 * @brief Assemble the element-level residual vector for the nonlinear problem.
 *
 * This method computes the residual vector of the diffusion-type nonlinear problem by element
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
void DiffusionNLFormIntegrator<VARS>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  int num_blocks = el.Size();
  // {u, u_old} and auxiliary fields at the integration points (same rule as below): not needed if
  // the coefficients are prepared on the mesh
  const mfem::IntegrationRule& ir_values = this->integration_rule(*el[0], Tr);
  if (!this->values_prepared_on_mesh(Tr.ElementNo, ir_values)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir_values);
  }

  for (int blk = 0; blk < num_blocks; ++blk) {
    int nd = el[blk]->GetDof();
    int dim = el[blk]->GetDim();
    gradPsi.SetSize(nd, dim);
    Psi.SetSize(nd);
    gradU.SetSize(dim);

    elvect[blk]->SetSize(nd);
    *elvect[blk] = 0.;

    const mfem::IntegrationRule* ir = &this->integration_rule(*el[blk], Tr);
    // Diffusion coefficient at all the integration points of the element
    this->eval_coefficient_at_points(diffusion[blk], blk, SlothNLBase::CoefValue, *el[blk], Tr, *ir,
                                     elfun, this->vaux_gf_, this->diffusion_at_points_);
    // u = theta u + (1 - theta) u_old in the diffusion term (theta-scheme)
    const mfem::Vector& u_diffusion = this->diffusion_term_dofs(Tr, elfun, blk);

    for (int i = 0; i < ir->GetNPoints(); i++) {
      const mfem::IntegrationPoint& ip = ir->IntPoint(i);
      el[blk]->CalcShape(ip, Psi);
      this->set_int_point(Tr, ip);

      el[blk]->CalcPhysDShape(Tr, gradPsi);
      gradPsi.MultTranspose(u_diffusion, gradU);
      double diffu = this->diffusion_at_points_.value(i);

      double weight_coef = ip.weight * Tr.Weight();
      if (this->isAxisymmetric()) {
        weight_coef *= AxiCylindricalCoefficient().Eval(Tr, ip);
      }
      const double coeff_diffu = diffu * weight_coef;
      gradU *= coeff_diffu;
      gradPsi.AddMult(gradU, *elvect[blk]);
    }
  }
}
/**
 * @brief Assemble the element-level Jacobian matrix for the nonlinear problem.
 *
 * This method computes the Jacobian matrix of a diffusion-type nonlinear problem by element.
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
void DiffusionNLFormIntegrator<VARS>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array2D<mfem::DenseMatrix*>& elmat) {
  int num_blocks = el.Size();
  // {u, u_old} and auxiliary fields at the integration points (same rule as below): not needed if
  // the coefficients are prepared on the mesh
  const mfem::IntegrationRule& ir_values = this->integration_rule(*el[0], Tr);
  if (!this->values_prepared_on_mesh(Tr.ElementNo, ir_values)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir_values);
  }

  for (int blk = 0; blk < num_blocks; ++blk) {
    int nd = el[blk]->GetDof();
    int dim = el[blk]->GetDim();

    Psi.SetSize(nd);
    gradPsi.SetSize(nd, dim);

    mfem::Vector vec;
    vec.SetSize(nd);

    elmat(blk, blk)->SetSize(nd);
    *elmat(blk, blk) = 0.0;

    const mfem::IntegrationRule* ir = &this->integration_rule(*el[blk], Tr);
    // Diffusion coefficient and its derivatives at all the integration points of the element
    this->eval_coefficient_at_points(
        diffusion[blk], blk, SlothNLBase::CoefValue | SlothNLBase::CoefFirstDerivative, *el[blk],
        Tr, *ir, elfun, this->vaux_gf_, this->diffusion_at_points_);
    // u = theta u + (1 - theta) u_old in the diffusion term (theta-scheme)
    const mfem::Vector& u_diffusion = this->diffusion_term_dofs(Tr, elfun, blk);

    for (int i = 0; i < ir->GetNPoints(); i++) {
      const mfem::IntegrationPoint& ip = ir->IntPoint(i);
      el[blk]->CalcShape(ip, Psi);

      this->set_int_point(Tr, ip);

      double diffu = this->diffusion_at_points_.value(i);
      double grad_diffu = this->diffusion_at_points_.derivative(i, blk);

      el[blk]->CalcPhysDShape(Tr, gradPsi);

      double weight_coef = ip.weight * Tr.Weight();
      if (this->isAxisymmetric()) {
        weight_coef *= AxiCylindricalCoefficient().Eval(Tr, ip);
      }

      // Diffusion term: weight theta of the theta-scheme
      AddMult_a_AAt(diffu * weight_coef * this->theta_, gradPsi, *elmat(blk, blk));

      // Derivative of the diffusivity: dR_i/du_j += D'(u) (grad(u).grad(psi_i)) phi_j
      // (vec holds grad(u).grad(psi_i) at the current integration point only)
      gradU.SetSize(dim);
      gradPsi.MultTranspose(u_diffusion, gradU);
      gradPsi.Mult(gradU, vec);
      AddMult_a_VWt(grad_diffu * weight_coef, vec, Psi, *elmat(blk, blk));
    }
  }
}

/**
 * @brief Dofs used in the diffusion term of block blk on the current element: u (theta = 1),
 * theta u + (1 - theta) u_old otherwise (theta-scheme)
 *
 * @param Tr Element transformation
 * @param elfun Values of the dofs of the blocks (u)
 * @param blk Block
 */
template <class VARS>
const mfem::Vector& DiffusionNLFormIntegrator<VARS>::diffusion_term_dofs(
    mfem::ElementTransformation& Tr, const mfem::Array<const mfem::Vector*>& elfun,
    const int blk) {
  const mfem::Vector& u = *elfun[blk];
  if (this->theta_ == 1.) return u;
  const auto b = static_cast<std::size_t>(blk);
  MFEM_VERIFY(b < this->u_old_.size(),
              "Error in " + this->integrator_name_ +
                  ": the theta-scheme requires the values at the beginning of the time step.");
  this->u_old_[b].GetElementDofValues(Tr.ElementNo, this->uold_dofs_);
  MFEM_VERIFY(this->uold_dofs_.Size() == u.Size(),
              "Error in " + this->integrator_name_ +
                  ": u and u_old must be on the same finite element space.");
  this->theta_dofs_.SetSize(u.Size());
  add(this->theta_, u, 1. - this->theta_, this->uold_dofs_, this->theta_dofs_);
  return this->theta_dofs_;
}
