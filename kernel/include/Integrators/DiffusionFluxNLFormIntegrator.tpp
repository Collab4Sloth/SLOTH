/**
 * @file DiffusionFluxNLFormIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief inter-diffusion integrator
 * @version 0.1
 * @date 2025-09-05
 *
 * @copyright CEA (C) 2025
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
#include <span>
#include <utility>
#include <vector>

#include "Coefficients/SlothBaseCoefficient.hpp"
#include "Integrators/SlothGridFunction.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Options/Options.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Retrieve and store the coefficients required by the Allen-Cahn integrator.
 *
 * This method collects a coefficient of type Diffusivity and stores it:
 * - 'stab_diffusion' stores the coefficient use to stabilize the inter-diffusion equation.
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
void DiffusionFluxNLFormIntegrator<VARS>::get_coefficients() {
  for (unsigned int i = 0; i < this->nb_blk_; i++) {
    if (this->get_coefficient(i, GlossaryType::Diffusivity, 0).has_value()) {
      this->stab_diffusion.add(*(this->get_coefficient(i, GlossaryType::Diffusivity, 0)));
    }
  }
}

/**
 * @brief Construct a new DiffusionFluxNLFormIntegrator object.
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
 *
 */
template <class VARS>
DiffusionFluxNLFormIntegrator<VARS>::DiffusionFluxNLFormIntegrator(
    Geometry geometry, const double time_step, const std::vector<mfem::ParGridFunction>& u_old,
    const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
    std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients)
    : SlothNLFormIntegrator<VARS>(geometry, time_step, u_old, aux_old, params, auxvars,
                                  coefficients) {
  this->expected_list_.push_back(GlossaryType::Diffusivity);
}

/**
 * @brief Initialize the integrator.
 *
 * This method performs all necessary setup steps for the
 * nonlinear form integrator:
 * 1. Verifies that the list of expected coefficient types is not empty.
 * 2. Checks that all coefficients contain the expected types.
 * 3. Retrieves and stores the coefficients internally.
 * 4. Declares the stabilization coefficient evaluated at all the quadrature points of the local
 *    mesh.
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 *
 * @pre The integrator's 'expected_list_' is populated with the
 *      required coefficient types for this integrator.
 *
 */
template <class VARS>
void DiffusionFluxNLFormIntegrator<VARS>::init() {
  for (const auto& u : this->u_old_) {
    this->sloth_u_old_.emplace_back(SlothGridFunction(u));
  }
  this->get_parameters();
  this->check_coefficient_types(this->expected_list_);
  this->get_coefficients();

  // Stabilization coefficient (block 0) evaluated at all the quadrature points of the local mesh
  // before each assembly, with the outputs of the residual and of the Jacobian
  const unsigned int value = SlothNLBase::CoefValue;
  const unsigned int first = SlothNLBase::CoefFirstDerivative;
  this->prepare_on_mesh(this->stab_diffusion[0], 0, value, value | first, this->vaux_gf_);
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
void DiffusionFluxNLFormIntegrator<VARS>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  // {u, u_old} and auxiliary fields at the integration points (same rule as below): not needed if
  // the coefficients are prepared on the mesh
  const mfem::IntegrationRule& ir_values = this->integration_rule(*el[0], Tr);
  if (!this->values_prepared_on_mesh(Tr.ElementNo, ir_values)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir_values);
  }

  int blk = 0;
  const int nElement = Tr.ElementNo;
  elvect[blk]->SetSize(el[blk]->GetDof());
  *elvect[blk] = 0.;

  const mfem::IntegrationRule* ir = &this->integration_rule(*el[blk], Tr);

  // Stabilization coefficient at all the integration points of the element
  this->eval_coefficient_at_points(stab_diffusion[blk], blk, SlothNLBase::CoefValue, *el[blk], Tr,
                                   *ir, elfun, this->vaux_gf_, this->diffusion_at_points_);

  // Flux of the child classes at the points
  this->extra_flux_at_points(*el[blk], Tr, *ir);

  // Fields: 0 u, 1 u_old
  this->sloth_u_old_[blk].GetElementDofValues(nElement, this->uold_dofs_);
  this->add_element_vector(*el[blk], Tr, *ir, {elfun[blk], &this->uold_dofs_},
                           StabilizedFluxTerm{{this->diffusion_at_points_, blk}, this->extra_flux_},
                           *elvect[blk]);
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
void DiffusionFluxNLFormIntegrator<VARS>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array2D<mfem::DenseMatrix*>& elmat) {
  // {u, u_old} and auxiliary fields at the integration points (same rule as below): not needed if
  // the coefficients are prepared on the mesh
  const mfem::IntegrationRule& ir_values = this->integration_rule(*el[0], Tr);
  if (!this->values_prepared_on_mesh(Tr.ElementNo, ir_values)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir_values);
  }
  int blk = 0;
  elmat(blk, blk)->SetSize(el[blk]->GetDof());
  *elmat(blk, blk) = 0.0;

  const mfem::IntegrationRule* ir = &this->integration_rule(*el[blk], Tr);

  // Stabilization coefficient and its derivatives at all the integration points of the element
  this->eval_coefficient_at_points(
      stab_diffusion[blk], blk, SlothNLBase::CoefValue | SlothNLBase::CoefFirstDerivative, *el[blk],
      Tr, *ir, elfun, this->vaux_gf_, this->diffusion_at_points_);

  // d/du_j (D(u) (grad u - grad u_old) . grad psi_i)
  //   = D grad psi_j . grad psi_i + D'(u) psi_j (grad u - grad u_old) . grad psi_i
  // Fields: 0 u, 1 u_old
  this->sloth_u_old_[blk].GetElementDofValues(Tr.ElementNo, this->uold_dofs_);
  this->add_element_grad(*el[blk], *el[blk], Tr, *ir, {elfun[blk], &this->uold_dofs_},
                         StabilizedFluxTerm{{this->diffusion_at_points_, blk}, this->extra_flux_},
                         *elmat(blk, blk));
}

/**
 * @brief Flux of the child classes (see add_diffusion_flux) at the integration points of the
 * element, gradPsi holding the physical gradients of the shape functions at the current point.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void DiffusionFluxNLFormIntegrator<VARS>::extra_flux_at_points(const mfem::FiniteElement& fe,
                                                               mfem::ElementTransformation& Tr,
                                                               const mfem::IntegrationRule& ir) {
  const int dim = fe.GetDim();
  const int nip = ir.GetNPoints();
  this->extra_flux_.assign(static_cast<std::size_t>(nip * dim), 0.);
  this->gradPsi.SetSize(fe.GetDof(), dim);
  for (int q = 0; q < nip; ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    this->set_int_point(Tr, ip);
    fe.CalcPhysDShape(Tr, this->gradPsi);
    this->Flux_.SetSize(dim);
    this->Flux_ = 0.;
    this->add_diffusion_flux(Tr, Tr.ElementNo, ip, dim);
    for (int d = 0; d < dim; ++d) {
      this->extra_flux_[static_cast<std::size_t>(q * dim + d)] = this->Flux_(d);
    }
  }
}

/**
 * @brief Compute the diffusion flux at the integration point
 *
 * @remark the coefficients and the gradients contributions must be diffusion in the child classes
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param Tr Element transformation.
 * @param nElement number of the element
 * @param ip Integration point
 * @param dim Spatial dimension
 */
template <class VARS>
void DiffusionFluxNLFormIntegrator<VARS>::add_diffusion_flux(mfem::ElementTransformation& Tr,
                                                             const int nElement,
                                                             const mfem::IntegrationPoint& ip,
                                                             const int dim) {
  std::vector<mfem::Vector> gradient = this->get_flux_gradient(Tr, nElement, ip, dim);
  std::vector<double> coef = this->get_flux_coefficient(nElement, ip);
  for (unsigned int i = 0; i < gradient.size(); i++) {
    this->Flux_.Add(coef[i], gradient[i]);
  }
}
