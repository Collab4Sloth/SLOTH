/**
 * @file BlockAllenCahnNLFormIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief VF of the AllenCahn equations (splitted form)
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
#include <algorithm>
#include <list>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "Coefficients/SlothBaseCoefficient.hpp"
#include "Integrators/SlothGridFunction.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "MAToolsProfiling/MATimersAPI.hxx"
#include "Parameters/Parameters.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Construct a new BlockAllenCahnNLFormIntegrator object.
 *
 * This constructor initializes a nonlinear form integrator for AllenCahn-type
 * problems (splitted form). It forwards the provided previous solution fields, simulation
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
 */
template <class VARS>
BlockAllenCahnNLFormIntegrator<VARS>::BlockAllenCahnNLFormIntegrator(
    Geometry geometry, const double time_step, const std::vector<mfem::ParGridFunction>& u_old,
    const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
    std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients)
    : SlothNLFormIntegrator<VARS>(geometry, time_step, u_old, aux_old, params, auxvars,
                                  coefficients) {
  this->check_variables_consistency();
}

/**
 * @brief Initialize the BlockAllenCahn integrator.
 *
 * This method performs all necessary setup steps for a AllenCahn-type
 * nonlinear form integrator (splitted form):
 * 1. Verifies that the list of expected coefficient types is not empty.
 * 2. Checks that all coefficients contain the expected types.
 * 3. Retrieves and stores the coefficients internally.
 * 4. Declares the coefficients evaluated at all the quadrature points of the local mesh.
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 *
 * @pre The integrator's 'expected_list_' is populated with the
 *      required coefficient types for this BlockAllenCahn integrator.
 *
 */
template <class VARS>
void BlockAllenCahnNLFormIntegrator<VARS>::init() {
  this->check_coefficient_types(this->expected_list_);
  this->get_coefficients();
  for (std::size_t i = 0; i < this->aux_infos_.size(); ++i) {
    this->vaux_gf_.emplace_back(std::move(this->aux_gf_[i]));
  }

  // Coefficients evaluated at all the quadrature points of the local mesh before each assembly,
  // with the outputs of the residual and of the Jacobian: capillary coefficient and free energy
  // of the equation of block 0, mobility of the equation of block 1 (variable of block 0)
  const unsigned int value = SlothNLBase::CoefValue;
  const unsigned int first = SlothNLBase::CoefFirstDerivative;
  const unsigned int second = SlothNLBase::CoefSecondDerivative;
  this->prepare_on_mesh(this->lambda[0], 0, value, value, this->vaux_gf_);
  this->prepare_on_mesh(this->double_well_energy[0], 0, first, second, this->vaux_gf_);
  this->prepare_on_mesh(this->mobility[1], 0, value, value, this->vaux_gf_);
}

/**
 * @brief  Check variables consistency
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 */
template <class VARS>
void BlockAllenCahnNLFormIntegrator<VARS>::check_variables_consistency() {
  // TODO(cci) order and type of variables?
}

/**
 * @brief Assemble the element-level residual vector for the nonlinear problem.
 *
 * This method computes the residual vector of the AllenCahn-type nonlinear problem (splitted form)
 * by element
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
void BlockAllenCahnNLFormIntegrator<VARS>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  // {u, u_old} and auxiliary fields at the integration points (same rule as below): not needed if
  // the coefficients are prepared on the mesh
  const mfem::IntegrationRule& ir_values = this->integration_rule(*el[0], Tr);
  if (!this->values_prepared_on_mesh(Tr.ElementNo, ir_values)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir_values);
  }

  //
  // Block 0 R(phi)=eta psi + w'psi + lambda grad phi grad psi
  //
  {
    int blk = 0;
    int off_blk = 1;
    elvect[blk]->SetSize(el[blk]->GetDof());
    *elvect[blk] = 0.;
    const mfem::IntegrationRule* ir = &this->integration_rule(*el[blk], Tr);
    // Coefficients at all the integration points of the element
    this->eval_coefficient_at_points(lambda[blk], 0, SlothNLBase::CoefValue, *el[blk], Tr, *ir,
                                     elfun, this->vaux_gf_, this->lambda_at_points_);
    this->eval_coefficient_at_points(double_well_energy[blk], 0, SlothNLBase::CoefFirstDerivative,
                                     *el[blk], Tr, *ir, elfun, this->vaux_gf_,
                                     this->energy_at_points_);
    // Fields: 0 phi, 1 eta
    const BlockAllenCahnPhaseTerm term{{this->lambda_at_points_}, {this->energy_at_points_}};
    this->add_element_vector(*el[blk], Tr, *ir, {elfun[blk], elfun[off_blk]}, term, *elvect[blk]);
  }
  //
  // Block 1 R(eta) = -M * eta
  //
  {
    int blk = 1;
    elvect[blk]->SetSize(el[blk]->GetDof());
    *elvect[blk] = 0.;
    const mfem::IntegrationRule* ir = &this->integration_rule(*el[blk], Tr);
    this->eval_coefficient_at_points(mobility[blk], 0, SlothNLBase::CoefValue, *el[blk], Tr, *ir,
                                     elfun, this->vaux_gf_, this->mobility_at_points_);
    this->add_element_vector(*el[blk], Tr, *ir, *elfun[blk],
                             BlockAllenCahnMobilityTerm{{this->mobility_at_points_}}, *elvect[blk]);
  }
}

/**
 * @brief Assemble the element-level Jacobian matrix for the nonlinear problem.
 *
 * This method computes the Jacobian matrix of a AllenCahn-type nonlinear problem (splitted form) by
 * element.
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
void BlockAllenCahnNLFormIntegrator<VARS>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun,
    const mfem::Array2D<mfem::DenseMatrix*>& elmats) {
  // {u, u_old} and auxiliary fields at the integration points (same rule as below): not needed if
  // the coefficients are prepared on the mesh
  const mfem::IntegrationRule& ir_values = this->integration_rule(*el[0], Tr);
  if (!this->values_prepared_on_mesh(Tr.ElementNo, ir_values)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir_values);
  }

  for (int blk = 0; blk < 2; ++blk) {
    for (int jblk = 0; jblk < 2; ++jblk) {
      elmats(blk, jblk)->SetSize(el[blk]->GetDof(), el[jblk]->GetDof());
      *elmats(blk, jblk) = 0.0;
    }
  }

  // Row 0 dR(phi) = d(eta psi + w'psi + lambda grad phi grad psi): columns phi and eta
  {
    int blk = 0;
    const mfem::IntegrationRule* ir = &this->integration_rule(*el[blk], Tr);
    // Coefficients at all the integration points of the element
    this->eval_coefficient_at_points(lambda[blk], 0, SlothNLBase::CoefValue, *el[blk], Tr, *ir,
                                     elfun, this->vaux_gf_, this->lambda_at_points_);
    this->eval_coefficient_at_points(double_well_energy[blk], 0, SlothNLBase::CoefSecondDerivative,
                                     *el[blk], Tr, *ir, elfun, this->vaux_gf_,
                                     this->energy_at_points_);
    const BlockAllenCahnPhaseTerm term{{this->lambda_at_points_}, {this->energy_at_points_}};
    this->add_row_grad(blk, el, Tr, *ir, *elfun[blk], term, elmats);
  }

  // Row 1 dR(eta) = d(-M eta): column eta (mobility independent of phi in the Jacobian)
  {
    int blk = 1;
    const mfem::IntegrationRule* ir = &this->integration_rule(*el[blk], Tr);
    this->eval_coefficient_at_points(mobility[blk], 0, SlothNLBase::CoefValue, *el[blk], Tr, *ir,
                                     elfun, this->vaux_gf_, this->mobility_at_points_);
    this->add_row_grad(blk, el, Tr, *ir, *elfun[blk],
                       BlockAllenCahnMobilityTerm{{this->mobility_at_points_}}, elmats);
  }
}

/**
 * @brief Retrieve and store the coefficients required by the BlockAllenCahn integrator.
 *
 * This method collects the coefficients of type `Capillary`, `Mobility`, and `FreeEnergy`
 * from each coefficients and adds them to the corresponding internal storage:
 * - 'lambda' stores the capillary coefficients,
 * - 'mobility' stores the mobility coefficients,
 * - 'double_well_energy' stores the free energy coefficients.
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
void BlockAllenCahnNLFormIntegrator<VARS>::get_coefficients() {
  for (unsigned int i = 0; i < this->nb_blk_; i++) {
    if (this->get_coefficient(i, GlossaryType::Capillary, 0).has_value()) {
      lambda.add(*(this->get_coefficient(i, GlossaryType::Capillary, 0)));
    }
    if (this->get_coefficient(i, GlossaryType::Mobility, 0).has_value()) {
      mobility.add(*(this->get_coefficient(i, GlossaryType::Mobility, 0)));
    }
    if (this->get_coefficient(i, GlossaryType::FreeEnergy, 0).has_value()) {
      double_well_energy.add(*(this->get_coefficient(i, GlossaryType::FreeEnergy, 0)));
    }
  }
}
