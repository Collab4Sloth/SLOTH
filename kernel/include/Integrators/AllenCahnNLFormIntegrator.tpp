/**
 * @file AllenCahnNLFormIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief VF of the Allen Cahn equation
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
#include <tuple>
#include <typeinfo>
#include <utility>
#include <vector>

#include "Coefficients/FieldsAtPoints.hpp"
#include "Coefficients/SlothBaseCoefficient.hpp"
#include "Coefficients/VariationalEval.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "MAToolsProfiling/MATimersAPI.hxx"
#include "Parameters/Parameter.hpp"
#include "Parameters/Parameters.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Construct a new AllenCahnNLFormIntegrator object.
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
AllenCahnNLFormIntegrator<VARS>::AllenCahnNLFormIntegrator(
    Geometry geometry, const double time_step, const std::vector<mfem::ParGridFunction>& u_old,
    const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
    std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients)
    : SlothNLFormIntegrator<VARS>(geometry, time_step, u_old, aux_old, params, auxvars,
                                  coefficients) {
  this->integrator_name_ = "AllenCahn";

  this->check_variables_consistency();
}

/**
 * @brief Initialize the AllenCahn integrator.
 *
 * 1. Checks that all coefficients contain the expected types: Mobility, FreeEnergy and Capillary,
 *    or Mobility and FreeEnergy if the FreeEnergy of the first block is variational (no Capillary
 *    then: the gradient terms are part of the free energy).
 * 2. Retrieves and stores the coefficients internally.
 * 3. Declares the coefficients evaluated at all the quadrature points of the local mesh.
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 */
template <class VARS>
void AllenCahnNLFormIntegrator<VARS>::init() {
  const auto energy = this->coefficients_.empty()
                          ? std::nullopt
                          : this->get_coefficient(0, GlossaryType::FreeEnergy, 0);
  this->variational_ = energy.has_value() && energy->is_variational();
  if (this->variational_) {
    this->check_coefficient_types(this->expected_variational_list_);
    for (unsigned int i = 0; i < this->nb_blk_; i++) {
      MFEM_VERIFY(!this->get_coefficient(i, GlossaryType::Capillary, 0).has_value(),
                  "Error in " + this->integrator_name_ +
                      ": the variational FreeEnergy coefficient contains the gradient terms: a "
                      "Capillary coefficient must not be given.");
    }
  } else {
    this->check_coefficient_types(this->expected_list_);
  }
  this->get_coefficients();

  for (std::size_t i = 0; i < this->aux_infos_.size(); ++i) {
    this->vaux_gf_.emplace_back(std::move(this->aux_gf_[i]));
  }

  // Coefficients evaluated at all the quadrature points of the local mesh before each assembly,
  // with the outputs of the residual and of the Jacobian (see coefficients_at_points and
  // mobility_at_points)
  const unsigned int value = SlothNLBase::CoefValue;
  const unsigned int first = SlothNLBase::CoefFirstDerivative;
  const unsigned int second = SlothNLBase::CoefSecondDerivative;
  for (int blk = 0; blk < static_cast<int>(this->nb_blk_); ++blk) {
    this->prepare_on_mesh(this->mobility[blk], blk, value, value | first, this->vaux_gf_);
    if (this->variational_) continue;
    this->prepare_on_mesh(this->lambda[blk], blk, value, value, this->vaux_gf_);
    this->prepare_on_mesh(this->double_well_energy[blk], blk, first, first | second,
                          this->vaux_gf_);
  }
}

/**
 * @brief  Check variables consistency
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 */
template <class VARS>
void AllenCahnNLFormIntegrator<VARS>::check_variables_consistency() {}

//////////////////////////////////////////////////////////////////////////////
// Residual
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Assemble the element-level residual vector for the nonlinear problem.
 *
 * All the blocks share the same finite element:
 * - integration points in the outer loop, blocks in the inner loop;
 * - shape functions, physical gradients and weight computed once per integration point;
 * - coefficients generated from a JSON file evaluated at all the quadrature points of the local
 *   mesh before the assembly (declared in init, see SlothNLFormIntegrator::prepare_on_mesh), read
 *   here for the element;
 * - otherwise {u, u_old} and auxiliary values computed once per element for all the blocks
 *   (see SlothNLFormIntegrator::prepare_element_values) and coefficients evaluated once per
 *   element at all the integration points (see SlothNLFormIntegrator::eval_coefficient_at_points).
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void AllenCahnNLFormIntegrator<VARS>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  const int num_blocks = el.Size();
  MFEM_VERIFY(this->same_finite_elements(el),
              "Error in AllenCahn: all the phases must be on the same finite element space.");

  const mfem::FiniteElement& fe = *el[0];
  const int nd = fe.GetDof();
  for (int blk = 0; blk < num_blocks; ++blk) {
    elvect[blk]->SetSize(nd);
    *elvect[blk] = 0.;
  }

  const mfem::IntegrationRule* ir = &this->integration_rule(fe, Tr);
  // {u, u_old} at the points: not needed if all the coefficients are prepared on the mesh
  if (!this->values_prepared_on_mesh(Tr.ElementNo, *ir)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, *ir);
  }
  this->prepare_theta_dofs(Tr, elfun);

  // Variational free energy: kappa_b and df/du_b (isotropic), all the derivatives otherwise
  if (this->variational_) {
    this->mobility_at_points(fe, Tr, *ir, elfun, false);
    this->variational_at_points(*this->free_energy, num_blocks, this->isotropic_, fe, Tr, *ir,
                                elfun, this->vaux_gf_, false, this->energy_);
  } else {
    this->coefficients_at_points(fe, Tr, *ir, elfun, false);
  }

  // Fields: u_b = theta u_b + (1 - theta) u_b_old in the gradient term (theta-scheme)
  this->gradient_fields(elfun);
  this->add_blocks_vector(el, Tr, *ir, this->fields_, this->allen_cahn_term(num_blocks), elvect);
}

//////////////////////////////////////////////////////////////////////////////
// Jacobian
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Assemble the element-level Jacobian matrix for the nonlinear problem.
 *
 * All the blocks share the same finite element. Organised as AssembleElementVector: everything
 * that does not
 * depend on the block is computed once per integration point, and the mobility of each block
 * once per integration point.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void AllenCahnNLFormIntegrator<VARS>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun,
    const mfem::Array2D<mfem::DenseMatrix*>& elmats) {
  const int num_blocks = el.Size();
  MFEM_VERIFY(this->same_finite_elements(el),
              "Error in AllenCahn: all the phases must be on the same finite element space.");

  const mfem::FiniteElement& fe = *el[0];
  const int nd = fe.GetDof();
  for (int blk = 0; blk < num_blocks; ++blk) {
    for (int jblk = 0; jblk < num_blocks; ++jblk) {
      elmats(blk, jblk)->SetSize(nd);
      *elmats(blk, jblk) = 0.0;
    }
  }

  const mfem::IntegrationRule* ir = &this->integration_rule(fe, Tr);
  // {u, u_old} at the points: not needed if all the coefficients are prepared on the mesh
  if (!this->values_prepared_on_mesh(Tr.ElementNo, *ir)) {
    this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, *ir);
  }
  this->prepare_theta_dofs(Tr, elfun);
  // Variational free energy: kappa_b, df/du_b and d2f/du_b du_j (isotropic), all the derivatives
  // otherwise (no second derivative for an explicit energy)
  if (this->variational_) {
    this->mobility_at_points(fe, Tr, *ir, elfun, true);
    this->variational_at_points(*this->free_energy, num_blocks, this->isotropic_, fe, Tr, *ir,
                                elfun, this->vaux_gf_, true, this->energy_);
  } else {
    this->coefficients_at_points(fe, Tr, *ir, elfun, true);
  }

  // Fields: u_b = theta u_b + (1 - theta) u_b_old in the gradient term (theta-scheme)
  this->gradient_fields(elfun);
  this->add_blocks_grad(el, Tr, *ir, this->fields_, this->allen_cahn_term(num_blocks), elmats);
}

/**
 * @brief Allen-Cahn term of the blocks at the integration points of the current element (see
 * Terms/PhaseFieldTerms.hpp): coefficients and derivatives of the free energy evaluated by
 * coefficients_at_points or variational_at_points.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 * @param num_blocks Number of blocks
 */
template <class VARS>
AllenCahnTerm AllenCahnNLFormIntegrator<VARS>::allen_cahn_term(const int num_blocks) const {
  return AllenCahnTerm(this->mobility_at_points_, this->lambda_at_points_, this->energy_at_points_,
                       this->variational_ ? &this->energy_ : nullptr, num_blocks, this->theta_);
}

/**
 * @brief Element dofs of the fields interpolated at the integration points (fields_): the dofs
 * of the gradient term of each block (see gradient_term_dofs)
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 * @param elfun Values of the dofs of the blocks (u)
 */
template <class VARS>
void AllenCahnNLFormIntegrator<VARS>::gradient_fields(
    const mfem::Array<const mfem::Vector*>& elfun) {
  this->fields_.resize(static_cast<std::size_t>(elfun.Size()));
  for (int blk = 0; blk < elfun.Size(); ++blk) {
    this->fields_[static_cast<std::size_t>(blk)] = &this->gradient_term_dofs(elfun, blk);
  }
}

//////////////////////////////////////////////////////////////////////////////
// Coefficients
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Retrieve and store the coefficients required by the Allen-Cahn integrator.
 *
 * Variational free energy: mobility of each block and FreeEnergy of the first block (free_energy).
 * Otherwise, this method collects the coefficients of type `Capillary`, `Mobility`, and
 * `FreeEnergy` from each coefficients and adds them to the corresponding internal storage:
 * - 'lambda' stores the capillary coefficients,
 * - 'mobility' stores the mobility coefficients,
 * - 'double_well_energy' stores the free energy coefficients.
 *
 * Only coefficients with ID 0 are considered for each block.
 *
 * @tparam VARS Template parameter defining the variabls used in the integrator.
 */
template <class VARS>
void AllenCahnNLFormIntegrator<VARS>::get_coefficients() {
  if (this->variational_) {
    // Mobility of each block and variational free energy of the first block
    for (unsigned int i = 0; i < this->nb_blk_; i++) {
      if (this->get_coefficient(i, GlossaryType::Mobility, 0).has_value()) {
        mobility.add(*(this->get_coefficient(i, GlossaryType::Mobility, 0)));
      }
    }
    this->free_energy = this->get_coefficient(0, GlossaryType::FreeEnergy, 0);
    this->isotropic_ = this->free_energy->is_isotropic() && !this->free_energy->is_explicit();
    return;
  }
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

/**
 * @brief Theta-scheme: dofs of theta u + (1 - theta) u_old on the current element, for each block
 * (nothing for theta = 1)
 *
 * The theta-scheme applies to the gradient term only, for a classic or an isotropic variational
 * free energy.
 *
 * @param Tr Element transformation
 * @param elfun Values of the dofs of the blocks (u)
 */
template <class VARS>
void AllenCahnNLFormIntegrator<VARS>::prepare_theta_dofs(
    mfem::ElementTransformation& Tr, const mfem::Array<const mfem::Vector*>& elfun) {
  if (this->theta_ == 1.) return;
  MFEM_VERIFY(!this->variational_ || this->isotropic_,
              "Error in AllenCahn: the theta-scheme requires an isotropic gradient energy.");
  const int num_blocks = elfun.Size();
  MFEM_VERIFY(this->u_old_.size() >= static_cast<std::size_t>(num_blocks),
              "Error in AllenCahn: the theta-scheme requires the values at the beginning of the "
              "time step.");
  this->theta_dofs_.resize(static_cast<std::size_t>(num_blocks));
  for (int blk = 0; blk < num_blocks; ++blk) {
    const auto b = static_cast<std::size_t>(blk);
    const mfem::Vector& u = *elfun[blk];
    this->u_old_[b].GetElementDofValues(Tr.ElementNo, this->uold_dofs_);
    MFEM_VERIFY(this->uold_dofs_.Size() == u.Size(),
                "Error in AllenCahn: u and u_old must be on the same finite element space.");
    this->theta_dofs_[b].SetSize(u.Size());
    add(this->theta_, u, 1. - this->theta_, this->uold_dofs_, this->theta_dofs_[b]);
  }
}

/**
 * @brief Dofs used in the gradient term of block blk: u (theta = 1), theta u + (1 - theta) u_old
 * otherwise (see prepare_theta_dofs)
 */
template <class VARS>
const mfem::Vector& AllenCahnNLFormIntegrator<VARS>::gradient_term_dofs(
    const mfem::Array<const mfem::Vector*>& elfun, const int blk) const {
  return this->theta_ == 1. ? *elfun[blk] : this->theta_dofs_[static_cast<std::size_t>(blk)];
}

/**
 * @brief Evaluates the coefficients of each block at all the integration points of the element
 * (blocks with the same finite element).
 *
 * Residual: mobility M, capillary coefficient lambda and W'. Jacobian: in addition dM/du_j and
 * W''. See SlothNLFormIntegrator::eval_coefficient_at_points.
 *
 * @param fe Finite element of the blocks
 * @param Tr Transformation of the element
 * @param ir Integration rule
 * @param elfun Values of the dofs of each block
 * @param jacobian Derivatives required by the Jacobian
 */
template <class VARS>
void AllenCahnNLFormIntegrator<VARS>::coefficients_at_points(
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    const mfem::Array<const mfem::Vector*>& elfun, const bool jacobian) {
  const int num_blocks = elfun.Size();
  const auto nb = static_cast<std::size_t>(num_blocks);
  this->mobility_at_points_.resize(nb);
  this->lambda_at_points_.resize(nb);
  this->energy_at_points_.resize(nb);

  const unsigned int mobility_outputs =
      jacobian ? (SlothNLBase::CoefValue | SlothNLBase::CoefFirstDerivative)
               : SlothNLBase::CoefValue;
  const unsigned int energy_outputs =
      jacobian ? (SlothNLBase::CoefFirstDerivative | SlothNLBase::CoefSecondDerivative)
               : SlothNLBase::CoefFirstDerivative;
  for (int blk = 0; blk < num_blocks; ++blk) {
    const auto b = static_cast<std::size_t>(blk);
    this->eval_coefficient_at_points(mobility[blk], blk, mobility_outputs, fe, Tr, ir, elfun,
                                     this->vaux_gf_, this->mobility_at_points_[b]);
    this->eval_coefficient_at_points(lambda[blk], blk, SlothNLBase::CoefValue, fe, Tr, ir, elfun,
                                     this->vaux_gf_, this->lambda_at_points_[b]);
    this->eval_coefficient_at_points(double_well_energy[blk], blk, energy_outputs, fe, Tr, ir,
                                     elfun, this->vaux_gf_, this->energy_at_points_[b]);
  }
}

//////////////////////////////////////////////////////////////////////////////
// Variational free energy
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Evaluates the mobility of each block at all the integration points of the element (see
 * SlothNLFormIntegrator::eval_coefficient_at_points): value, and its derivatives with respect to
 * the blocks for the Jacobian.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void AllenCahnNLFormIntegrator<VARS>::mobility_at_points(
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    const mfem::Array<const mfem::Vector*>& elfun, const bool jacobian) {
  const int num_blocks = elfun.Size();
  this->mobility_at_points_.resize(static_cast<std::size_t>(num_blocks));
  const unsigned int outputs = jacobian
                                   ? (SlothNLBase::CoefValue | SlothNLBase::CoefFirstDerivative)
                                   : SlothNLBase::CoefValue;
  for (int blk = 0; blk < num_blocks; ++blk) {
    this->eval_coefficient_at_points(mobility[blk], blk, outputs, fe, Tr, ir, elfun, this->vaux_gf_,
                                     this->mobility_at_points_[static_cast<std::size_t>(blk)]);
  }
}
