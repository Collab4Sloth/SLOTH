/**
 * @file LinearElasticityNLFormIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief VF of the linear elasticity equations, one variable per displacement component
 * @version 0.1
 * @date 2026-11-04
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
#include <string>
#include <utility>
#include <vector>

#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Parameters/Parameters.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Construct a new LinearElasticityNLFormIntegrator object.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param geometry     Geometry of the problem (Cartesian only).
 * @param time_step    Time step (not used: steady equations).
 * @param u_old        Previous solution fields (one per displacement component).
 * @param aux_old      Previous auxiliary fields.
 * @param params       Parameters that can be used with the integrator.
 * @param auxvars      Auxiliary variables required by the integrator.
 * @param coefficients Coefficients of each block (LameFirstParameter, ShearModulus).
 */
template <class VARS>
LinearElasticityNLFormIntegrator<VARS>::LinearElasticityNLFormIntegrator(
    Geometry geometry, const double time_step, const std::vector<mfem::ParGridFunction>& u_old,
    const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
    std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients)
    : SlothNLFormIntegrator<VARS>(geometry, time_step, u_old, aux_old, params, auxvars,
                                  coefficients) {
  this->integrator_name_ = "LinearElasticity";
}

/**
 * @brief Initialize the LinearElasticity integrator: checks the geometry and the coefficients,
 * then retrieves the coefficients and the auxiliary fields.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void LinearElasticityNLFormIntegrator<VARS>::init() {
  MFEM_VERIFY(!this->isAxisymmetric(),
              "LinearElasticity integrator: only the Cartesian geometry is available.");
  this->check_coefficient_types(this->expected_list_);
  this->get_coefficients();
  for (std::size_t i = 0; i < this->aux_infos_.size(); ++i) {
    this->vaux_gf_.emplace_back(std::move(this->aux_gf_[i]));
  }
}

/**
 * @brief Check that there is one block per displacement component
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 * @param nb_blocks Number of blocks of the nonlinear form.
 * @param dim       Dimension of the elements.
 */
template <class VARS>
void LinearElasticityNLFormIntegrator<VARS>::check_blocks(const int nb_blocks,
                                                          const int dim) const {
  MFEM_VERIFY(nb_blocks == dim,
              "LinearElasticity integrator: one variable per displacement component is expected ("
                  << dim << " variables in dimension " << dim << ", " << nb_blocks
                  << " given). Please check your data.");
}

/**
 * @brief Assemble the element residual of the linear elasticity equations.
 *
 * Block i: R_i(psi) = integral of sigma_ij d_j psi.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param el      Finite elements of the blocks (identical).
 * @param Tr      Element transformation.
 * @param elfun   Element dofs of the displacement components.
 * @param elvect  Element residuals, one per block.
 */
template <class VARS>
void LinearElasticityNLFormIntegrator<VARS>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  const int nb_blocks = el.Size();
  const int nd = el[0]->GetDof();
  const int dim = el[0]->GetDim();
  this->check_blocks(nb_blocks, dim);

  const mfem::IntegrationRule& ir = this->integration_rule(*el[0], Tr);
  this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir);

  for (int i = 0; i < nb_blocks; ++i) {
    elvect[i]->SetSize(nd);
    *elvect[i] = 0.;
  }

  // lambda and mu at the points
  this->lame_at_points(*el[0], Tr, ir, elfun);
  // Fields: the displacement components, grad_u[c dim + j] = d_j u_c
  this->add_blocks_vector(el, Tr, ir, {elfun.GetData(), static_cast<std::size_t>(nb_blocks)},
                          LinearElasticityTerm{{this->lambda_at_points_}, {this->mu_at_points_}},
                          elvect);
}

/**
 * @brief Assemble the element Jacobian of the linear elasticity equations.
 *
 * Block (i, k): lambda d_i psi_a d_k psi_b + mu (delta_ik grad psi_a . grad psi_b
 *               + d_k psi_a d_i psi_b).
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param el      Finite elements of the blocks (identical).
 * @param Tr      Element transformation.
 * @param elfun   Element dofs of the displacement components.
 * @param elmats  Element matrices, one per pair of blocks.
 */
template <class VARS>
void LinearElasticityNLFormIntegrator<VARS>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun,
    const mfem::Array2D<mfem::DenseMatrix*>& elmats) {
  const int nb_blocks = el.Size();
  const int nd = el[0]->GetDof();
  const int dim = el[0]->GetDim();
  this->check_blocks(nb_blocks, dim);

  const mfem::IntegrationRule& ir = this->integration_rule(*el[0], Tr);
  this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir);

  for (int i = 0; i < nb_blocks; ++i) {
    for (int k = 0; k < nb_blocks; ++k) {
      elmats(i, k)->SetSize(nd);
      *elmats(i, k) = 0.;
    }
  }

  // lambda and mu at the points
  this->lame_at_points(*el[0], Tr, ir, elfun);
  this->add_blocks_grad(el, Tr, ir, {elfun.GetData(), static_cast<std::size_t>(nb_blocks)},
                        LinearElasticityTerm{{this->lambda_at_points_}, {this->mu_at_points_}},
                        elmats);
}

/**
 * @brief Lame parameters at the integration points of the element (values {u, u_old} and
 * auxiliary fields of the element tables, see values_at_ip).
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void LinearElasticityNLFormIntegrator<VARS>::lame_at_points(
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
    const mfem::IntegrationRule& ir, const mfem::Array<const mfem::Vector*>& elfun) {
  const auto nip = static_cast<std::size_t>(ir.GetNPoints());
  this->lambda_at_points_.assign(nip, 0.);
  this->mu_at_points_.assign(nip, 0.);
  this->shape_.SetSize(fe.GetDof());
  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    fe.CalcShape(ip, this->shape_);
    this->set_int_point(Tr, ip);
    const auto ipv = this->values_at_ip(ir, q, this->shape_, elfun, this->vaux_gf_, Tr);
    this->lambda_at_points_[static_cast<std::size_t>(q)] =
        this->eval_coefficient(lambda_[0], ipv.u, ipv.aux);
    this->mu_at_points_[static_cast<std::size_t>(q)] =
        this->eval_coefficient(mu_[0], ipv.u, ipv.aux);
  }
}

/**
 * @brief Retrieve the coefficients of the LinearElasticity integrator:
 * - 'lambda_' stores the LameFirstParameter coefficients,
 * - 'mu_' stores the ShearModulus coefficients.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void LinearElasticityNLFormIntegrator<VARS>::get_coefficients() {
  for (unsigned int i = 0; i < this->nb_blk_; i++) {
    if (this->get_coefficient(i, GlossaryType::LameFirstParameter, 0).has_value()) {
      lambda_.add(*(this->get_coefficient(i, GlossaryType::LameFirstParameter, 0)));
    }
    if (this->get_coefficient(i, GlossaryType::ShearModulus, 0).has_value()) {
      mu_.add(*(this->get_coefficient(i, GlossaryType::ShearModulus, 0)));
    }
  }
}
