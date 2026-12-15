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

  const mfem::IntegrationRule& ir =
      mfem::IntRules.Get(el[0]->GetGeomType(), 2 * el[0]->GetOrder() + Tr.OrderW());
  this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir);

  gradPsi_.SetSize(nd, dim);
  gradU_.SetSize(dim);
  sigma_.SetSize(dim);
  Psi_.SetSize(nd);
  for (int i = 0; i < nb_blocks; ++i) {
    elvect[i]->SetSize(nd);
    *elvect[i] = 0.;
  }

  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    el[0]->CalcShape(ip, Psi_);
    this->set_int_point(Tr, ip);
    const auto ipv = this->values_at_ip(ir, q, Psi_, elfun, this->vaux_gf_, Tr);

    const double weight = ip.weight * Tr.Weight();
    const double lambda = this->eval_coefficient(lambda_[0], ipv.u, ipv.aux);
    const double mu = this->eval_coefficient(mu_[0], ipv.u, ipv.aux);

    el[0]->CalcPhysDShape(Tr, gradPsi_);

    // gradU_(i, j) = d_j u_i
    double div_u = 0.;
    for (int i = 0; i < dim; ++i) {
      for (int j = 0; j < dim; ++j) {
        double g = 0.;
        for (int a = 0; a < nd; ++a) {
          g += (*elfun[i])(a)*gradPsi_(a, j);
        }
        gradU_(i, j) = g;
      }
      div_u += gradU_(i, i);
    }
    // sigma = lambda div(u) I + mu (grad u + grad u^T)
    for (int i = 0; i < dim; ++i) {
      for (int j = 0; j < dim; ++j) {
        sigma_(i, j) = mu * (gradU_(i, j) + gradU_(j, i)) + (i == j ? lambda * div_u : 0.);
      }
    }
    // R_i(psi_a) += w sigma_ij d_j psi_a
    for (int i = 0; i < dim; ++i) {
      mfem::Vector& r = *elvect[i];
      for (int a = 0; a < nd; ++a) {
        double s = 0.;
        for (int j = 0; j < dim; ++j) {
          s += sigma_(i, j) * gradPsi_(a, j);
        }
        r(a) += weight * s;
      }
    }
  }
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

  const mfem::IntegrationRule& ir =
      mfem::IntRules.Get(el[0]->GetGeomType(), 2 * el[0]->GetOrder() + Tr.OrderW());
  this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir);

  gradPsi_.SetSize(nd, dim);
  Psi_.SetSize(nd);
  col_i_.SetSize(nd);
  col_k_.SetSize(nd);
  for (int i = 0; i < nb_blocks; ++i) {
    for (int k = 0; k < nb_blocks; ++k) {
      elmats(i, k)->SetSize(nd);
      *elmats(i, k) = 0.;
    }
  }

  for (int q = 0; q < ir.GetNPoints(); ++q) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    el[0]->CalcShape(ip, Psi_);
    this->set_int_point(Tr, ip);
    const auto ipv = this->values_at_ip(ir, q, Psi_, elfun, this->vaux_gf_, Tr);

    const double weight = ip.weight * Tr.Weight();
    const double lambda = this->eval_coefficient(lambda_[0], ipv.u, ipv.aux);
    const double mu = this->eval_coefficient(mu_[0], ipv.u, ipv.aux);

    el[0]->CalcPhysDShape(Tr, gradPsi_);

    for (int i = 0; i < dim; ++i) {
      gradPsi_.GetColumn(i, col_i_);
      // delta_ik mu grad psi_a . grad psi_b
      mfem::AddMult_a_AAt(weight * mu, gradPsi_, *elmats(i, i));
      for (int k = 0; k < dim; ++k) {
        gradPsi_.GetColumn(k, col_k_);
        // lambda d_i psi_a d_k psi_b + mu d_k psi_a d_i psi_b
        mfem::AddMult_a_VWt(weight * lambda, col_i_, col_k_, *elmats(i, k));
        mfem::AddMult_a_VWt(weight * mu, col_k_, col_i_, *elmats(i, k));
      }
    }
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
