/**
 * @file ElasticEnergyNLFormIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Nodal projection of a mechanical quantity of a displacement field (tensile elastic
 *        energy density, hydrostatic stress)
 * @version 0.3
 * @date 2026-11-26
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
 * @brief Construct a new ElasticEnergyNLFormIntegrator object.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 * @param geometry     Geometry of the problem (Cartesian only).
 * @param time_step    Time step (not used).
 * @param u_old        Previous energy density field.
 * @param aux_old      Previous auxiliary fields.
 * @param params       Parameters that can be used with the integrator.
 * @param auxvars      Auxiliary variables (displacement components "ux", "uy", "uz").
 * @param coefficients Coefficients of the block (LameFirstParameter, ShearModulus).
 */
template <class VARS>
ElasticEnergyNLFormIntegrator<VARS>::ElasticEnergyNLFormIntegrator(
    Geometry geometry, const double time_step, const std::vector<mfem::ParGridFunction>& u_old,
    const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
    std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients)
    : SlothNLFormIntegrator<VARS>(geometry, time_step, u_old, aux_old, params, auxvars,
                                  coefficients) {
  this->integrator_name_ = "ElasticEnergy";
}

/**
 * @brief Initialize the ElasticEnergy integrator: geometry, split, coefficients and auxiliary
 * fields.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void ElasticEnergyNLFormIntegrator<VARS>::init() {
  MFEM_VERIFY(!this->isAxisymmetric(),
              "ElasticEnergy integrator: only the Cartesian geometry is available.");
  const auto split =
      this->params_.template get_param_value_or_default<std::string>("elastic_split", "none");
  MFEM_VERIFY(split == "none" || split == "spectral",
              "ElasticEnergy integrator: unknown elastic split '"
                  << split << "' (expected 'none' or 'spectral').");
  this->spectral_ = (split == "spectral");
  const auto quantity =
      this->params_.template get_param_value_or_default<std::string>("quantity", "energy");
  MFEM_VERIFY(quantity == "energy" || quantity == "hydrostatic_stress",
              "ElasticEnergy integrator: unknown quantity '"
                  << quantity << "' (expected 'energy' or 'hydrostatic_stress').");
  this->hydrostatic_ = (quantity == "hydrostatic_stress");
  this->check_coefficient_types(this->expected_list_);
  this->get_coefficients();
  for (std::size_t i = 0; i < this->aux_infos_.size(); ++i) {
    this->vaux_gf_.emplace_back(std::move(this->aux_gf_[i]));
  }
}

/**
 * @brief Find the displacement components among the auxiliary variables (additional
 * information "ux", "uy", "uz").
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 * @param dim Spatial dimension.
 */
template <class VARS>
void ElasticEnergyNLFormIntegrator<VARS>::find_displacement_variables(const int dim) {
  const std::vector<std::string> names{"UX", "UY", "UZ"};
  this->u_index_.assign(dim, -1);
  for (std::size_t i = 0; i < this->aux_infos_.size(); ++i) {
    const auto& variable_info = this->aux_infos_[i];
    if (variable_info.empty()) continue;
    const std::string symbol = toUpperCase(variable_info.back());
    for (int c = 0; c < dim; ++c) {
      if (symbol == names[c]) this->u_index_[c] = static_cast<int>(i);
    }
  }
  for (int c = 0; c < dim; ++c) {
    MFEM_VERIFY(this->u_index_[c] >= 0,
                "ElasticEnergy integrator: the displacement component '"
                    << toLowerCase(names[c])
                    << "' is expected among the auxiliary variables (additional information). "
                       "Please check your data.");
  }
}

/**
 * @brief Projected quantity (psi^+ or sigma_h) at the current integration point (gradPsi_ set)
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
double ElasticEnergyNLFormIntegrator<VARS>::energy_at_ip(mfem::ElementTransformation& Tr,
                                                         const int dim, const double lambda,
                                                         const double mu) {
  grad_comp_.SetSize(dim);
  eps_.SetSize(dim);
  // gradU_(i, j) = d_j u_i, eps = sym(grad u)
  gradU_.SetSize(dim);
  for (int i = 0; i < dim; ++i) {
    this->element_gradient(this->vaux_gf_[this->u_index_[i]], Tr, gradPsi_, grad_comp_);
    for (int j = 0; j < dim; ++j) gradU_(i, j) = grad_comp_(j);
  }
  for (int i = 0; i < dim; ++i) {
    for (int j = 0; j < dim; ++j) eps_(i, j) = 0.5 * (gradU_(i, j) + gradU_(j, i));
  }
  const double tr = eps_.Trace();
  if (hydrostatic_) {
    // plane strain in 2D: sigma_zz = lambda tr(eps)
    return (lambda + 2. * mu / 3.) * tr;
  }
  if (!spectral_) {
    double eps_eps = 0.;
    for (int i = 0; i < dim; ++i) {
      for (int j = 0; j < dim; ++j) eps_eps += eps_(i, j) * eps_(i, j);
    }
    return 0.5 * lambda * tr * tr + mu * eps_eps;
  }
  double eigval[3] = {0., 0., 0.};
  eigvec_.SetSize(dim);
  eps_.CalcEigenvalues(eigval, eigvec_.Data());
  const auto positive = [](const double x) { return x > 0. ? x : 0.; };
  double psi = 0.5 * lambda * positive(tr) * positive(tr);
  for (int a = 0; a < dim; ++a) psi += mu * positive(eigval[a]) * positive(eigval[a]);
  return psi;
}

/**
 * @brief Assemble the element residual: integral of (q_a - q(u)) w_a, lumped mass.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void ElasticEnergyNLFormIntegrator<VARS>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  const int nd = el[0]->GetDof();
  const int dim = el[0]->GetDim();
  if (static_cast<int>(this->u_index_.size()) != dim) this->find_displacement_variables(dim);

  const mfem::IntegrationRule& ir =
      mfem::IntRules.Get(el[0]->GetGeomType(), 2 * el[0]->GetOrder() + Tr.OrderW());
  this->prepare_element_values(el, Tr, elfun, this->vaux_gf_, ir);

  gradPsi_.SetSize(nd, dim);
  Psi_.SetSize(nd);
  elvect[0]->SetSize(nd);
  *elvect[0] = 0.;
  const mfem::Vector& psi_dofs = *elfun[0];

  for (int q = 0; q < ir.GetNPoints(); q++) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    el[0]->CalcShape(ip, Psi_);
    this->set_int_point(Tr, ip);
    const auto ipv = this->values_at_ip(ir, q, Psi_, elfun, this->vaux_gf_, Tr);
    const double weight = ip.weight * Tr.Weight();
    const double lambda = this->eval_coefficient(lambda_[0], ipv.u, ipv.aux);
    const double mu = this->eval_coefficient(mu_[0], ipv.u, ipv.aux);

    el[0]->CalcPhysDShape(Tr, gradPsi_);
    const double psi_e = this->energy_at_ip(Tr, dim, lambda, mu);
    for (int a = 0; a < nd; ++a) {
      (*elvect[0])(a) += weight * Psi_(a) * (psi_dofs(a) - psi_e);
    }
  }
}

/**
 * @brief Assemble the element Jacobian: lumped mass matrix.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void ElasticEnergyNLFormIntegrator<VARS>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    [[maybe_unused]] const mfem::Array<const mfem::Vector*>& elfun,
    const mfem::Array2D<mfem::DenseMatrix*>& elmats) {
  const int nd = el[0]->GetDof();
  const mfem::IntegrationRule& ir =
      mfem::IntRules.Get(el[0]->GetGeomType(), 2 * el[0]->GetOrder() + Tr.OrderW());
  Psi_.SetSize(nd);
  elmats(0, 0)->SetSize(nd);
  *elmats(0, 0) = 0.;
  for (int q = 0; q < ir.GetNPoints(); q++) {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    el[0]->CalcShape(ip, Psi_);
    Tr.SetIntPoint(&ip);
    const double weight = ip.weight * Tr.Weight();
    for (int a = 0; a < nd; ++a) {
      (*elmats(0, 0))(a, a) += weight * Psi_(a);
    }
  }
}

/**
 * @brief Retrieve the coefficients of the ElasticEnergy integrator:
 * - 'lambda_' stores the LameFirstParameter coefficients,
 * - 'mu_' stores the ShearModulus coefficients.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
void ElasticEnergyNLFormIntegrator<VARS>::get_coefficients() {
  for (unsigned int i = 0; i < this->nb_blk_; i++) {
    if (this->get_coefficient(i, GlossaryType::LameFirstParameter, 0).has_value()) {
      lambda_.add(*(this->get_coefficient(i, GlossaryType::LameFirstParameter, 0)));
    }
    if (this->get_coefficient(i, GlossaryType::ShearModulus, 0).has_value()) {
      mu_.add(*(this->get_coefficient(i, GlossaryType::ShearModulus, 0)));
    }
  }
}
