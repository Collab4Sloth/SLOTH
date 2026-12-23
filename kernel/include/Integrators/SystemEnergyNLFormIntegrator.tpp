/**
 * @file SystemEnergyNLFormIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Energies of the system and integrals of coefficients (no residual, no Jacobian)
 * @version 0.1
 * @date 2026-11-23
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

#include <algorithm>
#include <cstddef>
#include <span>
#include <string>
#include <vector>

#include "Coefficients/AxiCylindricalCoefficient.hpp"
#include "Coefficients/FieldsAtPoints.hpp"
#include "Integrators/SystemEnergyNLFormIntegrator.hpp"

/**
 * @brief Coefficients of the energies of the system: FreeEnergy and, if given, GradientEnergy of
 * block 0. Must be called before system_energies.
 *
 * @tparam VARS Variables of the problem
 * @return false if there is no FreeEnergy coefficient
 */
template <class VARS>
bool SystemEnergyNLFormIntegrator<VARS>::prepare_system_energies() {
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
 *
 * @tparam VARS Variables of the problem
 * @return True if there is an interface energy
 */
template <class VARS>
bool SystemEnergyNLFormIntegrator<VARS>::has_interface_energy() const {
  return this->system_gradient_energy_.has_value() ||
         (this->system_free_energy_.has_value() && this->system_free_energy_->is_variational());
}

/**
 * @brief Energies of the system on an element, from the coefficients of block 0 (see
 * prepare_system_energies), with the current values of the variables (elfun) and of the
 * auxiliary variables:
 *
 * - FreeEnergy f(u) and GradientEnergy g(grad u):
 *     density = int (f + g),        interface = 2 int g
 * - variational FreeEnergy f(u, grad u):
 *     density = int f(u, grad u),   interface = 2 int (f(u, grad u) - f(u, 0))
 *
 * Explicit and semi-implicit coefficients are evaluated with the current values (explicit
 * variables equal to the variables). Integration rule of order 2 p + 3.
 *
 * @tparam VARS Variables of the problem
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @param elfun Element dofs of each block
 * @return Energies of the element
 */
template <class VARS>
typename SystemEnergyNLFormIntegrator<VARS>::SystemEnergies
SystemEnergyNLFormIntegrator<VARS>::system_energies(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun) {
  MFEM_VERIFY(this->system_free_energy_.has_value(),
              "Error: energies of the system without FreeEnergy coefficient (see "
              "prepare_system_energies).");
  MFEM_VERIFY(this->same_finite_elements(el),
              "Error: energies of the system: the variables must share the same finite element.");
  const mfem::FiniteElement& fe = *el[0];
  const mfem::IntegrationRule& ir = mfem::IntRules.Get(fe.GetGeomType(), 2 * fe.GetOrder() + 3);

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
 *
 * @tparam VARS Variables of the problem
 * @param fe Finite element of the blocks
 * @param Tr Transformation of the element
 * @param ir Integration rule of the element
 * @param elfun Element dofs of each block
 * @param density Energy density, incremented
 * @param interface Interface energy, incremented
 */
template <class VARS>
void SystemEnergyNLFormIntegrator<VARS>::classic_system_energies(
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
    const mfem::Array<const mfem::Vector*>& elfun, double& density, double& interface) {
  this->eval_coefficient_with_dofs(*this->system_free_energy_, 0, Base::CoefValue, fe, Tr, ir,
                                   elfun, this->aux_gf_, this->se_free_energy_);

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
 *
 * @tparam VARS Variables of the problem
 * @param fe Finite element of the blocks
 * @param Tr Transformation of the element
 * @param ir Integration rule of the element
 * @param density Energy density, incremented
 * @param interface Interface energy, incremented
 */
template <class VARS>
void SystemEnergyNLFormIntegrator<VARS>::variational_system_energies(
    const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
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
 * @brief Integrals of coefficients on an element (value only), with the current values of the
 * variables and of the auxiliary variables.
 *
 * The integration points are those of the assembly (integration_rule): a quantity conserved by
 * the discrete equations at these points (e.g. the density of a species with the
 * GrandPotentialTimeDerivative integrator) is then exactly conserved by its integral. The
 * axisymmetric factor is included, as in the assembly.
 *
 * @tparam VARS Variables of the problem
 * @param coefficients Coefficients to integrate
 * @param el Finite elements of the blocks (the same for all the blocks)
 * @param Tr Element transformation
 * @param elfun Element dofs of the blocks
 * @return Integral of each coefficient on the element
 */
template <class VARS>
std::vector<double> SystemEnergyNLFormIntegrator<VARS>::coefficient_integrals(
    std::vector<Coefficient>& coefficients, const mfem::Array<const mfem::FiniteElement*>& el,
    mfem::ElementTransformation& Tr, const mfem::Array<const mfem::Vector*>& elfun) {
  MFEM_VERIFY(this->same_finite_elements(el),
              "Error: integrals of coefficients: the variables must share the same finite "
              "element.");
  const mfem::FiniteElement& fe = *el[0];
  const mfem::IntegrationRule& ir = this->integration_rule(fe, Tr);

  std::vector<double> integrals(coefficients.size(), 0.);
  for (std::size_t c = 0; c < coefficients.size(); ++c) {
    this->eval_coefficient_with_dofs(coefficients[c], 0, Base::CoefValue, fe, Tr, ir, elfun,
                                     this->aux_gf_, this->ci_values_);
    for (int q = 0; q < ir.GetNPoints(); ++q) {
      const mfem::IntegrationPoint& ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      double weight = ip.weight * Tr.Weight();
      if (this->isAxisymmetric()) {
        weight *= AxiCylindricalCoefficient().Eval(Tr, ip);
      }
      integrals[c] += this->ci_values_.value(q) * weight;
    }
  }
  return integrals;
}
