/**
 * @file SystemEnergyNLFormIntegrator.hpp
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
#include <optional>
#include <vector>

#include "Coefficients/Coefficient.hpp"
#include "Coefficients/CoefficientAtPoints.hpp"
#include "Coefficients/Coefficients.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Quantities integrated on the elements for the outputs: energies of the system (FreeEnergy
 * and GradientEnergy of block 0) and integrals of coefficients. It is not added to the nonlinear
 * forms: it has no residual and no Jacobian.
 *
 * @tparam VARS Variables
 */
template <class VARS>
class SystemEnergyNLFormIntegrator : public SlothNLFormIntegrator<VARS> {
 public:
  /**
   * @param geometry Geometry of the problem
   * @param u Current values of the variables
   * @param params Parameters of the operator
   * @param auxvars Auxiliary variables (their current values are used)
   * @param coefficients Coefficients of the operator
   */
  SystemEnergyNLFormIntegrator(Geometry geometry, const std::vector<mfem::ParGridFunction>& u,
                               const Parameters& params, std::vector<VARS*> auxvars,
                               const std::vector<Coefficients>& coefficients)
      : SlothNLFormIntegrator<VARS>(geometry, 0., u, {}, params, auxvars, coefficients) {
    this->integrator_name_ = "SystemEnergyNLFormIntegrator";
  }

  void init() override {}

  /// Energies of the system on an element (see system_energies)
  struct SystemEnergies {
    double density = 0.;    ///< integral of the free energy density
    double interface = 0.;  ///< twice the integral of the gradient terms
  };
  bool prepare_system_energies();
  bool has_interface_energy() const;
  SystemEnergies system_energies(const mfem::Array<const mfem::FiniteElement*>& el,
                                 mfem::ElementTransformation& Tr,
                                 const mfem::Array<const mfem::Vector*>& elfun);
  std::vector<double> coefficient_integrals(std::vector<Coefficient>& coefficients,
                                            const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun);

 protected:
  using Base = SlothNLFormIntegrator<VARS>;

  void get_coefficients() override {}

  void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& /*el*/,
                             mfem::ElementTransformation& /*Tr*/,
                             const mfem::Array<const mfem::Vector*>& /*elfun*/,
                             const mfem::Array<mfem::Vector*>& /*elvect*/) override {
    MFEM_ABORT("SystemEnergyNLFormIntegrator: no residual, energies of the system only.");
  }

  void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& /*el*/,
                           mfem::ElementTransformation& /*Tr*/,
                           const mfem::Array<const mfem::Vector*>& /*elfun*/,
                           const mfem::Array2D<mfem::DenseMatrix*>& /*elmat*/) override {
    MFEM_ABORT("SystemEnergyNLFormIntegrator: no Jacobian, energies of the system only.");
  }

 private:
  // Energies of the system (see system_energies)
  std::optional<Coefficient> system_free_energy_;      ///< FreeEnergy of block 0
  std::optional<Coefficient> system_gradient_energy_;  ///< GradientEnergy of block 0, if given
  CoefficientAtPoints se_free_energy_;                 ///< free energy at the points
  CoefficientAtPoints ci_values_;      ///< coefficient at the points (see coefficient_integrals)
  std::vector<mfem::Vector> se_dofs_;  ///< element dofs of the blocks
  mfem::Vector se_values_, se_gradients_, se_aux_values_, se_aux_gradients_, se_coordinates_;
  mfem::Vector se_zero_gradients_, se_zero_aux_gradients_, se_F_, se_F0_;
  mfem::DenseMatrix se_points_;  ///< physical coordinates of the points (dim x nip)

  void classic_system_energies(const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                               const mfem::IntegrationRule& ir,
                               const mfem::Array<const mfem::Vector*>& elfun, double& density,
                               double& interface);
  void variational_system_energies(const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                                   const mfem::IntegrationRule& ir, double& density,
                                   double& interface);
};

#include "Integrators/SystemEnergyNLFormIntegrator.tpp"
