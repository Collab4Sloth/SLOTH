/**
 * @file ElasticEnergyNLFormIntegrator.hpp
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
#include <list>
#include <vector>

#include "Coefficients/SlothBaseCoefficient.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Parameters/Parameters.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Nodal (lumped L2) projection q of a mechanical quantity q(u) of a displacement field
 *
 * Parameter "quantity":
 *   "energy" (default): tensile elastic energy density psi^+ (parameter "elastic_split"),
 *     no split:       psi^+ = psi_e = lambda / 2 tr(eps)^2 + mu eps:eps,
 *     spectral split: psi^+ = lambda / 2 <tr eps>_+^2 + mu sum_a <eps_a>_+^2  (Miehe et al. 2010);
 *   "hydrostatic_stress": sigma_h = tr(sigma) / 3 = (lambda + 2 mu / 3) tr(eps);
 *
 * eps = sym(grad u), eps_a its principal strains, <x>_+ = max(x, 0); plane strain in 2D
 * (eps_zz = 0, which contributes neither to the trace nor to the principal strains).
 *
 * u being given by auxiliary variables whose additional information is "ux", "uy" (and "uz" in
 * 3D), defined on the same finite element space as the unknown q. Residual (one block):
 *
 *   R_a = integral of (q_a - q(u)) w_a,
 *
 * the mass being lumped: q_a is a weighted average of q(u) around node a (no overshoot near a
 * crack or an interface). Jacobian: lumped mass matrix.
 *
 * Hybrid model (Ambati et al. 2015): the mechanics is degraded isotropically by g(d) (degraded
 * LameFirstParameter and ShearModulus of the LinearElasticity integrator), the split only
 * selects the energy that drives the damage.
 *
 * Coefficients: LameFirstParameter (lambda) and ShearModulus (mu), not degraded by the damage.
 * Parameter "elastic_split": "none" (default) or "spectral" (energy only).
 * Cartesian geometry only.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
class ElasticEnergyNLFormIntegrator : public SlothNLFormIntegrator<VARS> {
 private:
  std::list<GlossaryType> expected_list_{GlossaryType::LameFirstParameter,
                                         GlossaryType::ShearModulus};
  mfem::DenseMatrix gradPsi_;
  mfem::DenseMatrix gradU_;
  mfem::Vector Psi_, grad_comp_;
  std::vector<int> u_index_;  ///< indices of ux, uy (, uz) among the auxiliary variables
  bool spectral_ = false;     ///< spectral split of the energy
  bool hydrostatic_ = false;  ///< projected quantity: hydrostatic stress
  mfem::DenseMatrix eps_;     ///< strain (dim x dim)
  mfem::DenseMatrix eigvec_;  ///< principal directions (not used)

  void find_displacement_variables(const int dim);
  double energy_at_ip(mfem::ElementTransformation& Tr, const int dim, const double lambda,
                      const double mu);

 protected:
  Coefficients lambda_;
  Coefficients mu_;
  std::vector<mfem::ParGridFunction> vaux_gf_;

  void get_coefficients() override;

 public:
  void init() override;
  ElasticEnergyNLFormIntegrator(Geometry geometry, const double time_step,
                                const std::vector<mfem::ParGridFunction>& u_old,
                                const std::vector<mfem::ParGridFunction>& aux_old,
                                const Parameters& params, std::vector<VARS*> auxvars,
                                const std::vector<Coefficients>& coefficients);

  void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el,
                             mfem::ElementTransformation& Tr,
                             const mfem::Array<const mfem::Vector*>& elfun,
                             const mfem::Array<mfem::Vector*>& elvect) override;

  void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                           mfem::ElementTransformation& Tr,
                           const mfem::Array<const mfem::Vector*>& elfun,
                           const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;
};

#include "Integrators/ElasticEnergyNLFormIntegrator.tpp"
