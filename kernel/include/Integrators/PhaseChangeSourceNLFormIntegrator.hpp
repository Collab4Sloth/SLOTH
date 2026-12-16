/**
 * @file PhaseChangeSourceNLFormIntegrator.hpp
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @brief Contribution of a phase change to the conservation equation of a species solved in terms
 *        of its chemical potential.
 * @version 0.2
 * @date 2026-07-26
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
#include <cstddef>
#include <list>
#include <span>
#include <vector>

#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Phase-change contribution to a conservation equation written in chemical potential
 * (grand potential formalism).
 *
 * For each block i, with the density rho_i (coefficient of type Density, ID 0) and the auxiliary
 * variables eta (order parameters):
 *   R_i  = ( [rho_i(u, eta^{n+1}) - rho_i(u, eta^n)] / dt, psi_i )
 *   J_ij = ( [d rho_i/du_j(u, eta^{n+1}) - d rho_i/du_j(u, eta^n)] / dt phi_j, psi_i )
 * dt being the physical time step.
 *
 * u is selected by the scheme of the density coefficient (see SlothNLFormIntegrator::
 * eval_coefficient): u^{n+1} if implicit, u^n if explicit. With an explicit density, the sum of
 * this term and of the time derivative chi(eta^{n+1}) (u^{n+1} - u^n) / dt reduces, for a density
 * linear in u (rho = chi(eta) u + c(eta)), to [rho(u^{n+1}, eta^{n+1}) - rho(u^n, eta^n)] / dt:
 * the species inventory is conserved exactly. The Jacobian is then zero and is not assembled.
 *
 * @remark The auxiliary variables must be the same at both time levels (same number and order).
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
class PhaseChangeSourceNLFormIntegrator : public SlothNLFormIntegrator<VARS> {
 private:
  std::list<GlossaryType> expected_list_{GlossaryType::Density};

  // Work arrays reused across elements and integration points
  std::vector<mfem::Vector> shape_;       ///< shape functions of each block at ip
  std::vector<mfem::Vector> u_old_dofs_;  ///< local dofs of u_old for each block
  std::vector<double> u_values_;          ///< [u_0..u_{n-1}, u_old_0..u_old_{n-1}] at ip
  std::vector<double> aux_values_;        ///< [aux^{n+1}, aux^n] at ip

  void prepare_element(const mfem::Array<const mfem::FiniteElement*>& el,
                       mfem::ElementTransformation& Tr);

  double evaluate_at_ip(const mfem::Array<const mfem::FiniteElement*>& el,
                        const mfem::Array<const mfem::Vector*>& elfun,
                        mfem::ElementTransformation& Tr, const mfem::IntegrationPoint& ip);

  static const mfem::IntegrationRule& get_integration_rule(
      const mfem::Array<const mfem::FiniteElement*>& el, const mfem::ElementTransformation& Tr);

 protected:
  Coefficients density_;              ///< one density per block (positional)
  std::vector<bool> has_derivative_;  ///< per block: d rho/du may be non-zero
  bool any_derivative_{false};        ///< at least one block has a non-zero Jacobian
  std::size_t nb_aux_{0};             ///< number of auxiliary variables at one time level

  /// Auxiliary fields at the current then at the previous time step: [aux^{n+1}, aux^n]
  std::vector<mfem::ParGridFunction> vaux_gf_;

  void get_coefficients() override;

  virtual double get_rate_at_ip(unsigned int blk, const std::span<const double>& values,
                                const std::span<const double>& aux_values,
                                const std::span<const double>& aux_old_values);

  virtual double get_rate_derivative_at_ip(unsigned int blk, unsigned int jblk,
                                           const std::span<const double>& values,
                                           const std::span<const double>& aux_values,
                                           const std::span<const double>& aux_old_values);

 public:
  PhaseChangeSourceNLFormIntegrator(Geometry geometry, const double time_step,
                                    const std::vector<mfem::ParGridFunction>& u_old,
                                    const std::vector<mfem::ParGridFunction>& aux_old,
                                    const Parameters& params, std::vector<VARS*> auxvars,
                                    const std::vector<Coefficients>& coefficients);

  void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el,
                             mfem::ElementTransformation& Tr,
                             const mfem::Array<const mfem::Vector*>& elfun,
                             const mfem::Array<mfem::Vector*>& elvec) override;

  void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                           mfem::ElementTransformation& Tr,
                           const mfem::Array<const mfem::Vector*>& elfun,
                           const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;
  void init() override;
};

#include "Integrators/PhaseChangeSourceNLFormIntegrator.tpp"
