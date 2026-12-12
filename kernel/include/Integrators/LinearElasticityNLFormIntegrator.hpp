/**
 * @file LinearElasticityNLFormIntegrator.hpp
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
#include <list>
#include <vector>

#include "Coefficients/SlothBaseCoefficient.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Integrators/Terms/ElasticityTerms.hpp"
#include "Parameters/Parameters.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Class dedicated to the VF of the linear elasticity equations
 *
 * The displacement u is split into DIM scalar variables (u_x, u_y[, u_z]), all defined on the
 * same scalar finite element space: block i holds the component u_i. Residual of block i:
 *
 *   R_i(psi) = integral of sigma_ij d_j psi,
 *   sigma = lambda tr(eps) I + 2 mu eps,  eps = (grad u + grad u^T) / 2.
 *
 * Jacobian block (i, k):
 *
 *   dR_i/du_k = integral of [lambda d_i psi_a d_k psi_b
 *                            + mu (delta_ik grad psi_a . grad psi_b + d_k psi_a d_i psi_b)].
 *
 * Coefficients: LameFirstParameter (lambda) and ShearModulus (mu), given for each block. They
 * are read on block 0 and may depend on the coordinates, the time and auxiliary variables;
 * their derivatives with respect to the displacement are not taken into account.
 * Tractions are imposed with Neumann coefficients on each component (sigma.n = g).
 * Cartesian geometry only.
 *
 * @tparam VARS
 */
template <class VARS>
class LinearElasticityNLFormIntegrator : public SlothNLFormIntegrator<VARS> {
 private:
  std::list<GlossaryType> expected_list_{GlossaryType::LameFirstParameter,
                                         GlossaryType::ShearModulus};

  void check_blocks(const int nb_blocks, const int dim) const;
  /// Lame parameters at the integration points of the current element (see lame_at_points)
  std::vector<double> lambda_at_points_, mu_at_points_;
  mfem::Vector shape_;  ///< work vector: shape functions at a point
  void lame_at_points(const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                      const mfem::IntegrationRule& ir,
                      const mfem::Array<const mfem::Vector*>& elfun);

 protected:
  Coefficients lambda_;
  Coefficients mu_;
  std::vector<mfem::ParGridFunction> vaux_gf_;

  void get_coefficients() override;

 public:
  void init() override;
  LinearElasticityNLFormIntegrator(Geometry geometry, const double time_step,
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

#include "Integrators/LinearElasticityNLFormIntegrator.tpp"
