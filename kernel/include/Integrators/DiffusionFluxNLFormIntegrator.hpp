/**
 * @file DiffusionFluxNLFormIntegrator.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief inter-diffusion integrator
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

#include <list>
#include <memory>
#include <span>
#include <utility>
#include <vector>

#include "Coefficients/SlothBaseCoefficient.hpp"
#include "Integrators/SlothGridFunction.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Integrators/Terms/DiffusionTerms.hpp"
#include "Options/Options.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief  Class dedicated to the VF of an inter-diffusion equation
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 */
template <class VARS>
class DiffusionFluxNLFormIntegrator : public SlothNLFormIntegrator<VARS> {
 private:
  /// Base class of the nonlinear integrators of SLOTH
  using SlothNLBase = SlothNLFormIntegrator<VARS>;

  /// Diffusion coefficient at the integration points of the current element (see
  /// SlothNLFormIntegrator::eval_coefficient_at_points)
  CoefficientAtPoints diffusion_at_points_;
  void add_diffusion_flux(mfem::ElementTransformation& Tr, const int nElement,
                          const mfem::IntegrationPoint& ip, const int dim);

 protected:
  mfem::Vector Flux_;
  mfem::Vector uold_dofs_;  ///< work vector: element dofs of u_old
  /// Physical gradients of the shape functions at the current point of extra_flux_at_points
  mfem::DenseMatrix gradPsi;
  /// Flux of the child classes at the integration points of the current element: [q dim + d]
  std::vector<double> extra_flux_;
  void extra_flux_at_points(const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                            const mfem::IntegrationRule& ir);

  std::list<GlossaryType> expected_list_;
  Coefficients stab_diffusion;

  std::vector<SlothGridFunction> sloth_u_old_;
  std::vector<mfem::ParGridFunction> vaux_gf_;
  virtual void get_parameters() {}

  virtual std::vector<mfem::Vector> get_flux_gradient(mfem::ElementTransformation& Tr,
                                                      const int nElement,
                                                      const mfem::IntegrationPoint& ip,
                                                      const int dim) = 0;
  virtual std::vector<double> get_flux_coefficient(const int nElement,
                                                   const mfem::IntegrationPoint& ip) = 0;
  void get_coefficients() override;

 public:
  void init() override;
  DiffusionFluxNLFormIntegrator(Geometry geometry, const double time_step,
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
                           const mfem::Array2D<mfem::DenseMatrix*>& elmat) override;
};

#include "Integrators/DiffusionFluxNLFormIntegrator.tpp"
