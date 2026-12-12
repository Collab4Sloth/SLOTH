/**
 * @file LatentHeatNLFormIntegrator.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Latent heat contribution for heat transfer equation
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
#include <optional>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "Coefficients/SlothBaseCoefficient.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Integrators/Terms/HeatTerms.hpp"
#include "MAToolsProfiling/MATimersAPI.hxx"
#include "Parameters/Parameter.hpp"
#include "Parameters/Parameters.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Latent heat contribution for heat transfer equations, with the phase field phi as an
 * auxiliary variable (symbol "phi"), in one of two forms:
 * - dissipative (Mobility coefficient M): (1/M) (dphi/dt)^2,
 * - linear (LatentHeat coefficient L): L dphi/dt.
 * dphi/dt = (phi - phi_old) / dt, with the physical time step.
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 */
template <class VARS>
class LatentHeatNLFormIntegrator : public SlothNLFormIntegrator<VARS> {
 private:
  /// Base class of the nonlinear integrators of SLOTH
  using SlothNLBase = SlothNLFormIntegrator<VARS>;

  int phase_field_index_;

  std::list<GlossaryType> expected_list_{GlossaryType::Mobility};
  /// Expected coefficients of the linear form L dphi/dt
  std::list<GlossaryType> expected_linear_list_{GlossaryType::LatentHeat};
  bool linear_ = false;  ///< linear form L dphi/dt (LatentHeat coefficient given)

  /// Mobility at the integration points of the current element (see
  /// SlothNLFormIntegrator::eval_coefficient_at_points)
  CoefficientAtPoints mobility_at_points_;
  /// Latent heat L at the integration points of the current element (linear form)
  CoefficientAtPoints latent_at_points_;
  /// dphi/dt (linear form) or dissipative heat (dissipative form) at the integration points of
  /// the current element (see aux_quantities_at_points)
  std::vector<double> dphi_dt_, heat_;
  mfem::Vector shape_;  ///< work vector: shape functions at a point

  void aux_quantities_at_points(
      const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
      const mfem::IntegrationRule& ir, const mfem::Array<const mfem::Vector*>& elfun,
      const std::optional<typename SlothNLBase::ElementValues>& prepared);

 protected:
  Coefficients mobility;
  Coefficients latent_heat;  ///< latent heat L of the linear form
  /// Auxiliary fields at the current then at the previous time step:
  /// [aux_0..aux_{n-1}, aux_old_0..aux_old_{n-1}] (order expected by get_latent_heat_at_ip)
  std::vector<mfem::ParGridFunction> vaux_gf_;

  double get_latent_heat_at_ip(const double mobility, const std::span<const double>& aux_values);
  double phase_field_time_derivative(const std::span<const double>& aux_values) const;

  void get_coefficients() override;

  virtual void check_variables_consistency();

 public:
  LatentHeatNLFormIntegrator(Geometry geometry, const double time_step,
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

#include "Integrators/LatentHeatNLFormIntegrator.tpp"
