/**
 * @file MassTimeNLFormIntegrator.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @brief VF of the time derivative of a conserved species with a capacity coefficient
 * @version 0.1
 * @date 2026-12-09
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
#include <vector>

#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Integrators/TimeNLFormIntegrator.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Class dedicated to the VF of the time derivative of a conserved species,
 *        chi(u, aux) du/dt, with chi the susceptibility (d rho / d u).
 *
 * @remark The susceptibility (Glossary::Susceptibility) is optional and equal to one by default.
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 */
template <class VARS>
class MassTimeNLFormIntegrator : public TimeNLFormIntegrator<VARS> {
 protected:
  void get_coefficients() override;

 public:
  MassTimeNLFormIntegrator(Geometry geometry, const double time_step,
                           const std::vector<mfem::ParGridFunction> u_old,
                           const std::vector<mfem::ParGridFunction>& aux_old,
                           const Parameters& params, std::vector<VARS*> auxvars,
                           const std::vector<Coefficients>& coefficients);
  virtual ~MassTimeNLFormIntegrator() = default;
};

#include "Integrators/MassTimeNLFormIntegrator.tpp"
