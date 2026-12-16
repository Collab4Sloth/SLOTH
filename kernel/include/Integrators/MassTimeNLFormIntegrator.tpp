/**
 * @file MassTimeNLFormIntegrator.tpp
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
 * @brief Construct a new MassTimeNLFormIntegrator object.
 *
 * @remark No expected coefficient: the susceptibility is optional.
 *
 * @tparam VARS Template parameter defining the variables used
 *              in the integrator.
 *
 * @param u_old        Vector of previous-time-step solution fields.
 * @param params       Parameters that can be used with the integrator.
 * @param auxvars      Auxiliary variables required by the integrator.
 * @param coefficients List of coefficients defining material properties.
 *
 */
template <class VARS>
MassTimeNLFormIntegrator<VARS>::MassTimeNLFormIntegrator(
    Geometry geometry, const double time_step, const std::vector<mfem::ParGridFunction> u_old,
    const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
    std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients)
    : TimeNLFormIntegrator<VARS>(geometry, time_step, u_old, aux_old, params, auxvars,
                                 coefficients) {
  this->integrator_name_ = "MassTime";
}

/**
 * @brief Retrieve and store the coefficients required by the MassTimeNLFormIntegrator integrator.
 *
 * - 'coefficient_A' stores the susceptibility (Glossary::Susceptibility) if provided, one
 * otherwise,
 * - 'coefficient_B' is equal to one.
 *
 * @remark The susceptibility may depend on the solved variable and on the auxiliary variables: its
 * derivative is taken into account in the Jacobian by TimeNLFormIntegrator.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 *
 */
template <class VARS>
void MassTimeNLFormIntegrator<VARS>::get_coefficients() {
  for (unsigned int i = 0; i < this->nb_blk_; i++) {
    auto chi = this->get_coefficient(i, GlossaryType::Susceptibility, 0);
    this->coefficient_A.add(chi.has_value() ? *chi : Coefficient(Glossary::Default, 1.0));
    this->coefficient_B.add(Coefficient(Glossary::Default, 1.0));
  }
}
