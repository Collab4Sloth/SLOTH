/**
 * @file IntegratorsOptions.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Options for Integrators
 * @version 0.1
 * @date 2025-12-12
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

#include "Options/IntegratorsOptions.hpp"

#include <string>

#include "Utils/Utils.hpp"

//////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////

Integrators::value Integrators::from(const std::string& v) {
  static PhaseFieldPrivate::mmap<Integrators::value> m{
      {"TimeDerivative", Integrators::TimeDerivative},
      {"HeatTimeDerivative", Integrators::HeatTimeDerivative},
      {"MassTimeDerivative", Integrators::MassTimeDerivative},
      {"GrandPotentialTimeDerivative", Integrators::GrandPotentialTimeDerivative},
      {"SplitTimeDerivative", Integrators::SplitTimeDerivative},
      {"RelaxationTimeDerivative", Integrators::RelaxationTimeDerivative},
      {"Fick", Integrators::Fick},
      {"Fourier", Integrators::Fourier},
      {"CahnHilliard", Integrators::CahnHilliard},
      {"AllenCahn", Integrators::AllenCahn},
      {"SplitAllenCahn", Integrators::SplitAllenCahn},
      {"MeltingTemperature", Integrators::MeltingTemperature},
      {"MeltingCalphad", Integrators::MeltingCalphad},
      {"MeltingConstant", Integrators::MeltingConstant},
      {"MassFlux", Integrators::MassFlux},
      {"LatentHeat", Integrators::LatentHeat},
      {"PhaseChangeSource", Integrators::PhaseChangeSource},
      {"Neumann", Integrators::Neumann},
      {"Robin", Integrators::Robin},
      {"SourceTerm", Integrators::SourceTerm},
      {"Advection", Integrators::Advection},
      {"SplitAdvection", Integrators::SplitAdvection},
      {"AdvectionBoundary", Integrators::AdvectionBoundary},
      {"AdvectionBoundaryCH", Integrators::AdvectionBoundaryCH},
      {"LinearElasticity", Integrators::LinearElasticity},
      {"ElasticEnergy", Integrators::ElasticEnergy}};
  return m.find("Integrators", v);
}
