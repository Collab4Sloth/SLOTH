/**
 * @file Glossary.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Pre-defined quantities of the Glossary from their names
 * @version 0.1
 * @date 2026-12-05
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

#include "Glossary/Glossary.hpp"

#include <string>

#include "Utils/Utils.hpp"

GlossaryQuantity Glossary::from(const std::string& name) {
  static PhaseFieldPrivate::mmap<GlossaryQuantity> m{
      {"PhaseField", PhaseField},
      {"MoleNumber", MoleNumber},
      {"MoleFraction", MoleFraction},
      {"SiteFraction", SiteFraction},
      {"Thickness", Thickness},
      {"Mobility", Mobility},
      {"InterDiffusionMobility", InterDiffusionMobility},
      {"Diffusivity", Diffusivity},
      {"ChemicalPotential", ChemicalPotential},
      {"Concentration", Concentration},
      {"SurfaceTension", SurfaceTension},
      {"Capillary", Capillary},
      {"Temperature", Temperature},
      {"Pressure", Pressure},
      {"MolarGibbsEnergy", MolarGibbsEnergy},
      {"GibbsEnergy", GibbsEnergy},
      {"MolarEnthalpy", MolarEnthalpy},
      {"Enthalpy", Enthalpy},
      {"InterpolationFunction", InterpolationFunction},
      {"Nucleus", Nucleus},
      {"DrivingForce", DrivingForce},
      {"FreeEnergy", FreeEnergy},
      {"GradEnergy", GradEnergy},
      {"Conductivity", Conductivity},
      {"Cp", Cp},
      {"Cpm", Cpm},
      {"Neumann", Neumann},
      {"Robin_a", Robin_a},
      {"Robin_b", Robin_b},
      {"Dirichlet", Dirichlet},
      {"SourceTerm", SourceTerm},
      {"Velocity_X", Velocity_X},
      {"Velocity_Y", Velocity_Y},
      {"Velocity_Z", Velocity_Z},
      {"VelocityPrefactor", VelocityPrefactor},
      {"Inflow", Inflow},
      {"LatentHeat", LatentHeat},
      {"Density", Density},
      {"Susceptibility", Susceptibility},
      {"RelaxationTime", RelaxationTime},
      {"Displacement_X", Displacement_X},
      {"Displacement_Y", Displacement_Y},
      {"Displacement_Z", Displacement_Z},
      {"LameFirstParameter", LameFirstParameter},
      {"ShearModulus", ShearModulus},
      {"ElasticEnergyDensity", ElasticEnergyDensity},
      {"MPI", MPI},
      {"Coordinate", Coordinate},
      {"Default", Default},
      {"ExplicitTime_A", ExplicitTime_A},
      {"ExplicitTime_B", ExplicitTime_B}};
  return m.find("Glossary", name);
}
