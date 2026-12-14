/**
 * @file ListIntegrators.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief List of  header files contained in the Integrators directory
 * @version 0.1
 * @date 2026-03-21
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

#include "Integrators/AdvectionBoundaryCHNLFormIntegrator.hpp"
#include "Integrators/AdvectionBoundaryNLFormIntegrator.hpp"
#include "Integrators/AdvectionNLFormIntegrator.hpp"
#include "Integrators/AllenCahnNLFormIntegrator.hpp"
#include "Integrators/BlockAllenCahnNLFormIntegrator.hpp"
#include "Integrators/CahnHilliardNLFormIntegrator.hpp"
#include "Integrators/ElasticEnergyNLFormIntegrator.hpp"
#include "Integrators/FickNLFormIntegrator.hpp"
#include "Integrators/FourierNLFormIntegrator.hpp"
#include "Integrators/HeatTimeNLFormIntegrator.hpp"
#include "Integrators/MassTimeNLFormIntegrator.hpp"
#include "Integrators/GrandPotentialTimeNLFormIntegrator.hpp"
#include "Integrators/RelaxationTimeNLFormIntegrator.hpp"
#include "Integrators/LatentHeatNLFormIntegrator.hpp"
#include "Integrators/LinearElasticityNLFormIntegrator.hpp"
#include "Integrators/MassDiffusionFluxNLFormIntegrator.hpp"
#include "Integrators/MeltingCalphadNLFormIntegrator.hpp"
#include "Integrators/MeltingConstantNLFormIntegrator.hpp"
#include "Integrators/MeltingTemperatureNLFormIntegrator.hpp"
#include "Integrators/NeumannNLFormIntegrator.hpp"
#include "Integrators/PhaseChangeSourceNLFormIntegrator.hpp"
#include "Integrators/RobinNLFormIntegrator.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Integrators/SourceTermNLFormIntegrator.hpp"
#include "Integrators/SystemEnergyNLFormIntegrator.hpp"
#include "Integrators/SplitAdvectionNLFormIntegrator.hpp"
#include "Integrators/TimeCHNLFormIntegrator.hpp"
#include "Integrators/TimeNLFormIntegrator.hpp"
