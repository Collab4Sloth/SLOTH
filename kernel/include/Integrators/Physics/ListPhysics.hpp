/**
 * @file ListPhysics.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief All the physics of the PointIntegrator, included by the factories of the operators
 * @version 0.1
 * @date 2026-12-14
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

#include "Integrators/Physics/Advection.hpp"
#include "Integrators/Physics/AllenCahn.hpp"
#include "Integrators/Physics/Boundary.hpp"
#include "Integrators/Physics/CahnHilliard.hpp"
#include "Integrators/Physics/Diffusion.hpp"
#include "Integrators/Physics/DiffusionFlux.hpp"
#include "Integrators/Physics/Elasticity.hpp"
#include "Integrators/Physics/Heat.hpp"
#include "Integrators/Physics/Melting.hpp"
#include "Integrators/Physics/Projection.hpp"
#include "Integrators/Physics/Source.hpp"
#include "Integrators/Physics/Time.hpp"
