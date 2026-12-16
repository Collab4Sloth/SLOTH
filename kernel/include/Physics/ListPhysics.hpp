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

#include "Physics/Advection.hpp"
#include "Physics/AllenCahn.hpp"
#include "Physics/Boundary.hpp"
#include "Physics/CahnHilliard.hpp"
#include "Physics/Diffusion.hpp"
#include "Physics/DiffusionFlux.hpp"
#include "Physics/Elasticity.hpp"
#include "Physics/Heat.hpp"
#include "Physics/Melting.hpp"
#include "Physics/Projection.hpp"
#include "Physics/Source.hpp"
#include "Physics/Time.hpp"
