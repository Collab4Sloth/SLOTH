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

#include <cstdlib>
#include <string>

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

namespace physics {

/**
 * @brief TEMPORARY switch for the comparison of complete simulations: the factories build the
 * former integrators if the environment variable SLOTH_LEGACY_INTEGRATORS is set to a value other
 * than "0". Read once. To be removed with the former integrators.
 */
inline bool legacy_integrators() {
  static const bool legacy = [] {
    const char* v = std::getenv("SLOTH_LEGACY_INTEGRATORS");
    return v != nullptr && std::string(v) != "0";
  }();
  return legacy;
}

}  // namespace physics
