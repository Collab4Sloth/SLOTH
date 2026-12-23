/**
 * @file Vocabulary.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Vocabulary of the physics files: the composition of the systems (namespace weak_form)
 * made visible in the namespace physics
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

#include "Glossary/Glossary.hpp"
#include "Integrators/WeakForm/PointIntegrator.hpp"

namespace physics {
// The using-directive makes the names of weak_form visible as if declared in the global
// namespace, where they may collide with SLOTH classes; the using-declarations below declare
// those names in physics, which hides the SLOTH classes inside physics.
using namespace weak_form;     // NOLINT [vocabulary of the composition, inside physics only]
using weak_form::Coefficient;  // hides the SLOTH class ::Coefficient
}  // namespace physics
