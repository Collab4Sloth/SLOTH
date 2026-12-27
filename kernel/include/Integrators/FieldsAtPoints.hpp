/**
 * @file FieldsAtPoints.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Values and physical gradients of scalar fields at the integration points of an element
 * @version 0.1
 * @date 2026-11-22
 *
 * Copyright CEA (C) 2026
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

#include "Integrators/ElementGeometry.hpp"
#include "Integrators/ReferenceShapes.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

void fields_at_points(const ReferenceShapes& reference, const ElementGeometry& geometry,
                      const std::vector<mfem::Vector>& element_dofs, mfem::Vector& values,
                      mfem::Vector* gradients);
