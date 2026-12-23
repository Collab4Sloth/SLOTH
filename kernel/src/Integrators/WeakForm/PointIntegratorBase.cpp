/**
 * @file PointIntegratorBase.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Coefficient of a block, looked up in the data of an integrator
 * @version 0.1
 * @date 2026-12-23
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
#include "Integrators/WeakForm/PointIntegratorBase.hpp"

#include <cstddef>
#include <vector>

namespace weak_form {

/**
 * @brief Coefficient of a block, given its type and its identifier.
 *
 * @param coefficients Coefficients of each block
 * @param block Block
 * @param type Type of the coefficient
 * @param id Identifier of the coefficient
 * @return Address of the coefficient, nullptr if not given
 */
const ::Coefficient* find_coefficient(const std::vector<Coefficients>& coefficients,
                                      const int block, const GlossaryType type,
                                      const unsigned int id) {
  if (block < 0 || static_cast<std::size_t>(block) >= coefficients.size()) return nullptr;
  const Coefficients& c = coefficients[static_cast<std::size_t>(block)];
  for (std::size_t i = 0; i < c.size(); ++i) {
    if (c[i].get_type() == type && c[i].get_id() == id) return &c[i];
  }
  return nullptr;
}

}  // namespace weak_form
