/**
 * @file Coefficients.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Coefficients class used to build and manage a collection of Coefficient
 * @version 0.1
 * @date 2025-11-26
 *
 * @anchor coefficients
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

#include "Coefficients/Coefficients.hpp"

#include <any>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "Coefficients/Coefficient.hpp"
#include "Glossary/Glossary.hpp"

/**
 * @brief Adds a new coefficient to the container.
 *
 * @param coef Coefficient to be added.
 */
void Coefficients::add(Coefficient coef) { this->vect_coefficients_.push_back(std::move(coef)); }

/**
 * @brief Returns the vector of coefficients.
 *
 * @return Vector containing all coefficients.
 */
std::vector<Coefficient> Coefficients::getCoefficients() const { return this->vect_coefficients_; }

/**
 * @brief Returns the number of coefficients.
 *
 * @return Number of stored coefficients.
 */
size_t Coefficients::size() const noexcept { return this->vect_coefficients_.size(); }

/**
 * @brief Returns the i-th coefficient.
 *
 * @param i Index of the coefficient.
 * @return Reference to the i-th coefficient.
 *
 * @throws std::out_of_range if i is out of bounds.
 */
Coefficient& Coefficients::operator[](size_t i) {
  if (i >= this->vect_coefficients_.size()) throw std::out_of_range("Index out of range");
  return this->vect_coefficients_[i];
}

/**
 * @brief Returns the i-th coefficient.
 *
 * @param i Index of the coefficient.
 * @return Reference to the i-th coefficient.
 *
 * @throws std::out_of_range if i is out of bounds.
 */
const Coefficient& Coefficients::operator[](size_t i) const {
  if (i >= this->vect_coefficients_.size()) throw std::out_of_range("Index out of range");
  return this->vect_coefficients_[i];
}

/**
 * @brief Returns the glossary types of the coefficients, in the same order.
 *
 * @return Vector of glossary types.
 */
std::vector<GlossaryType> Coefficients::get_types() const {
  std::vector<GlossaryType> types;
  types.reserve(this->vect_coefficients_.size());
  for (const auto& coef : this->vect_coefficients_) {
    types.push_back(coef.get_type());
  }
  return types;
}

/**
 * @brief Set the time value to each coefficients
 *
 */
void Coefficients::set_time(double time) {
  for (auto& coef : this->vect_coefficients_) {
    coef.set_time(time);
  }
}

/**
 * @brief Set the time step of the current step for all the coefficients
 * (see FunctionCoefficient::set_time_step)
 */
void Coefficients::set_time_step(double dt) {
  for (auto& coef : this->vect_coefficients_) {
    coef.set_time_step(dt);
  }
}
