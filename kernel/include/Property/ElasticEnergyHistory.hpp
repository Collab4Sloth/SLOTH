/**
 * @file ElasticEnergyHistory.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief History of the elastic energy density (phase-field fracture): H = max(H, psi)
 * @version 0.1
 * @date 2026-11-04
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
#include <functional>
#include <string>
#include <tuple>
#include <vector>

#include "Parameters/Parameters.hpp"
#include "Property/PropertyBase.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief History of the elastic energy density, at the nodes: H = max(H, psi).
 *
 * Output (primary variable of the property problem): H, additional information "H". Its value
 * before the computation is the history of the previous time steps.
 * Input (auxiliary variable): psi, additional information "psi" (e.g. computed by the
 * ElasticEnergy integrator).
 * H never decreases: irreversibility of the damage driven by H.
 */
class ElasticEnergyHistory : public PropertyBase {
 protected:
  void check_variables_consistency(
      std::vector<std::tuple<std::vector<std::string>, std::reference_wrapper<mfem::Vector>>>&
          output_system,
      std::vector<std::tuple<std::vector<std::string>, mfem::Vector>> input_system) override;

  void get_property(
      std::vector<std::tuple<std::vector<std::string>, std::reference_wrapper<mfem::Vector>>>&
          output_system,
      std::vector<std::tuple<std::vector<std::string>, mfem::Vector>> input_system) override;

 public:
  explicit ElasticEnergyHistory(const Parameters& params);
};
