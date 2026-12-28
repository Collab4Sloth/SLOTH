/**
 * @file ElasticEnergyHistory.cpp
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
#include "Property/ElasticEnergyHistory.hpp"

#include <algorithm>
#include <functional>
#include <string>
#include <tuple>
#include <vector>

#include "Utils/Utils.hpp"

/**
 * @brief Construct a new ElasticEnergyHistory::ElasticEnergyHistory object
 *
 * @param params Parameters of the property (no specific parameter)
 */
ElasticEnergyHistory::ElasticEnergyHistory(const Parameters& params) : PropertyBase(params) {}

namespace {
/**
 * @brief Check the symbol of a variable
 *
 * @param infos Additional information of the variable
 * @param symbol Expected symbol, in lower case
 * @return true if the last additional information of the variable is `symbol` (case insensitive)
 */
bool has_symbol(const std::vector<std::string>& infos, const std::string& symbol) {
  return !infos.empty() && toLowerCase(infos.back()) == symbol;
}
}  // namespace

/**
 * @brief Check the consistency of the inputs and outputs of the property problem.
 *
 * @details One output is expected, the history H (additional information "H"), and at least one
 * input, the elastic energy density psi (additional information "psi").
 *
 * @param output_system The outputs of the property problem (primary variable H).
 * @param input_system  The inputs of the property problem (auxiliary variables, including psi).
 */
void ElasticEnergyHistory::check_variables_consistency(
    std::vector<std::tuple<std::vector<std::string>, std::reference_wrapper<mfem::Vector>>>&
        output_system,
    std::vector<std::tuple<std::vector<std::string>, mfem::Vector>> input_system) {
  MFEM_VERIFY(output_system.size() == 1 && has_symbol(std::get<0>(output_system[0]), "h"),
              "ElasticEnergyHistory: one primary variable is expected, with the additional "
              "information 'H'. Please check your data.");
  const auto has_psi = std::ranges::any_of(
      input_system, [](const auto& input) { return has_symbol(std::get<0>(input), "psi"); });
  MFEM_VERIFY(has_psi,
              "ElasticEnergyHistory: an auxiliary variable with the additional information "
              "'psi' is expected. Please check your data.");
}

/**
 * @brief Update the history of the elastic energy density: H = max(H, psi), dof by dof.
 *
 * @details The value of H before the update is the history of the previous time steps (or the
 * initial history). H never decreases, which makes the damage driven by H irreversible.
 *
 * @param output_system The outputs of the property problem: H, updated in place.
 * @param input_system  The inputs of the property problem: psi, defined on the same finite element
 * space as H.
 */
void ElasticEnergyHistory::get_property(
    std::vector<std::tuple<std::vector<std::string>, std::reference_wrapper<mfem::Vector>>>&
        output_system,
    std::vector<std::tuple<std::vector<std::string>, mfem::Vector>> input_system) {
  mfem::Vector& history = std::get<1>(output_system[0]).get();
  for (const auto& [infos, psi] : input_system) {
    if (!has_symbol(infos, "psi")) continue;
    MFEM_VERIFY(psi.Size() == history.Size(),
                "ElasticEnergyHistory: psi and H must be defined on the same finite element "
                "space.");
    // Loop on the host: the values are copied from the device if needed
    const mfem::real_t* h_psi = psi.HostRead();
    mfem::real_t* h_history = history.HostReadWrite();
    for (int i = 0; i < history.Size(); ++i) {
      h_history[i] = std::max(h_history[i], h_psi[i]);
    }
  }
}
