/**
 * @file Composition.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Auxiliary variables designated by the integrands of a physics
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
#include "Integrators/WeakForm/Composition.hpp"

#include <algorithm>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace weak_form {

/**
 * @brief Symbol (upper case) of an auxiliary variable declared by its glossary entry or its symbol.
 *
 * @param decl Declaration of the auxiliary variable
 * @param integrator_name Name of the integrator (messages)
 * @return Symbol
 */
std::string aux_symbol(const AuxDecl& decl, const std::string& integrator_name) {
  if (!decl.type().has_value()) return toUpperCase(decl.symbol());
  switch (*decl.type()) {
    case GlossaryType::PhaseField:
      return "PHI";
    case GlossaryType::Temperature:
      return "T";
    case GlossaryType::ChemicalPotential:
      return "MU";
    default:
      MFEM_ABORT("Error in " + integrator_name +
                 ": no symbol known for this auxiliary variable (see weak_form::resolve_aux).");
  }
  return "";
}

/**
 * @brief Index of the auxiliary variable designated by decl. Error if it is missing.
 *
 * @param decl Declaration of the auxiliary variable
 * @param aux_infos Additional information of each auxiliary variable
 * @param integrator_name Name of the integrator (messages)
 * @return Index among the auxiliary variables of the integrator
 */
int resolve_aux(const AuxDecl& decl, const std::vector<std::vector<std::string>>& aux_infos,
                const std::string& integrator_name) {
  const std::string symbol = aux_symbol(decl, integrator_name);
  const std::optional<std::string>& qualifier = decl.qualifier();
  for (std::size_t i = 0; i < aux_infos.size(); ++i) {
    const std::vector<std::string>& info = aux_infos[i];
    if (info.empty() || toUpperCase(info.back()) != symbol) continue;
    if (!qualifier.has_value() || (info.size() == 2 && info[0] == *qualifier)) {
      return static_cast<int>(i);
    }
  }
  const std::string of = qualifier.has_value() ? " of \"" + *qualifier + "\"" : "";
  MFEM_ABORT("Error in " + integrator_name + ": the auxiliary variable with the symbol \"" +
             symbol + "\"" + of + " is missing.");
  return -1;
}

/**
 * @brief Auxiliary variables of the family designated by decl (AuxDecl::each). Error if there is
 * none.
 *
 * @param decl Declaration of the family
 * @param aux_infos Additional information of each auxiliary variable
 * @param integrator_name Name of the integrator (messages)
 * @return Pairs (qualifier in upper case, index), sorted by qualifier
 */
std::vector<std::pair<std::string, int>> resolve_aux_family(
    const AuxDecl& decl, const std::vector<std::vector<std::string>>& aux_infos,
    const std::string& integrator_name) {
  const std::string symbol = aux_symbol(decl, integrator_name);
  std::vector<std::pair<std::string, int>> members;
  for (std::size_t i = 0; i < aux_infos.size(); ++i) {
    const std::vector<std::string>& info = aux_infos[i];
    if (info.size() < 2 || toUpperCase(info.back()) != symbol) continue;
    members.emplace_back(toUpperCase(info[info.size() - 2]), static_cast<int>(i));
  }
  MFEM_VERIFY(!members.empty(), "Error in " + integrator_name +
                                    ": the auxiliary variables [qualifier, \"" + symbol +
                                    "\"] are missing.");
  std::ranges::sort(members);
  return members;
}

}  // namespace weak_form
