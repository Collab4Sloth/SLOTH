/**
 * @file test_ElasticEnergyHistory.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests of the ElasticEnergyHistory property: H = max(H, psi)
 * @version 0.1
 * @date 2026-11-04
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
#include <catch2/catch_test_macros.hpp>
#include <functional>
#include <string>
#include <tuple>
#include <vector>

#include "Parameters/Parameters.hpp"
#include "Property/ElasticEnergyHistory.hpp"
#include "sloth_unit.hpp"

using sloth_unit::point;

namespace {
using Output =
    std::vector<std::tuple<std::vector<std::string>, std::reference_wrapper<mfem::Vector>>>;
using Input = std::vector<std::tuple<std::vector<std::string>, mfem::Vector>>;
}  // namespace

TEST_CASE("ElasticEnergyHistory: H = max(H, psi) at each node", "[Property][Fracture]") {
  const Parameters params(std::vector<Parameter>{});
  ElasticEnergyHistory prop(params);

  mfem::Vector history = point({1., 5., 2.});
  Output output{{{"H", "H"}, std::ref(history)}};
  prop.compute(output, Input{{{"psi", "psi"}, point({3., 4., 2.5})}});
  CHECK(history(0) == 3.);
  CHECK(history(1) == 5.);
  CHECK(history(2) == 2.5);

  SECTION("H never decreases") {
    prop.compute(output, Input{{{"psi", "psi"}, point({0., 0., 0.})}});
    CHECK(history(0) == 3.);
    CHECK(history(1) == 5.);
    CHECK(history(2) == 2.5);
  }
}

TEST_CASE("ElasticEnergyHistory: invalid data", "[Property][Fracture][errors]") {
  const Parameters params(std::vector<Parameter>{});
  mfem::Vector history = point({1., 5., 2.});

  SECTION("no psi") {
    ElasticEnergyHistory prop(params);
    Output output{{{"H", "H"}, std::ref(history)}};
    SLOTH_CHECK_MFEM_ERROR_WITH(prop.compute(output, Input{{{"T", "T"}, point({0., 0., 0.})}}),
                                "'psi'");
  }
  SECTION("output is not H") {
    ElasticEnergyHistory prop(params);
    Output output{{{"T", "T"}, std::ref(history)}};
    SLOTH_CHECK_MFEM_ERROR_WITH(
        prop.compute(output, Input{{{"psi", "psi"}, point({0., 0., 0.})}}), "'H'");
  }
}
