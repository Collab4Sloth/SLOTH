/**
 * @file test_LinearElasticity.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Complete linear elasticity problems (LinearElasticity integrator, one variable per
 *        displacement component, steady operator): uniaxial tension (exact solution) and the
 *        bi-material cantilever beam of MFEM example 2 (reference values from MFEM)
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
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <functional>
#include <span>
#include <string>
#include <tuple>
#include <vector>

#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"
#include "sloth_unit.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {
using namespace Sloth2D;

/// @brief Smallest value of a variable (all ranks)
double min_value(VAR& v) {
  const mfem::Vector u = v.get_unknown();
  double local = u.Size() > 0 ? u.Min() : 1.e300, global = 0.;
  MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  return global;
}

/// @brief Steady operator solved by Newton (one iteration: the problem is linear)
void set_solvers(SteadyOPE& oper, bool systems_amg) {
  oper.overload_nl_solver(NLSolverType::NEWTON,
                          Parameters(Parameter("description", std::string("Newton")),
                                     Parameter("rel_tol", 1.e-12), Parameter("abs_tol", 1.e-14)));
  if (systems_amg) {
    oper.overload_solver(HypreSolverType::HYPRE_PCG,
                         Parameters(Parameter("description", std::string("PCG")),
                                    Parameter("tol", 1.e-14), Parameter("iter_max", 2000)));
    oper.overload_preconditioner(
        HyprePreconditionerType::HYPRE_BOOMER_AMG,
        Parameters(Parameter("description", std::string("BoomerAMG for systems")),
                   Parameter("systems_dimension", 2)));
  } else {
    oper.overload_solver(HypreSolverType::HYPRE_GMRES,
                         Parameters(Parameter("description", std::string("GMRES")),
                                    Parameter("tol", 1.e-14), Parameter("iter_max", 5000)));
    oper.overload_preconditioner(HyprePreconditionerType::HYPRE_ILU);
  }
}

Parameters steady_time_parameters() {
  return Parameters(Parameter("initial_time", 0.), Parameter("final_time", 1.),
                    Parameter("time_step", 1.));
}

/// @brief Lame parameter equal to `left` for x < x_interface and to `right` elsewhere
class TwoMaterials final : public FunctionCoefficient {
 public:
  TwoMaterials(double left, double right, double x_interface)
      : left_(left), right_(right), x_interface_(x_interface) {}
  bool uses_coordinates() const override { return true; }

 protected:
  std::function<double(const std::span<const double>&, const std::span<const double>&,
                       const std::span<const double>&, const unsigned int)>
  F() override {
    return [this](const std::span<const double>&, const std::span<const double>&,
                  const std::span<const double>&, const unsigned int) {
      return this->coordinates_[0] < this->x_interface_ ? this->left_ : this->right_;
    };
  }
  std::function<std::vector<double>(const std::span<const double>&, const std::span<const double>&,
                                    const std::span<const double>&, const unsigned int)>
  GradientF() override {
    return [](const std::span<const double>& u, const std::span<const double>&,
              const std::span<const double>&,
              const unsigned int) { return std::vector<double>(u.size(), 0.); };
  }
  std::function<std::vector<double>(const std::span<const double>&, const std::span<const double>&,
                                    const std::span<const double>&, const unsigned int)>
  HessianF() override {
    return [](const std::span<const double>& u, const std::span<const double>&,
              const std::span<const double>&,
              const unsigned int) { return std::vector<double>(u.size() * u.size(), 0.); };
  }

 private:
  double left_, right_, x_interface_;
};
}  // namespace

// -----------------------------------------------------------------------------
// Uniaxial tension of the unit square, plane strain:
//   u_x = 0 on x = 0, u_y = 0 on y = 0, traction (t, 0) on x = 1, free elsewhere.
// Exact solution (homogeneous stress sigma_xx = t, linear displacement, exact in Q1):
//   u_x = eps_xx x, u_y = eps_yy y,
//   eps_xx = t (lambda + 2 mu) / (4 mu (lambda + mu)), eps_yy = - t lambda / (4 mu (lambda + mu)).
// -----------------------------------------------------------------------------
TEST_CASE("Problems: linear elasticity, uniaxial tension (exact solution)",
          "[Problems][Operators][Elasticity]") {
  const bool systems_amg = GENERATE(false, true);
  CAPTURE(systems_amg);

  const double lambda = 2., mu = 1., t = 0.3;
  const double eps_xx = t * (lambda + 2. * mu) / (4. * mu * (lambda + mu));
  const double eps_yy = -t * lambda / (4. * mu * (lambda + mu));

  SPA spatial("InlineSquareWithQuadrangles", 1, 0, std::make_tuple(6, 6, 1., 1.));
  auto bcs_x = BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                   Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Dirichlet", 0.));
  auto bcs_y = BCS(&spatial, Boundary("lower", 0, "Dirichlet", 0.), Boundary("right", 1, "Neumann"),
                   Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann"));
  auto vars = VARS(VAR(&spatial, bcs_x, "ux", Glossary::Displacement_X, 2, 0.),
                   VAR(&spatial, bcs_y, "uy", Glossary::Displacement_Y, 2, 0.));

  Coefficient traction(Glossary::Neumann, t);
  traction.set_bdr_index_coef(std::vector<int>{1});
  Coefficients coefs_x(Coefficient(Glossary::LameFirstParameter, lambda),
                       Coefficient(Glossary::ShearModulus, mu), traction);
  Coefficients coefs_y(Coefficient(Glossary::LameFirstParameter, lambda),
                       Coefficient(Glossary::ShearModulus, mu));

  std::vector<SPA*> spatials{&spatial, &spatial};
  SteadyOPE oper(spatials, {"LinearElasticity"});
  set_solvers(oper, systems_amg);
  SteadyPB problem("Elasticity", oper, vars, {coefs_x, coefs_y});
  auto coupling = Coupling("Elasticity", problem);
  auto time = TimeDiscretization(steady_time_parameters(), coupling);
  time.solve();

  mfem::FunctionCoefficient ux_exact([eps_xx](const mfem::Vector& p) { return eps_xx * p[0]; });
  mfem::FunctionCoefficient uy_exact([eps_yy](const mfem::Vector& p) { return eps_yy * p[1]; });
  CHECK(vars[0].get_ref_gf().ComputeL2Error(ux_exact) < 1.e-10);
  CHECK(vars[1].get_ref_gf().ComputeL2Error(uy_exact) < 1.e-10);
}

// -----------------------------------------------------------------------------
// Cantilever beam of MFEM example 2 (ex2p, beam-quad.mesh, order 1):
//   domain [0, 8] x [0, 1], material 1 (lambda = mu = 50) for x < 4, material 2
//   (lambda = mu = 1) for x > 4; u = 0 on x = 0, traction (0, -0.01) on x = 8, free elsewhere.
// ex2p refines beam-quad.mesh (8 x 1 quadrangles) 3 times in serial and once in parallel:
// 128 x 16 quadrangles, the mesh used here. Reference values of this discrete problem
// (Q1, exact integration, direct solver):
//   - smallest vertical displacement (tip deflection),
//   - L2 norms of u_x and u_y.
// The discrete problems are identical: only the linear solver tolerance separates the values.
// -----------------------------------------------------------------------------
TEST_CASE("Problems: linear elasticity, bi-material cantilever beam (MFEM example 2)",
          "[Problems][Operators][Elasticity]") {
  const bool systems_amg = GENERATE(false, true);
  CAPTURE(systems_amg);

  SPA spatial("InlineSquareWithQuadrangles", 1, 0, std::make_tuple(128, 16, 8., 1.));
  auto bcs_x = BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                   Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Dirichlet", 0.));
  auto bcs_y = BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                   Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Dirichlet", 0.));
  auto vars = VARS(VAR(&spatial, bcs_x, "ux", Glossary::Displacement_X, 2, 0.),
                   VAR(&spatial, bcs_y, "uy", Glossary::Displacement_Y, 2, 0.));

  const auto lame = [] {
    return Coefficients(
        Coefficient(Glossary::LameFirstParameter, Scheme::Implicit, TwoMaterials(50., 1., 4.)),
        Coefficient(Glossary::ShearModulus, Scheme::Implicit, TwoMaterials(50., 1., 4.)));
  };
  Coefficient pull_down(Glossary::Neumann, -1.e-2);
  pull_down.set_bdr_index_coef(std::vector<int>{1});
  Coefficients coefs_x = lame();
  Coefficients coefs_y = lame();
  coefs_y.add(pull_down);

  std::vector<SPA*> spatials{&spatial, &spatial};
  SteadyOPE oper(spatials, {"LinearElasticity"});
  set_solvers(oper, systems_amg);
  SteadyPB problem("Elasticity", oper, vars, {coefs_x, coefs_y});
  auto coupling = Coupling("Elasticity", problem);
  auto time = TimeDiscretization(steady_time_parameters(), coupling);
  time.solve();

  mfem::ConstantCoefficient zero(0.);
  // Reference values (MFEM 4.9, ex2p)
  const double ref_min_uy = -1.1359686144771821;
  const double ref_l2_ux = 0.16237664302496194;
  const double ref_l2_uy = 1.1549036264880046;
  CHECK_THAT(min_value(vars[1]), WithinRel(ref_min_uy, 1.e-8));
  CHECK_THAT(vars[0].get_ref_gf().ComputeL2Error(zero), WithinRel(ref_l2_ux, 1.e-8));
  CHECK_THAT(vars[1].get_ref_gf().ComputeL2Error(zero), WithinRel(ref_l2_uy, 1.e-8));
}
