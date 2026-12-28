/**
 * @file main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Linear elasticity, bi-material cantilever beam (example 2 of MFEM, ex2p)
 * @version 0.1
 * @date 2026-11-04
 *
 * Copyright CEA (c) 2026
 *
 */
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "./BeamCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

///---------------
/// Main program
///---------------
int main(int argc, char* argv[]) {
  //---------------------------------------
  // Initialize MPI and HYPRE
  //---------------------------------------
  Sloth::Init(argc, argv);  // MPI, HYPRE and device (--device=..., SLOTH_DEVICE)
  //---------------------------------------
  // Profiling start
  Profiling::getInstance().enable();
  //---------------------------------------
  using namespace Sloth2D;
  // ###########################################
  // ###########################################
  //         Spatial Discretization           //
  // ###########################################
  // ###########################################
  // ##############################
  //           Meshing           //
  // ##############################
  // Beam [0, 8] x [0, 1], 128 x 16 quadrangles (beam-quad.mesh of MFEM refined as in ex2p)
  auto refinement_level = 0;
  SPA spatial("InlineSquareWithQuadrangles", 1, refinement_level, std::make_tuple(128, 16, 8., 1.));
  // ##############################
  //     Boundary conditions     //
  // ##############################
  // Clamped on x = 0 (both components), traction on x = 8 (Neumann coefficient on u_y),
  // free elsewhere
  auto boundaries_x = {Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                       Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Dirichlet", 0.)};
  auto boundaries_y = {Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                       Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Dirichlet", 0.)};
  auto bcs_x = BCS(&spatial, boundaries_x);
  auto bcs_y = BCS(&spatial, boundaries_y);

  // ###########################################
  // ###########################################
  //            Physical models               //
  // ###########################################
  // ###########################################
  // ####################
  //     Coefficients  //
  // ####################
  // Material 1 (x < 4): lambda = mu = 50; material 2 (x > 4): lambda = mu = 1
  // (TwoMaterialsLambda, TwoMaterialsMu); traction (0, -0.01) on the right side (PullDown,
  // boundary index 1). All the values are in coefficients.json.
  Coefficient lambda(Glossary::LameFirstParameter, Scheme::Implicit, TwoMaterialsLambda());
  Coefficient mu(Glossary::ShearModulus, Scheme::Implicit, TwoMaterialsMu());
  Coefficient pull_down(Glossary::Neumann, Scheme::Implicit, PullDown());
  pull_down.set_bdr_index_coef(std::vector<int>{1});

  Coefficients coefs_x(lambda, mu);
  Coefficients coefs_y(lambda, mu, pull_down);
  // ####################
  //     variables     //
  // ####################
  auto vars = VARS(VAR(&spatial, bcs_x, "ux", Glossary::Displacement_X, 2, 0.),
                   VAR(&spatial, bcs_y, "uy", Glossary::Displacement_Y, 2, 0.));

  // ###########################################
  // ###########################################
  //      Post-processing                     //
  // ###########################################
  // ###########################################
  // ux is antisymmetric with respect to the mid-plane y = 1/2 (mirror symmetry of the problem,
  // linearity in the load): its integral over the beam vanishes. Integral of ux with its
  // negative nodal values set to zero instead; uy: integral over the whole beam
  std::map<std::string, std::tuple<double, double>> map_threshold_integral = {
      {"ux", {0., 1.e30}}, {"uy", {-1.e30, 1.e30}}};
  const std::string& main_folder_path = "Saves";
  const auto& level_of_detail = 1;
  const auto& frequency = 1;
  std::string calculation_path = "Problem1";
  auto p_pst =
      Parameters(Parameter("main_folder_path", main_folder_path),
                 Parameter("calculation_path", calculation_path), Parameter("frequency", frequency),
                 Parameter("level_of_detail", level_of_detail),
                 Parameter("integral_to_compute", map_threshold_integral),
                 Parameter("enable_compute_energies", false));
  // ####################
  //     operators     //
  // ####################
  // One block per displacement component, coupled by the LinearElasticity integrator
  std::vector<SPA*> spatials{&spatial, &spatial};
  SteadyOPE oper(spatials, {"LinearElasticity"});
  oper.overload_nl_solver(
      NLSolverType::NEWTON,
      Parameters(Parameter("description", "Newton solver "), Parameter("print_level", 1),
                 Parameter("rel_tol", 1.e-12), Parameter("abs_tol", 1.e-14)));
  oper.overload_solver(HypreSolverType::HYPRE_PCG,
                       Parameters(Parameter("description", "PCG"), Parameter("tol", 1.e-14),
                                  Parameter("iter_max", 2000), Parameter("print_level", 1)));
  // BoomerAMG for systems: two unknowns per node
  oper.overload_preconditioner(HyprePreconditionerType::HYPRE_BOOMER_AMG,
                               Parameters(Parameter("description", "BoomerAMG for systems"),
                                          Parameter("systems_dimension", 2)));

  auto pst = PST(&spatial, p_pst);
  SteadyPB problem1("Problem 1", oper, vars, {coefs_x, coefs_y}, pst);

  // Coupling 1
  auto cc = Coupling("Elasticity", problem1);

  // ###########################################
  // ###########################################
  //            Time-integration              //
  // ###########################################
  // ###########################################
  const auto& t_initial = 0.0;
  const auto& t_final = 1.0;
  const auto& dt = 1.0;
  auto time_params = Parameters(Parameter("initial_time", t_initial),
                                Parameter("final_time", t_final), Parameter("time_step", dt));
  auto time = TimeDiscretization(time_params, cc);

  time.solve();
  //---------------------------------------
  // Profiling stop
  //---------------------------------------
  Profiling::getInstance().print();
  //---------------------------------------
  // Finalize MPI
  //---------------------------------------
  MPI_Finalize();
  //---------------------------------------
  return 0;
}
