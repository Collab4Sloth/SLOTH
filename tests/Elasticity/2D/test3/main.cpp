/**
 * @file main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Bi-material bar with a diffuse interface: Cahn-Hilliard equilibrium profile of the
 *        phase field and elasticity with a phase-dependent stiffness (uniaxial strain)
 * @version 0.1
 * @date 2026-11-27
 *
 * Copyright CEA (c) 2026
 *
 */
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "./DiffuseBarCoefficients.hpp"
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
  // Bar [0, 2] x [0, 0.08], interface x = 1 of width w = 0.2. 100 x 4 quadrangles (h = w / 10);
  // the solution depends on x only
  const int nx = 100, ny = 4;
  const double Lx = 2., Ly = 0.08;
  const int order_fe = 1;
  SPA spatial("InlineSquareWithQuadrangles", order_fe, 0, std::make_tuple(nx, ny, Lx, Ly), true);
  SPA spatial_mu(spatial.get_mesh(), order_fe);
  SPA spatial_ux(spatial.get_mesh(), order_fe);
  SPA spatial_uy(spatial.get_mesh(), order_fe);

  // ##############################
  //     Boundary conditions     //
  // ##############################
  // Uniaxial strain: ux = 0 on the left side, traction sigma along x on the right side, uy = 0
  // on the lower and upper sides (no shear traction)
  auto bcs_ux =
      BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
          Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Dirichlet", 0.));
  auto bcs_uy =
      BCS(&spatial, Boundary("lower", 0, "Dirichlet", 0.), Boundary("right", 1, "Neumann"),
          Boundary("upper", 2, "Dirichlet", 0.), Boundary("left", 3, "Neumann"));
  // Phase field: no flux (closed system)
  auto bcs_free = BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                      Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann"));

  // ###########################################
  // ###########################################
  //            Physical models               //
  // ###########################################
  // ###########################################
  // Phase field c (1: material 1, 0: material 2): Cahn-Hilliard with the variational energy
  // density f(c, grad c) = A c^2 (1 - c)^2 + kappa / 2 |grad c|^2 (DoubleWellEnergy), A = 1,
  // kappa = 0.02, mobility M = 1. Equilibrium: c = (1 + tanh((x - x0) / w)) / 2,
  // w = sqrt(2 kappa / A) = 0.2.
  Coefficients coefs_c(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, DoubleWellEnergy()),
                       Coefficient(Glossary::Mobility, 1.));

  // Mechanics: E1 = 100, E2 = 10, nu = 0.3, Lame parameters interpolated with
  // h(c) = c^3 (6 c^2 - 15 c + 10) (PhaseLambda, PhaseMu); traction sigma = 1. All the values
  // are in coefficients.json.
  Coefficient lambda_c(Glossary::LameFirstParameter, Scheme::Implicit, PhaseLambda());
  Coefficient mu_c(Glossary::ShearModulus, Scheme::Implicit, PhaseMu());
  Coefficient traction(Glossary::Neumann, Scheme::Implicit, Traction());
  traction.set_bdr_index_coef(std::vector<int>{1});
  Coefficients coefs_ux(lambda_c, mu_c, traction);
  Coefficients coefs_uy(lambda_c, mu_c);

  // ####################
  //     variables     //
  // ####################
  // Initial interface narrower than the equilibrium one (InitialPhase, width 0.05)
  auto c = VAR(&spatial, bcs_free, "c", Glossary::PhaseField, 2,
               Coefficient(Glossary::Default, Scheme::Implicit, InitialPhase()));
  c.set_additional_information("c");
  auto mu = VAR(&spatial_mu, bcs_free, "mu", Glossary::ChemicalPotential, 2, 0.);
  mu.set_additional_information("mu");
  auto c_vars = VARS(c, mu);

  auto ux = VAR(&spatial_ux, bcs_ux, "ux", Glossary::Displacement_X, 2, 0.);
  ux.set_additional_information("ux");
  auto uy = VAR(&spatial_uy, bcs_uy, "uy", Glossary::Displacement_Y, 2, 0.);
  uy.set_additional_information("uy");
  auto u_vars = VARS(ux, uy);

  // ###########################################
  // ###########################################
  //      Post-processing                     //
  // ###########################################
  // ###########################################
  const std::string main_folder_path = "Saves";
  const int frequency = 10;
  const int level_of_detail = 1;
  std::map<std::string, std::tuple<double, double>> c_integral = {{"c", {-1.e30, 1.e30}}};
  auto pst_c = PST(&spatial, Parameters(Parameter("main_folder_path", main_folder_path),
                                        Parameter("calculation_path", std::string("PhaseField")),
                                        Parameter("frequency", frequency),
                                        Parameter("level_of_detail", level_of_detail),
                                        Parameter("integral_to_compute", c_integral),
                                        Parameter("enable_compute_energies", false)));
  auto pst_u = PST(&spatial, Parameters(Parameter("main_folder_path", main_folder_path),
                                        Parameter("calculation_path", std::string("Mechanics")),
                                        Parameter("frequency", frequency),
                                        Parameter("level_of_detail", level_of_detail),
                                        Parameter("enable_compute_energies", false)));

  // ####################
  //     Problems      //
  // ####################
  const auto newton = Parameters(Parameter("description", "Newton solver "),
                                 Parameter("print_level", 1), Parameter("rel_tol", 1.e-10),
                                 Parameter("abs_tol", 1.e-12), Parameter("iter_max", 20));

  // 1. Phase field (Cahn-Hilliard, split form)
  std::vector<SPA*> spatials_c{&spatial, &spatial_mu};
  TransientOPE oper_c(spatials_c, {"CahnHilliard"}, TimeScheme::EulerImplicit,
                      "SplitTimeDerivative");
  oper_c.overload_nl_solver(NLSolverType::NEWTON, newton);
  oper_c.overload_solver(HypreSolverType::HYPRE_GMRES);
  oper_c.overload_preconditioner(HyprePreconditionerType::HYPRE_ILU);
  TransientPB phase_pb("PhaseField", oper_c, c_vars, {coefs_c, coefs_c}, pst_c);

  // 2. Mechanics with the stiffness of the phase field c (auxiliary variable)
  std::vector<SPA*> spatials_u{&spatial_ux, &spatial_uy};
  SteadyOPE oper_u(spatials_u, {"LinearElasticity"});
  oper_u.overload_nl_solver(NLSolverType::NEWTON, newton);
  oper_u.overload_solver(HypreSolverType::HYPRE_PCG,
                         Parameters(Parameter("description", "PCG"), Parameter("tol", 1.e-12),
                                    Parameter("iter_max", 5000), Parameter("print_level", -1)));
  oper_u.overload_preconditioner(HyprePreconditionerType::HYPRE_BOOMER_AMG,
                                 Parameters(Parameter("description", "BoomerAMG for systems"),
                                            Parameter("systems_dimension", 2)));
  SteadyPB mechanics_pb("Mechanics", oper_u, u_vars, {coefs_ux, coefs_uy}, pst_u, c_vars);

  auto cc = Coupling("DiffuseBar", phase_pb, mechanics_pb);

  // ###########################################
  // ###########################################
  //            Time-integration              //
  // ###########################################
  // ###########################################
  // The interface widens in a time w^2 / (M f'') ~ 0.02 (f'' = 2 A), then the plateaus relax
  // over the bar: max |c - c_eq| ~ 2e-4 at t = 1
  // One ParaView file with the fields of all the problems (shared mesh)
  auto time_params = Parameters(Parameter("initial_time", 0.), Parameter("final_time", 1.),
                                Parameter("time_step", 0.005),
                                Parameter("vtk_unified", true));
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
