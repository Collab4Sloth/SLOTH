/**
 * @file main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Stress-assisted diffusion: equilibrium of a solute around a pore of a plate under
 *        uniaxial tension (Cahn-Hilliard coupled with the hydrostatic stress), with AMR
 * @version 0.2
 * @date 2026-11-27
 *
 * Copyright CEA (c) 2026
 *
 */
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "./StressDiffusionCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

///---------------
/// Main program
///---------------
int main(int argc, char* argv[]) {
  //---------------------------------------
  // Initialize MPI and HYPRE
  //---------------------------------------
  mfem::Mpi::Init(argc, argv);
  mfem::Hypre::Init();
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
  // Quarter of a square plate with a centered pore: [0, 10] x [0, 10], pore of radius 1 at the
  // origin. 50 x 50 quadrangles (h = 0.2) refined up to 2 levels around the pore (h = 0.05)
  const double L = 10.;
  const int nb_elements = 50;
  const int order_fe = 1;
  SPA spatial("InlineSquareWithQuadrangles", order_fe, 0,
              std::make_tuple(nb_elements, nb_elements, L, L), true);
  SPA spatial_ux(spatial.get_mesh(), order_fe);
  SPA spatial_uy(spatial.get_mesh(), order_fe);
  SPA spatial_sh(spatial.get_mesh(), order_fe);
  SPA spatial_c(spatial.get_mesh(), order_fe);
  SPA spatial_mu(spatial.get_mesh(), order_fe);

  // ##############################
  //     Boundary conditions     //
  // ##############################
  // Mechanics: symmetry ux = 0 on the left side and uy = 0 on the lower side, traction sigma
  // along x on the right side, upper side free
  auto bcs_ux = BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                    Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Dirichlet", 0.));
  auto bcs_uy =
      BCS(&spatial, Boundary("lower", 0, "Dirichlet", 0.), Boundary("right", 1, "Neumann"),
          Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann"));
  // Solid fraction, hydrostatic stress, solute: no condition (closed system)
  auto bcs_free = BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                      Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann"));

  // ###########################################
  // ###########################################
  //            Physical models               //
  // ###########################################
  // ###########################################
  // Dimensionless: matrix E = 100, nu = 0.3, degraded stiffness g(s) C = (kp + (1 - kp) h(s)) C,
  // h interpolation polynomial; traction sigma = 1; pore of radius R = 1, interface width w = 0.2.
  // Solute (regular dilute solution, Larche-Cahn), variational energy density
  //   f(c, grad c; sigma_h) = c ln c + (1 - c) ln(1 - c) - chi sigma_h c + kappa / 2 |grad c|^2,
  // chi = Omega / (k T) = 1, kappa = 1e-3, mobility M = 1, mean concentration c0 = 0.1.
  // All the values are in coefficients.json.
  Coefficient lambda_s(Glossary::LameFirstParameter, Scheme::Implicit, DegradedLambda());
  Coefficient mu_s(Glossary::ShearModulus, Scheme::Implicit, DegradedMu());
  Coefficient traction(Glossary::Neumann, Scheme::Implicit, Traction());
  traction.set_bdr_index_coef(std::vector<int>{1});
  Coefficients coefs_ux(lambda_s, mu_s, traction);
  Coefficients coefs_uy(lambda_s, mu_s);

  // Hydrostatic stress sigma_h = (lambda + 2 mu / 3) tr(eps), degraded stiffness g(s) C. Same
  // lambda(s), mu(s), declared with the variable sh of this one-block problem (they do not depend
  // on it); to replace by coefficients without variable (issue to open)
  Coefficient lambda_sh(Glossary::LameFirstParameter, Scheme::Implicit, DegradedLambdaSh());
  Coefficient mu_sh(Glossary::ShearModulus, Scheme::Implicit, DegradedMuSh());
  Coefficients coefs_sh(lambda_sh, mu_sh);

  // Solute: Cahn-Hilliard with the variational energy density f(c, grad c; sigma_h)
  Coefficients coefs_c(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, SoluteEnergy()),
                       Coefficient(Glossary::Mobility, 1.));

  // Frozen pore: ds/dt = div(0 grad s)
  Coefficients coefs_s(Coefficient(Glossary::Diffusivity, 0.));

  // ####################
  //     variables     //
  // ####################
  // Solid fraction: 0 in the pore, 1 in the matrix (InitialPore)
  auto s = VAR(&spatial, bcs_free, "s", Glossary::PhaseField, 2,
               Coefficient(Glossary::Default, Scheme::Implicit, InitialPore()));
  s.set_additional_information("s");
  auto s_vars = VARS(s);

  auto ux = VAR(&spatial_ux, bcs_ux, "ux", Glossary::Displacement_X, 2, 0.);
  ux.set_additional_information("ux");
  auto uy = VAR(&spatial_uy, bcs_uy, "uy", Glossary::Displacement_Y, 2, 0.);
  uy.set_additional_information("uy");
  auto u_vars = VARS(ux, uy);

  auto sh = VAR(&spatial_sh, bcs_free, "sh", Glossary::Pressure, 2, 0.);
  sh.set_additional_information("sh");
  auto sh_vars = VARS(sh);

  // Uniform concentration c0 (InitialConcentration) and the consistent chemical potential
  // mu = ln(c / (1 - c)) (InitialChemicalPotential, depending on c)
  auto c = VAR(&spatial_c, bcs_free, "c", Glossary::PhaseField, 2,
               Coefficient(Glossary::Default, Scheme::Implicit, InitialConcentration()));
  c.set_additional_information("c");
  auto mu_c = VAR(&spatial_mu, bcs_free, "mu", Glossary::ChemicalPotential, 2,
                  Coefficient(Glossary::Default, Scheme::Implicit, InitialChemicalPotential()));
  mu_c.set_dependencies(c);
  mu_c.set_additional_information("mu");
  auto c_vars = VARS(c, mu_c);

  // ###########################################
  // ###########################################
  //      Post-processing                     //
  // ###########################################
  // ###########################################
  const std::string main_folder_path = "Saves";
  const int frequency = 10;
  const int level_of_detail = 1;
  // Solute enriched by the tension around the pore: integral of c where c > 0.12 (c = 0.1 at the
  // beginning; at equilibrium, c from 0.05 to 0.17 in the matrix)
  std::map<std::string, std::tuple<double, double>> c_integral = {{"c", {0.12, 1.}}};
  auto pst_params = [&](const std::string& path) {
    return Parameters(Parameter("main_folder_path", main_folder_path),
                      Parameter("calculation_path", path), Parameter("frequency", frequency),
                      Parameter("level_of_detail", level_of_detail),
                      Parameter("enable_compute_energies", false));
  };
  auto pst_s = PST(&spatial, pst_params("Pore"));
  auto pst_u = PST(&spatial, pst_params("Mechanics"));
  auto pst_sh = PST(&spatial, pst_params("HydrostaticStress"));
  auto pst_c = PST(&spatial, Parameters(Parameter("main_folder_path", main_folder_path),
                                        Parameter("calculation_path", std::string("Solute")),
                                        Parameter("frequency", frequency),
                                        Parameter("level_of_detail", level_of_detail),
                                        Parameter("integral_to_compute", c_integral),
                                        Parameter("enable_compute_energies", false)));

  // ####################
  //     Problems      //
  // ####################
  const auto newton = Parameters(Parameter("description", "Newton solver "),
                                 Parameter("print_level", 1), Parameter("rel_tol", 1.e-10),
                                 Parameter("abs_tol", 1.e-12), Parameter("iter_max", 20));

  // 1. Pore (frozen), AMR on s: refinement of the pore interface
  std::vector<SPA*> spatials_s{&spatial};
  TransientOPE oper_s(spatials_s, {"Fick"}, TimeScheme::EulerImplicit, "TimeDerivative");
  oper_s.overload_nl_solver(NLSolverType::NEWTON, newton);
  TransientPB pore_pb("Pore", oper_s, s_vars, {coefs_s}, pst_s);
  mfem::ConstantCoefficient amr_coef{1.0};
  mfem::DiffusionIntegrator amr_integ{amr_coef};
  SlothErrorEstimators estimator(ErrorEstimatorType::KELLY, &amr_integ);
  MultiVariableMaxAMR<VARS> amr(*spatial.get_mesh(), spatial.is_nc_simplices());
  amr.SetCriteria(&estimator,
                  Parameters(Parameter("max_elem_error", 1.e-6), Parameter("amr_max_level", 2),
                             Parameter("nc_limit", 0), Parameter("max_preref_cycles", 2)));
  pore_pb.set_amr(&amr);

  // 2. Mechanics (linear, the same at each step)
  std::vector<SPA*> spatials_u{&spatial_ux, &spatial_uy};
  SteadyOPE oper_u(spatials_u, {"LinearElasticity"});
  oper_u.overload_nl_solver(NLSolverType::NEWTON, newton);
  oper_u.overload_solver(HypreSolverType::HYPRE_PCG,
                         Parameters(Parameter("description", "PCG"), Parameter("tol", 1.e-12),
                                    Parameter("iter_max", 5000), Parameter("print_level", -1)));
  oper_u.overload_preconditioner(HyprePreconditionerType::HYPRE_BOOMER_AMG,
                                 Parameters(Parameter("description", "BoomerAMG for systems"),
                                            Parameter("systems_dimension", 2)));
  SteadyPB mechanics_pb("Mechanics", oper_u, u_vars, {coefs_ux, coefs_uy}, pst_u, s_vars);

  // 3. Hydrostatic stress (nodal projection)
  std::vector<SPA*> spatials_sh{&spatial_sh};
  SteadyOPE oper_sh(spatials_sh, {"ElasticEnergy"},
                    Parameters(Parameter("quantity", std::string("hydrostatic_stress"))));
  oper_sh.overload_nl_solver(NLSolverType::NEWTON, newton);
  SteadyPB stress_pb("HydrostaticStress", oper_sh, sh_vars, {coefs_sh}, pst_sh, s_vars, u_vars);

  // 4. Solute (Cahn-Hilliard, split form), driven by the hydrostatic stress
  std::vector<SPA*> spatials_c{&spatial_c, &spatial_mu};
  TransientOPE oper_c(spatials_c, {"CahnHilliard"}, TimeScheme::EulerImplicit,
                      "SplitTimeDerivative");
  oper_c.overload_nl_solver(NLSolverType::NEWTON, newton);
  oper_c.overload_solver(HypreSolverType::HYPRE_GMRES);
  oper_c.overload_preconditioner(HyprePreconditionerType::HYPRE_ILU);
  TransientPB solute_pb("Solute", oper_c, c_vars, {coefs_c, coefs_c}, pst_c, sh_vars);

  auto cc = Coupling("StressDiffusion", pore_pb, mechanics_pb, stress_pb, solute_pb);

  // ###########################################
  // ###########################################
  //            Time-integration              //
  // ###########################################
  // ###########################################
  // The solute is redistributed around the pore in a time R^2 / D ~ 0.1 (D = M f'' =
  // 1 / (c (1 - c)) ~ 11); the far field relaxes over the plate (spread of mu ~ 5e-5 at t = 5)
  // One ParaView file with the fields of all the problems (shared mesh)
  auto time_params = Parameters(Parameter("initial_time", 0.), Parameter("final_time", 5.),
                                Parameter("time_step", 0.01), Parameter("vtk_unified", true));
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
