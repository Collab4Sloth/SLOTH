/**
 * @file main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Phase-field fracture (AT2, hybrid model): homogeneous damage of a bar under uniaxial
 *        tension (Pham et al., 2011)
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

#include "./HomogeneousBarCoefficients.hpp"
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
  // Bar [0, 1] x [0, 0.1]: all the fields are uniform (strains, damage) or linear
  // (displacements), hence exactly represented by any mesh of linear elements
  const int nx = 10, ny = 2;
  const double Lx = 1., Ly = 0.1;
  const int order_fe = 1;
  SPA spatial("InlineSquareWithQuadrangles", order_fe, 0, std::make_tuple(nx, ny, Lx, Ly), true);
  SPA spatial_ux(spatial.get_mesh(), order_fe);
  SPA spatial_uy(spatial.get_mesh(), order_fe);
  SPA spatial_H(spatial.get_mesh(), order_fe);
  SPA spatial_nrj(spatial.get_mesh(), order_fe);

  // ##############################
  //     Boundary conditions     //
  // ##############################
  // Uniaxial tension along x: ux = 0 on the left side, ux = rate t on the right side
  // (ImposedDisplacement), uy = 0 on the lower side; the upper side is free
  auto bcs_ux =
      BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Dirichlet", 0.),
          Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Dirichlet", 0.));
  auto bcs_uy =
      BCS(&spatial, Boundary("lower", 0, "Dirichlet", 0.), Boundary("right", 1, "Neumann"),
          Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann"));
  auto bcs_free = BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                      Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann"));

  // ###########################################
  // ###########################################
  //            Physical models               //
  // ###########################################
  // ###########################################
  // Dimensionless: E = 1, nu = 0.2, plane strain; Gc = 1, lc = 1. All the values are in
  // coefficients.json.

  // Mechanics: stiffness ((1 - d)^2 + k) C, d being the auxiliary variable
  Coefficient ux_imposed(Glossary::Dirichlet, Scheme::Explicit, ImposedDisplacement());
  ux_imposed.set_bdr_index_coef(std::vector<int>{1});
  Coefficient lambda_d(Glossary::LameFirstParameter, Scheme::Implicit, DegradedLambda());
  Coefficient mu_d(Glossary::ShearModulus, Scheme::Implicit, DegradedMu());
  Coefficients coefs_ux(lambda_d, mu_d, ux_imposed);
  Coefficients coefs_uy(lambda_d, mu_d);

  // Tensile elastic energy psi^+ (spectral split), undegraded Lame parameters
  Coefficients coefs_psi(Coefficient(Glossary::LameFirstParameter, Scheme::Implicit, Lambda0()),
                         Coefficient(Glossary::ShearModulus, Scheme::Implicit, Mu0()));

  // Damage (AT2): Allen-Cahn with the variational energy density
  //   f(d, grad d; H) = Gc / (2 lc) (d^2 + lc^2 |grad d|^2) + (1 - d)^2 H   (CrackEnergyAT2)
  // and M = 1: steady state = stationarity of the crack energy
  Coefficients coefs_d(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, CrackEnergyAT2()),
                       Coefficient(Glossary::Mobility, 1.));

  // ####################
  //     variables     //
  // ####################
  auto ux = VAR(&spatial_ux, bcs_ux, "ux", Glossary::Displacement_X, 2, 0.);
  ux.set_additional_information("ux");
  auto uy = VAR(&spatial_uy, bcs_uy, "uy", Glossary::Displacement_Y, 2, 0.);
  uy.set_additional_information("uy");
  auto u_vars = VARS(ux, uy);

  auto history = VAR(&spatial_H, bcs_free, "H", Glossary::ElasticEnergyDensity, 2, 0.);
  history.set_additional_information("H");
  auto h_vars = VARS(history);

  auto d = VAR(&spatial, bcs_free, "d", Glossary::PhaseField, 2, 0.);
  d.set_additional_information("d");
  auto d_vars = VARS(d);

  auto psi = VAR(&spatial_nrj, bcs_free, "psi", Glossary::ElasticEnergyDensity, 2, 0.);
  psi.set_additional_information("psi");
  auto psi_vars = VARS(psi);

  // ###########################################
  // ###########################################
  //      Post-processing                     //
  // ###########################################
  // ###########################################
  const std::string main_folder_path = "Saves";
  const int frequency = 1;
  const int level_of_detail = 1;
  auto pst_params = [&](const std::string& path) {
    return Parameters(Parameter("main_folder_path", main_folder_path),
                      Parameter("calculation_path", path), Parameter("frequency", frequency),
                      Parameter("level_of_detail", level_of_detail),
                      Parameter("enable_compute_energies", false));
  };
  auto pst_d = PST(&spatial, pst_params("Damage"));
  auto pst_u = PST(&spatial, pst_params("Mechanics"));
  auto pst_h = PST(&spatial, pst_params("History"));

  // ####################
  //     Problems      //
  // ####################
  const auto newton = Parameters(Parameter("description", "Newton solver "),
                                 Parameter("print_level", 1), Parameter("rel_tol", 1.e-10),
                                 Parameter("abs_tol", 1.e-12), Parameter("iter_max", 20));

  // 1. Damage, driven by the history of the previous step (steady Allen-Cahn)
  std::vector<SPA*> spatials_d{&spatial};
  SteadyOPE oper_d(spatials_d, {"AllenCahn"});
  oper_d.overload_nl_solver(NLSolverType::NEWTON, newton);
  SteadyPB damage_pb("Damage", oper_d, d_vars, {coefs_d}, pst_d, h_vars);

  // 2. Mechanics with the degraded stiffness
  std::vector<SPA*> spatials_u{&spatial_ux, &spatial_uy};
  SteadyOPE oper_u(spatials_u, {"LinearElasticity"});
  oper_u.overload_nl_solver(NLSolverType::NEWTON, newton);
  oper_u.overload_solver(HypreSolverType::HYPRE_PCG,
                         Parameters(Parameter("description", "PCG"), Parameter("tol", 1.e-12),
                                    Parameter("iter_max", 5000), Parameter("print_level", -1)));
  oper_u.overload_preconditioner(HyprePreconditionerType::HYPRE_BOOMER_AMG,
                                 Parameters(Parameter("description", "BoomerAMG for systems"),
                                            Parameter("systems_dimension", 2)));
  SteadyPB mechanics_pb("Mechanics", oper_u, u_vars, {coefs_ux, coefs_uy}, pst_u, d_vars);

  // 3. Tensile elastic energy psi^+ (nodal projection, spectral split)
  std::vector<SPA*> spatials_psi{&spatial_nrj};
  SteadyOPE oper_psi(spatials_psi, {"ElasticEnergy"},
                     Parameters(Parameter("elastic_split", std::string("spectral"))));
  oper_psi.overload_nl_solver(NLSolverType::NEWTON, newton);
  SteadyPB energy_pb("Energy", oper_psi, psi_vars, {coefs_psi}, u_vars);

  // 4. History: H = max(H, psi^+)
  PB_PROPERTY<ElasticEnergyHistory> history_pb(
      "History", Parameters(Parameter("description", "History of psi^+")), h_vars, pst_h, psi_vars);

  auto cc = Coupling("HomogeneousBar", damage_pb, mechanics_pb, energy_pb, history_pb);

  // ###########################################
  // ###########################################
  //            Time-integration              //
  // ###########################################
  // ###########################################
  // Strain rate 0.01 per step up to eps = 2, about 3.5 times the strain at the peak stress
  // One ParaView file with the fields of all the problems
  auto time_params = Parameters(Parameter("initial_time", 0.), Parameter("final_time", 200.),
                                Parameter("time_step", 1.), Parameter("vtk_unified", true));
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
