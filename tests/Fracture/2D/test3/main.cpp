/**
 * @file main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Phase-field fracture (AT2): regularized profile of a crack (Miehe et al., 2010; Bourdin
 *        et al., 2008)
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

#include "./CrackProfileCoefficients.hpp"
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
  // Strip [0, 1] x [0, 0.02]: half of a crack located on the left side x = 0. 100 x 2
  // quadrangles (h = lc / 10); the solution depends on x only
  const int nx = 100, ny = 2;
  const double Lx = 1., Ly = 0.02;
  const int order_fe = 1;
  SPA spatial("InlineSquareWithQuadrangles", order_fe, 0, std::make_tuple(nx, ny, Lx, Ly), true);

  // ##############################
  //     Boundary conditions     //
  // ##############################
  // Fully broken material on the crack (d = 1 on the left side), no flux elsewhere
  auto bcs_d = BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                   Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Dirichlet", 1.));

  // ###########################################
  // ###########################################
  //            Physical models               //
  // ###########################################
  // ###########################################
  // Crack energy of the AT2 model, without elastic energy (Gc = 1, lc = 0.1, coefficients.json):
  //   f(d, grad d) = Gc / (2 lc) (d^2 + lc^2 |grad d|^2)   (CrackEnergyAT2)
  // Allen-Cahn with M = 1: steady state = minimum of the crack energy with d = 1 on the crack
  Coefficients coefs_d(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, CrackEnergyAT2()),
                       Coefficient(Glossary::Mobility, 1.));

  // ####################
  //     variables     //
  // ####################
  auto d = VAR(&spatial, bcs_d, "d", Glossary::PhaseField, 2, 0.);
  d.set_additional_information("d");
  auto d_vars = VARS(d);

  // ###########################################
  // ###########################################
  //      Post-processing                     //
  // ###########################################
  // ###########################################
  auto pst_d = PST(&spatial, Parameters(Parameter("main_folder_path", std::string("Saves")),
                                        Parameter("calculation_path", std::string("Damage")),
                                        Parameter("frequency", 1), Parameter("level_of_detail", 1),
                                        Parameter("enable_compute_energies", false)));

  // ####################
  //     Problems      //
  // ####################
  const auto newton = Parameters(Parameter("description", "Newton solver "),
                                 Parameter("print_level", 1), Parameter("rel_tol", 1.e-10),
                                 Parameter("abs_tol", 1.e-12), Parameter("iter_max", 20));
  std::vector<SPA*> spatials_d{&spatial};
  SteadyOPE oper_d(spatials_d, {"AllenCahn"});
  oper_d.overload_nl_solver(NLSolverType::NEWTON, newton);
  SteadyPB damage_pb("Damage", oper_d, d_vars, {coefs_d}, pst_d);

  auto cc = Coupling("CrackProfile", damage_pb);

  // ###########################################
  // ###########################################
  //            Time-integration              //
  // ###########################################
  // ###########################################
  // A single steady solve
  auto time_params = Parameters(Parameter("initial_time", 0.), Parameter("final_time", 1.),
                                Parameter("time_step", 1.));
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
