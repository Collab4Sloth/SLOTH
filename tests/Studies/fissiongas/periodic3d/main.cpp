/**
 * @file main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Minimal case: conservation of a linear diffusion in a periodic 3D box, in parallel
 * @version 0.2
 * @date 2026-12-13
 *
 * dc/dt = div(D grad c) in the box [0, Lx] x [0, Ly] x [0, Lz] of hexahedra, periodic in x, y
 * and z (SLOTH "InlineSquareWithHexaedres" with translations), as the chemical potential blocks of
 * the monolithic fission-gas scheme: AllenCahn with FreeEnergy 0, Capillary 1 and a constant
 * Mobility D, and TimeDerivative. Initial condition c = 1 + 0.5 sin(2 pi x / Lx) cos(2 pi y / Ly)
 * sin(2 pi z / Lz), periodic, of integral Lx Ly Lz.
 *
 * The integral of c (column c_integral of Saves/Periodic3D/time_specialized.csv, 17 digits) is
 * constant up to the rounding errors, and the solution does not depend on the number of MPI
 * ranks. Default box: the one of test3 with -dx 30 (35 x 40 x 9 hexahedra).
 *
 * -nl: implicit nonlinear mobility D (1 + c^2) (generated class, values at the quadrature points
 * prepared on the whole mesh), and the integral of c also computed by set_integral_coefficients
 * (column c_coef_integral). The integral of c is still conserved exactly.
 *
 * Copyright CEA (c) 2026
 *
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numbers>
#include <string>
#include <tuple>
#include <vector>

#include "./PeriodicCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

struct TestParameters {
  // Geometry and mesh: the box of test3
  double control_lx = 1039.2304845413264;
  double control_ly = 1200.;
  double control_lz = 280.;
  double control_element_size = 30.;

  // Physics: diffusivity, constant or nonlinear D (1 + c^2) mobility
  double control_diffusivity = 100.;
  bool control_nonlinear = false;

  // Time
  double control_time_step = 5.;
  double control_final_time = 20.;

  // Solver diagnostics
  bool control_verbose = false;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  args.AddOption(&p.control_lx, "-lx", "--lx", "Box length in x.");
  args.AddOption(&p.control_ly, "-ly", "--ly", "Box length in y.");
  args.AddOption(&p.control_lz, "-lz", "--lz", "Box length in z.");
  args.AddOption(&p.control_element_size, "-dx", "--element_size",
                 "Approximate size of the hexahedra.");
  args.AddOption(&p.control_diffusivity, "-D", "--diffusivity", "Diffusion coefficient.");
  args.AddOption(&p.control_time_step, "-dt", "--time_step", "Time step.");
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time.");
  args.AddOption(&p.control_verbose, "-v", "--verbose", "-q", "--quiet",
                 "Newton convergence history.");
  args.AddOption(&p.control_nonlinear, "-nl", "--nonlinear", "-lin", "--linear",
                 "Implicit nonlinear mobility D (1 + c^2), or constant mobility D.");

  args.Parse();
  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) args.PrintUsage(mfem::out);
    std::exit(EXIT_FAILURE);
  }
  MFEM_VERIFY(p.control_lx > 0. && p.control_ly > 0. && p.control_lz > 0. &&
                  p.control_element_size > 0. && p.control_diffusivity > 0. &&
                  p.control_time_step > 0. && p.control_final_time > 0.,
              "Lengths, element size, diffusivity and times must be positive.");
  if (mfem::Mpi::WorldRank() == 0) args.PrintOptions(mfem::out);
}

///---------------
/// Main program
///---------------
int main(int argc, char* argv[]) {
  //---------------------------------------
  // Initialize MPI, HYPRE and the device
  //---------------------------------------
  Sloth::Init(argc, argv);  // MPI, HYPRE and device (--device=..., SLOTH_DEVICE)
  //---------------------------------------
  // Profiling start
  Profiling::getInstance().enable();
  //---------------------------------------

  // ################ //
  //   Read options   //
  // ################ //
  TestParameters p;
  mfem::OptionsParser args(argc, argv);
  common_parameters(args, p);
  setVerbosity(p.control_verbose ? Verbosity::Debug : Verbosity::Quiet);

  using namespace Sloth3D;
  // ###########################################
  // ###########################################
  //         Spatial Discretization           //
  // ###########################################
  // ###########################################
  const double lx = p.control_lx;
  const double ly = p.control_ly;
  const double lz = p.control_lz;
  const std::array<double, 3> lengths{lx, ly, lz};
  std::array<int, 3> n;
  for (std::size_t axis = 0; axis < 3; ++axis) {
    n[axis] = std::max(3, static_cast<int>(std::round(lengths[axis] / p.control_element_size)));
  }
  const std::vector<mfem::Vector> translations{
      mfem::Vector({lx, 0., 0.}), mfem::Vector({0., ly, 0.}), mfem::Vector({0., 0., lz})};
  SPA spatial("InlineSquareWithHexaedres", 1, 0, std::make_tuple(n[0], n[1], n[2], lx, ly, lz),
              translations);
  if (mfem::Mpi::WorldRank() == 0) {
    std::cout << "Periodic box " << n[0] << " x " << n[1] << " x " << n[2] << " hexahedra, "
              << mfem::Mpi::WorldSize() << " ranks; exact integral of c: " << lx * ly * lz
              << std::endl;
  }

  // ##############################
  //     Boundary conditions     //
  // ##############################
  auto bcs = BCS(&spatial, Boundary("periodic", 0, "Periodic"));

  // ###########################################
  // ###########################################
  //            Physical models               //
  // ###########################################
  // ###########################################
  // Linear diffusion with the AllenCahn integrator: L (kappa grad c . grad psi + df/dc psi) with
  // f = 0, kappa = 1, L = D (the chemical potential blocks of the monolithic scheme).
  const Coefficient mobility = p.control_nonlinear
                                   ? Coefficient(Glossary::Mobility, Scheme::Implicit,
                                                 PeriodicMobility(p.control_diffusivity))
                                   : Coefficient(Glossary::Mobility, p.control_diffusivity);
  const Coefficients coefficients(Coefficient(Glossary::FreeEnergy, 0.),
                                  Coefficient(Glossary::Capillary, 1.), mobility);

  // ####################
  //     variables     //
  // ####################
  const double two_pi = 2. * std::numbers::pi;
  const auto initial = AnalyticalFunctions<DIM>([=](const mfem::Vector& x, double) {
    return 1. + 0.5 * std::sin(two_pi * x[0] / lx) * std::cos(two_pi * x[1] / ly) *
                    std::sin(two_pi * x[2] / lz);
  });
  auto c = VAR(&spatial, bcs, "c", Glossary::PhaseField, 2, initial);
  auto vars = VARS(c);

  // ###########################################
  // ###########################################
  //      Post-processing                     //
  // ###########################################
  // ###########################################
  const std::map<std::string, std::tuple<double, double>> integrals{{"c", {-1.e30, 1.e30}}};
  auto pst = PST(&spatial, Parameters(Parameter("main_folder_path", "Saves"),
                                      Parameter("calculation_path", "Periodic3D"),
                                      Parameter("frequency", 1000), Parameter("level_of_detail", 1),
                                      Parameter("integral_to_compute", integrals),
                                      Parameter("enable_save_specialized_at_iter", true),
                                      Parameter("csv_precision", 17)));

  // ####################
  //     Problems      //
  // ####################
  SPAS spatials{&spatial};
  TransientOPE oper(spatials, {"AllenCahn"}, TimeScheme::EulerImplicit, "TimeDerivative");
  oper.overload_nl_solver(
      NLSolverType::NEWTON,
      Parameters(Parameter("description", "Newton solver"),
                 Parameter("print_level", p.control_verbose ? 1 : -1), Parameter("iter_max", 20),
                 Parameter("rel_tol", 1.e-12), Parameter("abs_tol", 1.e-14)));
  oper.overload_solver(HypreSolverType::HYPRE_GMRES);
  oper.overload_preconditioner(HyprePreconditionerType::HYPRE_BOOMER_AMG);
  TransientPB problem("Diffusion", oper, vars, {coefficients}, pst);
  if (p.control_nonlinear) {
    Coefficient c_coef(Glossary::PhaseField, Scheme::Implicit, PeriodicValue());
    c_coef.set_name("c_coef");
    problem.set_integral_coefficients({c_coef});
  }

  auto cc = Coupling("Periodic diffusion", problem);

  // ###########################################
  // ###########################################
  //            Time-integration              //
  // ###########################################
  // ###########################################
  auto time_params =
      Parameters(Parameter("initial_time", 0.), Parameter("final_time", p.control_final_time),
                 Parameter("time_step", p.control_time_step));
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
