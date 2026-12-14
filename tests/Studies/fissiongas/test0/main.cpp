/**
 * @file main.cpp
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Morphology relaxation of Aagesen et al. (2018): one particle on a grain boundary
 * @version 0.2
 * @date 2026-12-12
 *
 * Reproduces Sec. III.A of Aagesen, Gao, Schwen, and Ahmed, "Grand-potential-based phase-field
 * model for multiple phases, grains, and chemical components", Phys. Rev. E 98, 023309 (2018): a
 * circular particle of radius r = 10 on the boundary between two beta grains in a 40 x 40 domain
 * with dx = dy = 0.5, no-flux boundaries, kappa = m = 1, gamma_alpha-beta = 4.5,
 * gamma_beta-beta = 1.5. Young's equation then gives the full dihedral angle phi = 135 deg.
 *
 * Copyright CEA (c) 2026
 *
 */
#include <cmath>
#include <cstdlib>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "./FissionGasCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

struct TestParameters {
  // Geometry and mesh
  double control_radius = 10.;
  double control_lx = 40.;
  double control_ly = 40.;
  double control_element_size = 0.5;
  int control_refinement_level = 0;
  // Initial diffuse interface width, in model units
  double control_width = 4.;

  // Time
  double control_final_time = 100.;
  double control_time_step = 1.;

  // Post-processing
  int control_save_frequency = 10;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time (model units).");
  args.AddOption(&p.control_time_step, "-dt", "--time_step", "Constant time step.");
  args.AddOption(&p.control_radius, "-r", "--radius", "Initial particle radius.");
  args.AddOption(&p.control_lx, "-lx", "--lx", "Domain width.");
  args.AddOption(&p.control_ly, "-ly", "--ly", "Domain height.");
  args.AddOption(&p.control_element_size, "-dx", "--element_size", "Uniform element size.");
  args.AddOption(&p.control_width, "-w", "--width", "Initial diffuse interface width.");
  args.AddOption(&p.control_refinement_level, "-l", "--refinement_level",
                 "Uniform refinement levels.");
  args.AddOption(&p.control_save_frequency, "-freq", "--save_frequency", "Steps between saves.");

  args.Parse();
  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) args.PrintUsage(mfem::out);
    std::exit(EXIT_FAILURE);
  }
  MFEM_VERIFY(p.control_time_step > 0. && p.control_final_time > 0. && p.control_radius > 0. &&
                  p.control_lx > 2. * p.control_radius && p.control_ly > 2. * p.control_radius &&
                  p.control_element_size > 0. && p.control_width > 0. &&
                  p.control_refinement_level >= 0 && p.control_save_frequency > 0,
              "Invalid geometry, time step, or output settings.");
  if (mfem::Mpi::WorldRank() == 0) args.PrintOptions(mfem::out);
}

///---------------
/// Main program
///---------------
int main(int argc, char* argv[]) {
  setVerbosity(Verbosity::Quiet);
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

  using namespace Sloth2D;
  // ###########################################
  // ###########################################
  //         Spatial Discretization           //
  // ###########################################
  // ###########################################
  const int nx = static_cast<int>(std::round(p.control_lx / p.control_element_size));
  const int ny = static_cast<int>(std::round(p.control_ly / p.control_element_size));
  SPA spatial("InlineSquareWithQuadrangles", 1, p.control_refinement_level,
              std::make_tuple(nx, ny, p.control_lx, p.control_ly));

  // ##############################
  //     Boundary conditions     //
  // ##############################
  auto bcs = BCS(&spatial, Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                 Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann"));

  // ###########################################
  // ###########################################
  //            Physical models               //
  // ###########################################
  // ###########################################
  // kappa = m = 1, so the Allen-Cahn mobility is L = 1.
  const double kappa = 1.;
  const double mobility = 1.;
  const Coefficients coefficients(
      Coefficient(Glossary::FreeEnergy, Scheme::Implicit, MultiWellAagesen2018()),
      Coefficient(Glossary::Capillary, kappa), Coefficient(Glossary::Mobility, mobility),
      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradEnergyAagesen2018()));

  // ####################
  //     variables     //
  // ####################
  // Particle (eta_a) of radius r centered on the vertical grain boundary x = lx / 2 between the
  // grains eta_b1 (left) and eta_b2 (right), tanh profiles of width w
  const double x_gb = 0.5 * p.control_lx;
  const double y_gb = 0.5 * p.control_ly;
  const auto particle = [&](const mfem::Vector& x, double) {
    const double r = std::hypot(x[0] - x_gb, x[1] - y_gb);
    return 0.5 * (1. - std::tanh(2. * (r - p.control_radius) / p.control_width));
  };
  const auto grain_left = [&](const mfem::Vector& x, double t) {
    return (1. - particle(x, t)) * 0.5 * (1. - std::tanh(2. * (x[0] - x_gb) / p.control_width));
  };
  const auto grain_right = [&](const mfem::Vector& x, double t) {
    return (1. - particle(x, t)) * 0.5 * (1. + std::tanh(2. * (x[0] - x_gb) / p.control_width));
  };

  auto eta_a =
      VAR(&spatial, bcs, "eta_a", Glossary::PhaseField, 2, AnalyticalFunctions<DIM>(particle));
  auto eta_b1 =
      VAR(&spatial, bcs, "eta_b1", Glossary::PhaseField, 2, AnalyticalFunctions<DIM>(grain_left));
  auto eta_b2 =
      VAR(&spatial, bcs, "eta_b2", Glossary::PhaseField, 2, AnalyticalFunctions<DIM>(grain_right));
  for (auto* eta : {&eta_a, &eta_b1, &eta_b2}) eta->set_additional_information("eta");
  auto vars = VARS(eta_a, eta_b1, eta_b2);

  // ###########################################
  // ###########################################
  //      Post-processing                     //
  // ###########################################
  // ###########################################
  const std::map<std::string, std::tuple<double, double>> integrals{{"eta_a", {-1.1, 1.1}}};
  auto pst = PST(&spatial, Parameters(Parameter("main_folder_path", "Saves"),
                                      Parameter("calculation_path", "Morphology"),
                                      Parameter("frequency", p.control_save_frequency),
                                      Parameter("level_of_detail", 1),
                                      Parameter("enable_compute_energies", true),
                                      Parameter("integral_to_compute", integrals),
                                      Parameter("enable_save_specialized_at_iter", true)));

  // ####################
  //     Problems      //
  // ####################
  // Three order parameters, one Allen-Cahn operator, the same coefficients for each
  SPAS spatials{&spatial, &spatial, &spatial};
  TransientOPE oper(spatials, {"AllenCahn"}, TimeScheme::EulerImplicit, "TimeDerivative");
  oper.overload_nl_solver(NLSolverType::NEWTON,
                          Parameters(Parameter("description", "Newton solver"),
                                     Parameter("print_level", -1), Parameter("iter_max", 100),
                                     Parameter("rel_tol", 1.e-10), Parameter("abs_tol", 1.e-14)));
  TransientPB problem("Morphology", oper, vars, {coefficients, coefficients, coefficients}, pst);

  auto cc = Coupling("Grain-boundary relaxation", problem);

  // ###########################################
  // ###########################################
  //            Time-integration              //
  // ###########################################
  // ###########################################
  auto time_params =
      Parameters(Parameter("initial_time", 0.), Parameter("final_time", p.control_final_time),
                 Parameter("time_step", p.control_time_step), Parameter("vtk_unified", true));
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
