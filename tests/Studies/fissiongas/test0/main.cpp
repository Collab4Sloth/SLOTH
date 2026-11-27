/**
 * @file main.cpp
 * @brief 2018 Aagesen morphology relaxation: one particle on a grain boundary.
 *
 * Reproduces Sec. III.A of Aagesen, Gao, Schwen, and Ahmed, "Grand-potential-based
 * phase-field model for multiple phases, grains, and chemical components",
 * Phys. Rev. E 98, 023309 (2018): a circular particle of radius r = 10 on
 * the boundary between two beta grains in a 40 x 40 domain with dx = dy = 0.5,
 * no-flux boundaries, kappa = m = 1, gamma_alpha-beta = 4.5, gamma_beta-beta = 1.5.
 * Young's equation then gives the full dihedral angle phi = 135 deg.
 */
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "./FissionGasCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

struct TestParameters {
  double final_time = 100.;
  double time_step = 1.;
  double radius = 10.;
  double lx = 40.;
  double ly = 40.;
  double dx = 0.5;
  double width = 4.;  // diffuse initial interface, in model units
  int refinement_level = 0;
  int save_frequency = 10;
};

int main(int argc, char* argv[]) {
  setVerbosity(Verbosity::Quiet);
  mfem::Mpi::Init(argc, argv);
  mfem::Hypre::Init();
  Profiling::getInstance().enable();

  TestParameters p;
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&p.final_time, "-t", "--final_time", "Final time (model units).");
  args.AddOption(&p.time_step, "-dt", "--time_step", "Constant time step.");
  args.AddOption(&p.radius, "-r", "--radius", "Initial particle radius.");
  args.AddOption(&p.lx, "-lx", "--lx", "Domain width.");
  args.AddOption(&p.ly, "-ly", "--ly", "Domain height.");
  args.AddOption(&p.dx, "-dx", "--element_size", "Uniform element size.");
  args.AddOption(&p.width, "-w", "--width", "Initial diffuse interface width.");
  args.AddOption(&p.refinement_level, "-l", "--refinement_level", "Uniform refinement levels.");
  args.AddOption(&p.save_frequency, "-freq", "--save_frequency", "Steps between saves.");
  args.Parse();
  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) args.PrintUsage(mfem::out);
    return EXIT_FAILURE;
  }
  MFEM_VERIFY(p.time_step > 0. && p.final_time > 0. && p.radius > 0. &&
                  p.lx > 2. * p.radius && p.ly > 2. * p.radius && p.dx > 0. &&
                  p.width > 0. && p.refinement_level >= 0 && p.save_frequency > 0,
              "Invalid geometry, time step, or output settings.");
  if (mfem::Mpi::WorldRank() == 0) args.PrintOptions(mfem::out);

  constexpr int DIM = 2;
  using FECollection = Test<DIM>::FECollection;
  using VARS = Test<DIM>::VARS;
  using VAR = Test<DIM>::VAR;
  using PST = Test<DIM>::PST;
  using SPA = Test<DIM>::SPA;
  using OPE = TransientOperator<FECollection, DIM>;
  using PB = Problem<OPE, VARS, PST>;

  const int nx = static_cast<int>(std::round(p.lx / p.dx));
  const int ny = static_cast<int>(std::round(p.ly / p.dx));
  SPA spatial("InlineSquareWithQuadrangles", 1, p.refinement_level,
              std::make_tuple(nx, ny, p.lx, p.ly));
  const auto boundaries = {Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                           Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann")};
  auto bcs = BoundaryConditions<FECollection, DIM>(&spatial, boundaries);

  // appa = m = 1, so the Allen-Cahn mobility is L = 1.
  const double kappa = 1.;
  const double mobility = 1.;
  const Coefficients coefficients(
      Coefficient(Glossary::FreeEnergy, Scheme::Implicit, MultiWellAagesen2018()),
      Coefficient(Glossary::Capillary, kappa),
      Coefficient(Glossary::Mobility, mobility),
      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradEnergyAagesen2018()));

  const double x_gb = 0.5 * p.lx;
  const double y_gb = 0.5 * p.ly;
  const auto particle = [&](const mfem::Vector& x, double) {
    const double r = std::hypot(x[0] - x_gb, x[1] - y_gb);
    return 0.5 * (1. - std::tanh(2. * (r - p.radius) / p.width));
  };
  const auto grain_left = [&](const mfem::Vector& x, double t) {
    return (1. - particle(x, t)) * 0.5 * (1. - std::tanh(2. * (x[0] - x_gb) / p.width));
  };
  const auto grain_right = [&](const mfem::Vector& x, double t) {
    return (1. - particle(x, t)) * 0.5 * (1. + std::tanh(2. * (x[0] - x_gb) / p.width));
  };

  auto eta_a = VAR(&spatial, bcs, "eta_a", Glossary::PhaseField, 2,
                   AnalyticalFunctions<DIM>(particle));
  auto eta_b1 = VAR(&spatial, bcs, "eta_b1", Glossary::PhaseField, 2,
                    AnalyticalFunctions<DIM>(grain_left));
  auto eta_b2 = VAR(&spatial, bcs, "eta_b2", Glossary::PhaseField, 2,
                    AnalyticalFunctions<DIM>(grain_right));
  for (auto* eta : {&eta_a, &eta_b1, &eta_b2}) eta->set_additional_information("eta");
  auto vars = VARS(eta_a, eta_b1, eta_b2);

  const std::map<std::string, std::tuple<double, double>> integrals{{"eta_a", {-1.1, 1.1}}};
  auto post = PST(&spatial,
                  Parameters(Parameter("main_folder_path", "Saves"),
                             Parameter("calculation_path", "Morphology"),
                             Parameter("frequency", p.save_frequency),
                             Parameter("level_of_detail", 1),
                             Parameter("enable_compute_energies", true),
                             Parameter("integral_to_compute", integrals),
                             Parameter("enable_save_specialized_at_iter", true)));

  std::vector<SPA*> spatials{&spatial, &spatial, &spatial};
  OPE oper(spatials, {"AllenCahn"}, TimeScheme::EulerImplicit, "TimeDerivative");
  oper.overload_nl_solver(NLSolverType::NEWTON,
                          Parameters(Parameter("description", "Newton solver"),
                                     Parameter("print_level", -1),
                                     Parameter("iter_max", 100), Parameter("rel_tol", 1.e-10),
                                     Parameter("abs_tol", 1.e-14)));
  PB problem("Morphology", oper, vars, {coefficients, coefficients, coefficients}, post);
  auto coupling = Coupling("Grain-boundary relaxation", problem);
  auto time = TimeDiscretization(
      Parameters(Parameter("initial_time", 0.), Parameter("final_time", p.final_time),
                 Parameter("time_step", p.time_step), Parameter("vtk_unified", true)),
      coupling);
  time.solve();

  Profiling::getInstance().print();
  mfem::Mpi::Finalize();
  return EXIT_SUCCESS;
}
