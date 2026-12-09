// Two-bubble bicrystal variant of Kim et al.'s 1800 K standalone phase-field case.
// Lengths are in nm and times in units of 0.1 s.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include "FissionGasCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

struct TestParameters {
  double radius = 730.;
  double separation = 1800.;  // initially a 340 nm gap between the two circles
  double lx = 6000.;
  double ly = 6000.;
  double dx = 160.;
  double final_time = 4.e7;
  double dt_max = 1.e5;
};

int main(int argc, char* argv[]) {
  TestParameters model;
  constexpr int dim = 2;
  using FECollection = Test<dim>::FECollection;
  using VARS = Test<dim>::VARS;
  using VAR = Test<dim>::VAR;
  using PST = Test<dim>::PST;
  using SPA = Test<dim>::SPA;
  using OPE = TransientOperator<FECollection, dim>;
  using PB = Problem<OPE, VARS, PST>;

  mfem::Mpi::Init(argc, argv);
  mfem::Hypre::Init();
  Profiling::getInstance().enable();
  double dt_min = 1.;
  double dt_ratio = 0.12;
  double source_factor = 1.;
  double diffusion_factor = 1.;
  double mobility_factor = 1.;
  int refinement = 0;
  int frequency = 10;
  bool semi_implicit = false;
  bool verbose = false;
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&model.final_time, "-t", "--final_time", "Final time (units of 0.1 s).");
  args.AddOption(&dt_min, "-dtmin", "--time_step_min", "Minimum time step.");
  args.AddOption(&model.dt_max, "-dtmax", "--time_step_max", "Maximum time step.");
  args.AddOption(&dt_ratio, "-dtr", "--time_step_ratio", "Ratio of time step to current time.");
  args.AddOption(&model.radius, "-r", "--bubble_radius", "Initial bubble radius (nm).");
  args.AddOption(&model.lx, "-lx", "--lx", "Domain width across the grain boundary (nm).");
  args.AddOption(&model.ly, "-ly", "--ly", "Domain length along the grain boundary (nm).");
  args.AddOption(&model.dx, "-dx", "--element_size", "Approximate element size (nm).");
  args.AddOption(&refinement, "-l", "--refinement_level", "Uniform mesh refinement levels.");
  args.AddOption(&frequency, "-freq", "--save_frequency", "Iterations between output saves.");
  args.AddOption(&diffusion_factor, "-df", "--diffusivity_factor", "Scale both diffusivities.");
  args.AddOption(&mobility_factor, "-lf", "--mobility_factor", "Scale interface mobility.");
  args.AddOption(&semi_implicit, "-si", "--semi_implicit", "-fi", "--fully_implicit",
                 "Use the semi-implicit order-parameter free energy.");
  args.AddOption(&verbose, "-v", "--verbose", "-q", "--quiet", "Print solver diagnostics.");
  args.AddOption(&model.separation, "-sep", "--bubble_separation",
                 "Center-to-center distance of the two bubbles (nm).");
  args.AddOption(&source_factor, "-sf", "--source_factor", "Scale both production rates.");
  args.Parse();
  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) args.PrintUsage(mfem::out);
    return EXIT_FAILURE;
  }
  MFEM_VERIFY(model.radius > 0. && model.lx > 2. * model.radius && model.ly > 2. * model.radius &&
                  model.dx > 0.,
              "The bubble radius and element size must be positive and fit the box.");
  MFEM_VERIFY(
      model.separation > 2. * model.radius && model.ly - model.separation > 2. * model.radius,
      "The two bubbles must be initially separate, including across the periodic seam.");
  MFEM_VERIFY(dt_min > 0. && model.dt_max >= dt_min && dt_ratio > 0. && model.final_time > 0. &&
                  refinement >= 0 && frequency > 0 && diffusion_factor > 0. &&
                  mobility_factor > 0. && source_factor >= 0.,
              "Invalid time stepping, mesh refinement, output frequency, or rate scale.");
  if (mfem::Mpi::WorldRank() == 0) args.PrintOptions(mfem::out);
  setVerbosity(verbose ? Verbosity::Debug : Verbosity::Quiet);

  const int nx = std::max(3, static_cast<int>(std::round(model.lx / model.dx)));
  const int ny = std::max(3, static_cast<int>(std::round(model.ly / model.dx)));
  const auto dimensions = std::make_tuple(nx, ny, model.lx, model.ly);
  const std::string mesh_type = "InlineSquareWithQuadrangles";
  // Periodic along the boundary, natural zero flux across it.
  const std::vector<mfem::Vector> translations{mfem::Vector({0., model.ly})};
  const auto boundaries = {Boundary("periodic", 0, "Periodic")};
  SPA spatial(mesh_type, 1, refinement, dimensions, translations);
  auto bcs = BoundaryConditions<FECollection, dim>(&spatial, boundaries);

  const auto profile = [](double distance) { return 0.5 * (1. + std::tanh(2. * distance / 480.)); };
  const double x_boundary = 0.5 * model.lx;
  const std::array<double, 2> centers{0.5 * (model.ly - model.separation),
                                      0.5 * (model.ly + model.separation)};
  const auto bubble = [=](const mfem::Vector& x, double) {
    const double distance = std::min(std::abs(std::remainder(x[1] - centers[0], model.ly)),
                                     std::abs(std::remainder(x[1] - centers[1], model.ly)));
    return profile(model.radius - std::hypot(x[0] - x_boundary, distance));
  };
  const auto grain = [&](double side) {
    return AnalyticalFunctions<dim>([=](const mfem::Vector& x, double t) {
      return (1. - bubble(x, t)) * profile(side * (x[0] - x_boundary));
    });
  };
  auto eta1 = VAR(&spatial, bcs, "eta_m1", Glossary::PhaseField, 2, grain(-1.));
  auto eta2 = VAR(&spatial, bcs, "eta_m2", Glossary::PhaseField, 2, grain(1.));
  auto eta_b =
      VAR(&spatial, bcs, "eta_b0", Glossary::PhaseField, 2, AnalyticalFunctions<dim>(bubble));
  for (auto* eta : {&eta1, &eta2, &eta_b}) eta->set_additional_information("eta");
  auto order_vars = VARS(eta1, eta2, eta_b);
  const auto zero = AnalyticalFunctions<dim>([](const mfem::Vector&, double) { return 0.; });
  auto muv = VAR(&spatial, bcs, "mu_v", Glossary::ChemicalPotential, 2, zero);
  auto mug = VAR(&spatial, bcs, "mu_g", Glossary::ChemicalPotential, 2, zero);
  muv.set_additional_information("mu");
  mug.set_additional_information("mu");
  auto vacancy_vars = VARS(muv);
  auto gas_vars = VARS(mug);

  const Coefficient free_energy =
      semi_implicit ? Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit, FgFreeEnergySI())
                    : Coefficient(Glossary::FreeEnergy, Scheme::Implicit, FgFreeEnergy());
  const Coefficients order_coefficients(
      free_energy, Coefficient(Glossary::Capillary, 8.4375),
      Coefficient(Glossary::Mobility, 1.2544e-4 * mobility_factor),
      Coefficient(Glossary::GradEnergy, Scheme::Implicit, FgGradEnergy()));

  // The new phase fractions go into susceptibility and transport. With density
  // evaluated at the old mu, the phase-change term completes the density increment.
  const double gas_source = 2.725e-10;  // 1.09e19 fissions/(m³ s) times 0.25 Xe/fission
  const double vacancy_source = 4. * gas_source;
  const auto transport_coefficients = [&](const std::shared_ptr<FunctionCoefficient>& density,
                                          double source) {
    return Coefficients(Coefficient(Glossary::Susceptibility, Scheme::Implicit, FgSusceptibility()),
                        Coefficient(Glossary::Diffusivity, Scheme::Implicit,
                                    FgSusceptibility(0.23 * diffusion_factor)),
                        Coefficient(Glossary::Density, Scheme::Explicit, density),
                        Coefficient(Glossary::SourceTerm, Scheme::Explicit,
                                    FgMatrixFraction(source * source_factor)),
                        Coefficient(Glossary::FreeEnergy, Scheme::Implicit, density));
  };

  const std::map<std::string, std::tuple<double, double>> integrals{
      {"eta_b0", {-1.1, 1.1}}, {"mu_v", {-1.e30, 1.e30}}, {"mu_g", {-1.e30, 1.e30}}};

  auto post =
      PST(&spatial,
          Parameters(Parameter("main_folder_path", "Saves"),
                     Parameter("calculation_path", "Bubbles"), Parameter("frequency", frequency),
                     Parameter("level_of_detail", 1), Parameter("enable_compute_energies", true),
                     Parameter("integral_to_compute", integrals),
                     Parameter("enable_save_specialized_at_iter", true)));

  const std::vector<SPA*> order_spatials(3, &spatial);
  const std::vector<SPA*> transport_spatials{&spatial};

  OPE order(order_spatials, {"AllenCahn"}, TimeScheme::EulerImplicit, "TimeDerivative");
  OPE vacancy(transport_spatials, {"Fick", "PhaseChangeSource", "SourceTerm"},
              TimeScheme::EulerImplicit, "MassTimeDerivative");
  OPE gas(transport_spatials, {"Fick", "PhaseChangeSource", "SourceTerm"},
          TimeScheme::EulerImplicit, "MassTimeDerivative");

  const auto newton = Parameters(
      Parameter("description", "Newton solver"), Parameter("print_level", verbose ? 1 : -1),
      Parameter("iter_max", 100), Parameter("rel_tol", 1.e-10), Parameter("abs_tol", 1.e-14));

  for (auto* op : {&order, &vacancy, &gas}) {
    op->overload_nl_solver(NLSolverType::NEWTON, newton);
    op->overload_solver(HypreSolverType::HYPRE_GMRES);
    op->overload_preconditioner(HyprePreconditionerType::HYPRE_ILU);
  }

  PB order_problem("OrderParameters", order, order_vars,
                   {order_coefficients, order_coefficients, order_coefficients}, post, vacancy_vars,
                   gas_vars);
  PB vacancy_problem("MuVac", vacancy, vacancy_vars,
                     {transport_coefficients(std::make_shared<FgDensityVac>(), vacancy_source)},
                     post, order_vars);
  PB gas_problem("MuGas", gas, gas_vars,
                 {transport_coefficients(std::make_shared<FgDensityGas>(), gas_source)}, post,
                 order_vars);
  Coefficient bubble_fraction(Glossary::PhaseField, Scheme::Implicit, SwitchingFunctionBubble());
  bubble_fraction.set_name("h_b");
  Coefficient matrix_fraction(Glossary::PhaseField, Scheme::Implicit, FgMatrixFraction());
  matrix_fraction.set_name("h_m");
  gas_problem.set_vtk_coefficients({bubble_fraction, matrix_fraction});

  auto coupling =
      Coupling("Two intergranular bubbles", order_problem, vacancy_problem, gas_problem);
  const std::function<double(double)> step = [&](double time) {
    return std::clamp(dt_ratio * time, dt_min, model.dt_max);
  };
  auto time = TimeDiscretization(
      step,
      Parameters(Parameter("initial_time", 0.), Parameter("final_time", model.final_time),
                 Parameter("vtk_unified", true)),
      coupling);
  time.solve();
  Profiling::getInstance().print();
  mfem::Mpi::Finalize();
  return EXIT_SUCCESS;
}
