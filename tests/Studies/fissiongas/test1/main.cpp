/**
 * @file main.cpp
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Two intergranular bubbles in a bicrystal, Kim et al.'s 1800 K standalone phase-field case,
 * staged or monolithic scheme
 * @version 0.2
 * @date 2026-12-13
 *
 * Two-bubble bicrystal variant of the 1800 K standalone phase-field case of Kim et al., Materials
 * Theory 6:7 (2022): two bubbles of radius 730 nm on a grain boundary, periodic along the boundary
 * and with zero flux across it. Staged scheme (order parameters, then mu_v, then mu_g; CTest
 * references) or monolithic scheme (-mono: all the unknowns in one Newton, fully implicit
 * order-parameter free energy; implicit Euler, or conservative BDF2 with -mbdf2).
 *
 * Lengths are in nm and times in units of 0.1 s.
 *
 * Copyright CEA (c) 2026
 *
 */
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
  // Geometry and mesh
  double control_radius = 730.;
  double control_separation = 1800.;  // initially a 340 nm gap between the two circles
  double control_lx = 6000.;
  double control_ly = 6000.;
  double control_element_size = 160.;
  int control_refinement_level = 0;

  // Model scalings
  double control_source_factor = 1.;
  double control_diffusivity_factor = 1.;
  double control_mobility_factor = 1.;
  // Semi-implicit treatment of the products of distinct order parameters (staged scheme)
  bool control_semi_implicit = false;

  // Schemes. Staged scheme (order parameters, then mu_v, then mu_g; CTest references) or
  // monolithic scheme (all the unknowns in one Newton, fully implicit order-parameter free energy)
  bool control_monolithic = false;
  // Time scheme of the monolithic scheme: implicit Euler (default) or conservative BDF2, with
  // implicit production rates (explicit, they would limit BDF2 to the first order)
  bool control_mono_bdf2 = false;

  // Time: dt = dt_ratio * t, bounded by [dt_min, dt_max]
  double control_final_time = 4.e7;
  double control_dt_min = 1.;
  double control_dt_max = 1.e5;
  double control_dt_ratio = 0.12;

  // Post-processing and solver diagnostics
  int control_save_frequency = 10;
  bool control_verbose = false;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time (units of 0.1 s).");
  args.AddOption(&p.control_dt_min, "-dtmin", "--time_step_min", "Minimum time step.");
  args.AddOption(&p.control_dt_max, "-dtmax", "--time_step_max", "Maximum time step.");
  args.AddOption(&p.control_dt_ratio, "-dtr", "--time_step_ratio",
                 "Ratio of time step to current time.");
  args.AddOption(&p.control_radius, "-r", "--bubble_radius", "Initial bubble radius (nm).");
  args.AddOption(&p.control_lx, "-lx", "--lx", "Domain width across the grain boundary (nm).");
  args.AddOption(&p.control_ly, "-ly", "--ly", "Domain length along the grain boundary (nm).");
  args.AddOption(&p.control_element_size, "-dx", "--element_size",
                 "Approximate element size (nm).");
  args.AddOption(&p.control_refinement_level, "-l", "--refinement_level",
                 "Uniform mesh refinement levels.");
  args.AddOption(&p.control_save_frequency, "-freq", "--save_frequency",
                 "Iterations between output saves.");
  args.AddOption(&p.control_diffusivity_factor, "-df", "--diffusivity_factor",
                 "Scale both diffusivities.");
  args.AddOption(&p.control_mobility_factor, "-lf", "--mobility_factor",
                 "Scale interface mobility.");
  args.AddOption(&p.control_semi_implicit, "-si", "--semi_implicit", "-fi", "--fully_implicit",
                 "Use the semi-implicit order-parameter free energy.");
  args.AddOption(&p.control_verbose, "-v", "--verbose", "-q", "--quiet",
                 "Print solver diagnostics.");
  args.AddOption(&p.control_monolithic, "-mono", "--monolithic", "-staged", "--staged",
                 "Monolithic scheme (one Newton for eta and mu) or staged scheme.");
  args.AddOption(&p.control_mono_bdf2, "-mbdf2", "--mono_bdf2", "-meuler", "--mono_euler_implicit",
                 "Time scheme of the monolithic scheme: conservative BDF2 or implicit Euler.");
  args.AddOption(&p.control_separation, "-sep", "--bubble_separation",
                 "Center-to-center distance of the two bubbles (nm).");
  args.AddOption(&p.control_source_factor, "-sf", "--source_factor",
                 "Scale both production rates.");

  args.Parse();
  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) args.PrintUsage(mfem::out);
    std::exit(EXIT_FAILURE);
  }
  MFEM_VERIFY(p.control_radius > 0. && p.control_lx > 2. * p.control_radius &&
                  p.control_ly > 2. * p.control_radius && p.control_element_size > 0.,
              "The bubble radius and element size must be positive and fit the box.");
  MFEM_VERIFY(p.control_separation > 2. * p.control_radius &&
                  p.control_ly - p.control_separation > 2. * p.control_radius,
              "The two bubbles must be initially separate, including across the periodic seam.");
  MFEM_VERIFY(p.control_dt_min > 0. && p.control_dt_max >= p.control_dt_min &&
                  p.control_dt_ratio > 0. && p.control_final_time > 0. &&
                  p.control_refinement_level >= 0 && p.control_save_frequency > 0 &&
                  p.control_diffusivity_factor > 0. && p.control_mobility_factor > 0. &&
                  p.control_source_factor >= 0.,
              "Invalid time stepping, mesh refinement, output frequency, or rate scale.");
  MFEM_VERIFY(!(p.control_monolithic && p.control_semi_implicit),
              "The monolithic scheme uses the fully implicit free energy (-fi).");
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

  using namespace Sloth2D;
  // ###########################################
  // ###########################################
  //         Spatial Discretization           //
  // ###########################################
  // ###########################################
  const double lx = p.control_lx;
  const double ly = p.control_ly;
  const int nx = std::max(3, static_cast<int>(std::round(lx / p.control_element_size)));
  const int ny = std::max(3, static_cast<int>(std::round(ly / p.control_element_size)));
  // Periodic along the boundary, natural zero flux across it.
  const std::vector<mfem::Vector> translations{mfem::Vector({0., ly})};
  SPA spatial("InlineSquareWithQuadrangles", 1, p.control_refinement_level,
              std::make_tuple(nx, ny, lx, ly), translations);

  // ##############################
  //     Boundary conditions     //
  // ##############################
  auto bcs = BCS(&spatial, Boundary("periodic", 0, "Periodic"));

  // ###########################################
  // ###########################################
  //            Physical models               //
  // ###########################################
  // ###########################################
  // Kim et al. (2022), 1800 K: kappa = 8.4375, L = 1.2544e-4, D_v = D_g = 0.23, production rate of
  // the gas atoms 1.09e19 fissions/(m3 s) times 0.25 Xe/fission, four vacancies per gas atom
  const double kappa = 8.4375;
  const double mobility = 1.2544e-4 * p.control_mobility_factor;
  const double diffusivity = 0.23 * p.control_diffusivity_factor;
  const double gas_source = 2.725e-10;
  const double vacancy_source = 4. * gas_source;

  // ####################
  //     variables     //
  // ####################
  // Two bubbles centered on the grain boundary x = lx / 2, at a distance separation along it
  // (periodic images included); grain m1 on the left, m2 on the right, profiles of width 480 nm
  const auto profile = [](double distance) { return 0.5 * (1. + std::tanh(2. * distance / 480.)); };
  const double radius = p.control_radius;
  const double x_boundary = 0.5 * lx;
  const std::array<double, 2> centers{0.5 * (ly - p.control_separation),
                                      0.5 * (ly + p.control_separation)};
  const auto bubble = [=](const mfem::Vector& x, double) {
    const double distance = std::min(std::abs(std::remainder(x[1] - centers[0], ly)),
                                     std::abs(std::remainder(x[1] - centers[1], ly)));
    return profile(radius - std::hypot(x[0] - x_boundary, distance));
  };
  const auto grain = [&](double side) {
    return AnalyticalFunctions<DIM>([=](const mfem::Vector& x, double t) {
      return (1. - bubble(x, t)) * profile(side * (x[0] - x_boundary));
    });
  };
  auto eta1 = VAR(&spatial, bcs, "eta_m1", Glossary::PhaseField, 2, grain(-1.));
  auto eta2 = VAR(&spatial, bcs, "eta_m2", Glossary::PhaseField, 2, grain(1.));
  auto eta_b =
      VAR(&spatial, bcs, "eta_b0", Glossary::PhaseField, 2, AnalyticalFunctions<DIM>(bubble));
  for (auto* eta : {&eta1, &eta2, &eta_b}) eta->set_additional_information("eta");
  auto order_vars = VARS(eta1, eta2, eta_b);
  // mu = 0 puts each phase at its own equilibrium composition
  const auto zero = AnalyticalFunctions<DIM>([](const mfem::Vector&, double) { return 0.; });
  auto muv = VAR(&spatial, bcs, "mu_v", Glossary::ChemicalPotential, 2, zero);
  auto mug = VAR(&spatial, bcs, "mu_g", Glossary::ChemicalPotential, 2, zero);
  muv.set_additional_information("mu");
  mug.set_additional_information("mu");
  auto vacancy_vars = VARS(muv);
  auto gas_vars = VARS(mug);

  // ###########################################
  // ###########################################
  //      Post-processing                     //
  // ###########################################
  // ###########################################
  const std::map<std::string, std::tuple<double, double>> integrals{
      {"eta_b0", {-1.1, 1.1}}, {"mu_v", {-1.e30, 1.e30}}, {"mu_g", {-1.e30, 1.e30}}};

  // ###########################################
  // ###########################################
  //      Solvers and time-integration        //
  // ###########################################
  // ###########################################
  const auto newton =
      Parameters(Parameter("description", "Newton solver"),
                 Parameter("print_level", p.control_verbose ? 1 : -1), Parameter("iter_max", 100),
                 Parameter("rel_tol", 1.e-10), Parameter("abs_tol", 1.e-14));

  const std::function<double(double)> step = [&](double time) {
    return std::clamp(p.control_dt_ratio * time, p.control_dt_min, p.control_dt_max);
  };
  const auto time_params =
      Parameters(Parameter("initial_time", 0.), Parameter("final_time", p.control_final_time),
                 Parameter("vtk_unified", true));

  // ####################
  //     Problems      //
  // ####################
  if (p.control_monolithic) {
    // Monolithic scheme: eta_m1, eta_m2, eta_b0, mu_v and mu_g solved together (one Newton),
    // implicit Euler.
    // - AllenCahn on the five blocks: L (kappa grad eta . grad psi + d omega/d eta psi) for the
    //   order parameters; M_s grad mu_s . grad psi for mu_v and mu_g (Capillary 1, FreeEnergy 0,
    //   Mobility M_s = D chi);
    // - SourceTerm: production s_s^0 h_m (explicit) for mu_v and mu_g, zero for eta;
    // - GrandPotentialTimeDerivative: d eta/dt for the order parameters, (rho_s(u) - rho_s(u_old))
    //   / dt for mu_v and mu_g, rho_s = -d omega/d mu_s (omega: GrandPotential of block 0),
    //   exact discrete conservation of the species up to the source.
    const Coefficient omega(Glossary::FreeEnergy, Scheme::Implicit, FgGrandPotential());
    const Coefficient no_source(Glossary::SourceTerm, 0.);
    const auto eta_coefficients = [&](const bool with_grand_potential) {
      Coefficients c(
          omega, Coefficient(Glossary::Capillary, kappa), Coefficient(Glossary::Mobility, mobility),
          Coefficient(Glossary::GradEnergy, Scheme::Implicit, FgGradEnergy()), no_source);
      if (with_grand_potential) {
        c.add(Coefficient(Glossary::GrandPotential, Scheme::Implicit, FgGrandPotential()));
      }
      return c;
    };
    const auto mu_coefficients = [&](const double source) {
      return Coefficients(
          Coefficient(Glossary::FreeEnergy, 0.), Coefficient(Glossary::Capillary, 1.),
          Coefficient(Glossary::Mobility, Scheme::Implicit, FgSusceptibilityMono(diffusivity)),
          Coefficient(Glossary::SourceTerm,
                      p.control_mono_bdf2 ? Scheme::Implicit : Scheme::Explicit,
                      FgMatrixFractionMono(source * p.control_source_factor)));
    };

    auto pst = PST(
        &spatial,
        Parameters(
            Parameter("main_folder_path", p.control_mono_bdf2 ? "SavesMonoBDF2" : "SavesMono"),
            Parameter("calculation_path", "Bubbles"),
            Parameter("frequency", p.control_save_frequency), Parameter("level_of_detail", 1),
            Parameter("enable_compute_energies", true), Parameter("integral_to_compute", integrals),
            Parameter("enable_save_specialized_at_iter", true), Parameter("csv_precision", 17)));

    auto mono_vars = VARS(eta1, eta2, eta_b, muv, mug);
    const SPAS mono_spatials(5, &spatial);
    TransientOPE oper(mono_spatials, {"AllenCahn", "SourceTerm"},
                      Parameters(Parameter("species_number", 2)),
                      p.control_mono_bdf2 ? TimeScheme::BDF2 : TimeScheme::EulerImplicit,
                      "GrandPotentialTimeDerivative");
    // The species rows hold (rho(u) - rho(u_old)) / dt with rho ~ c_eq / Va: the residual has a
    // round-off floor (~1e-11 at dt = 10, ~1e-10 at dt = 1) above abs_tol. Stop when the residual
    // stagnates below 1e-6 ||r_0|| (round_off_control, see NewtonRoundOffController)
    oper.overload_nl_solver(NLSolverType::NEWTON, newton + Parameter("round_off_control", true));
    // Indefinite system (convex in eta, concave in mu): GMRES with BoomerAMG
    oper.overload_solver(HypreSolverType::HYPRE_GMRES);
    oper.overload_preconditioner(HyprePreconditionerType::HYPRE_BOOMER_AMG);
    TransientPB problem("Monolithic", oper, mono_vars,
                        {eta_coefficients(true), eta_coefficients(false), eta_coefficients(false),
                         mu_coefficients(vacancy_source), mu_coefficients(gas_source)},
                        pst);

    Coefficient bubble_fraction(Glossary::PhaseField, Scheme::Implicit,
                                SwitchingFunctionBubbleMono());
    bubble_fraction.set_name("h_b");
    Coefficient matrix_fraction(Glossary::PhaseField, Scheme::Implicit, FgMatrixFractionMono());
    matrix_fraction.set_name("h_m");
    problem.set_vtk_coefficients({bubble_fraction, matrix_fraction});

    // Inventories of the species, integrated at the integration points of the assembly: with
    // -sf 0, conserved to the Newton tolerance (columns rho_v_integral and rho_g_integral).
    Coefficient rho_v(Glossary::Density, Scheme::Implicit, FgDensityVacMono());
    rho_v.set_name("rho_v");
    Coefficient rho_g(Glossary::Density, Scheme::Implicit, FgDensityGasMono());
    rho_g.set_name("rho_g");
    problem.set_integral_coefficients({rho_v, rho_g});

    auto cc = Coupling("Two intergranular bubbles", problem);
    auto time = TimeDiscretization(step, time_params, cc);
    time.solve();
  } else {
    const Coefficient free_energy =
        p.control_semi_implicit
            ? Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit, FgFreeEnergySI())
            : Coefficient(Glossary::FreeEnergy, Scheme::Implicit, FgFreeEnergy());
    const Coefficients order_coefficients(
        free_energy, Coefficient(Glossary::Capillary, kappa),
        Coefficient(Glossary::Mobility, mobility),
        Coefficient(Glossary::GradEnergy, Scheme::Implicit, FgGradEnergy()));

    // The new phase fractions go into susceptibility and transport. With density
    // evaluated at the old mu, the phase-change term completes the density increment.
    const auto transport_coefficients = [&](const std::shared_ptr<FunctionCoefficient>& density,
                                            double source) {
      return Coefficients(
          Coefficient(Glossary::Susceptibility, Scheme::Implicit, FgSusceptibility()),
          Coefficient(Glossary::Diffusivity, Scheme::Implicit, FgSusceptibility(diffusivity)),
          Coefficient(Glossary::Density, Scheme::Explicit, density),
          Coefficient(Glossary::SourceTerm, Scheme::Explicit,
                      FgMatrixFraction(source * p.control_source_factor)),
          Coefficient(Glossary::FreeEnergy, Scheme::Implicit, density));
    };

    auto pst = PST(
        &spatial,
        Parameters(Parameter("main_folder_path", "Saves"), Parameter("calculation_path", "Bubbles"),
                   Parameter("frequency", p.control_save_frequency),
                   Parameter("level_of_detail", 1), Parameter("enable_compute_energies", true),
                   Parameter("integral_to_compute", integrals),
                   Parameter("enable_save_specialized_at_iter", true)));

    const SPAS order_spatials(3, &spatial);
    const SPAS transport_spatials{&spatial};

    TransientOPE order(order_spatials, {"AllenCahn"}, TimeScheme::EulerImplicit, "TimeDerivative");
    TransientOPE vacancy(transport_spatials, {"Fick", "PhaseChangeSource", "SourceTerm"},
                         TimeScheme::EulerImplicit, "MassTimeDerivative");
    TransientOPE gas(transport_spatials, {"Fick", "PhaseChangeSource", "SourceTerm"},
                     TimeScheme::EulerImplicit, "MassTimeDerivative");

    for (auto* op : {&order, &vacancy, &gas}) {
      op->overload_nl_solver(NLSolverType::NEWTON, newton);
      op->overload_solver(HypreSolverType::HYPRE_GMRES);
      op->overload_preconditioner(HyprePreconditionerType::HYPRE_ILU);
    }

    TransientPB order_problem("OrderParameters", order, order_vars,
                              {order_coefficients, order_coefficients, order_coefficients}, pst,
                              vacancy_vars, gas_vars);
    TransientPB vacancy_problem(
        "MuVac", vacancy, vacancy_vars,
        {transport_coefficients(std::make_shared<FgDensityVac>(), vacancy_source)}, pst,
        order_vars);
    TransientPB gas_problem("MuGas", gas, gas_vars,
                            {transport_coefficients(std::make_shared<FgDensityGas>(), gas_source)},
                            pst, order_vars);
    Coefficient bubble_fraction(Glossary::PhaseField, Scheme::Implicit, SwitchingFunctionBubble());
    bubble_fraction.set_name("h_b");
    Coefficient matrix_fraction(Glossary::PhaseField, Scheme::Implicit, FgMatrixFraction());
    matrix_fraction.set_name("h_m");
    gas_problem.set_vtk_coefficients({bubble_fraction, matrix_fraction});

    auto cc = Coupling("Two intergranular bubbles", order_problem, vacancy_problem, gas_problem);
    auto time = TimeDiscretization(step, time_params, cc);
    time.solve();
  }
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
