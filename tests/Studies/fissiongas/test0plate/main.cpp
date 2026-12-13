/**
 * @file main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @brief Kinetics verification of Aagesen et al. (2018): diffusion-controlled growth of a beta
 * plate, staged or monolithic scheme
 * @version 0.2
 * @date 2026-12-12
 *
 * Reproduces Sec. III.C of Aagesen, Gao, Schwen, and Ahmed, "Grand-potential-based
 * phase-field model for multiple phases, grains, and chemical components",
 * Phys. Rev. E 98, 023309 (2018): half of a beta plate (c = 0.9) of initial half-thickness
 * x0 = 100 grows into a supersaturated alpha matrix (c = 0.15, alpha equilibrium c = 0.1) on the
 * 1D domain [0, 5000], dx = 1, no-flux boundaries, kappa = m = 1, gamma = 1.5 (interface width
 * 2.82), k_alpha = k_beta = 10, Va = 1, D = L = 1.
 *
 * The half-thickness T = integral of eta_b (column eta_b_integral of time_specialized.csv) grows as
 * T = x0 + alpha1 sqrt(D t) (planar problem, invariant by translation): alpha1 = 2 lambda with
 * sqrt(pi) lambda exp(lambda^2) erfc(lambda) = (c_m - c_alpha) / (c_beta - c_alpha), i.e.
 * alpha1 = 0.0735 (Zener's approximation used in the paper: 0.073). See plate_growth.py.
 *
 * Grand-potential model: order parameters eta_a (matrix) and eta_b (plate) coupled with the
 * chemical potential mu. Monolithic scheme (default; implicit Euler, or conservative BDF2 with
 * -mbdf2) or staged scheme (-staged).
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

#include "./PlateCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

struct TestParameters {
  // Geometry and mesh
  double control_lx = 5000.;
  double control_element_size = 1.;
  // Initial half-thickness of the plate and (supersaturated) matrix concentration
  double control_x0 = 100.;
  double control_c_matrix = 0.15;

  // Schemes. Monolithic (eta, mu) scheme, or staged scheme (order parameters then mu)
  bool control_monolithic = true;
  // Time scheme of the order parameters in the staged scheme
  bool control_bdf2 = true;
  // Time scheme of the monolithic scheme: implicit Euler (default) or conservative BDF2
  bool control_mono_bdf2 = false;

  // Time. Adaptive time stepping on the number of Newton iterations, as in the paper (MOOSE
  // IterationAdaptiveDT), or constant time step (convergence in dt).
  double control_final_time = 1.e6;
  double control_time_step = 1.;  // initial time step if adaptive
  bool control_adaptive = true;
  double control_time_step_max = 1.e3;

  // Post-processing: fields every save_frequency steps; the time_specialized.csv file is written
  // at every step
  int control_save_frequency = 100;
  bool control_verbose = false;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time (model units).");
  args.AddOption(&p.control_time_step, "-dt", "--time_step",
                 "Time step (initial time step if adaptive).");
  args.AddOption(&p.control_adaptive, "-adapt", "--adaptive", "-noadapt", "--no_adaptive",
                 "Adaptive time step (number of Newton iterations) or constant time step.");
  args.AddOption(&p.control_time_step_max, "-dtmax", "--time_step_max",
                 "Largest adaptive time step.");
  args.AddOption(&p.control_monolithic, "-mono", "--monolithic", "-staged", "--staged",
                 "Monolithic (eta, mu) scheme, or staged scheme.");
  args.AddOption(&p.control_bdf2, "-bdf2", "--bdf2", "-euler", "--euler_implicit",
                 "Time scheme of the order parameters in the staged scheme.");
  args.AddOption(&p.control_mono_bdf2, "-mbdf2", "--mono_bdf2", "-meuler", "--mono_euler_implicit",
                 "Time scheme of the monolithic scheme: conservative BDF2 or implicit Euler.");
  args.AddOption(&p.control_lx, "-lx", "--lx", "Domain length.");
  args.AddOption(&p.control_element_size, "-dx", "--element_size", "Uniform element size.");
  args.AddOption(&p.control_x0, "-x0", "--initial_half_thickness",
                 "Initial half-thickness of the plate.");
  args.AddOption(&p.control_c_matrix, "-c", "--matrix_concentration",
                 "Initial concentration of the matrix (alpha equilibrium: 0.1).");
  args.AddOption(&p.control_save_frequency, "-freq", "--save_frequency",
                 "Steps between saves of fields.");
  args.AddOption(&p.control_verbose, "-v", "--verbose", "-q", "--quiet",
                 "Print the convergence history of the nonlinear solver.");

  args.Parse();
  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) args.PrintUsage(mfem::out);
    std::exit(EXIT_FAILURE);
  }
  MFEM_VERIFY(p.control_time_step > 0. && p.control_time_step_max >= p.control_time_step &&
                  p.control_final_time > 0. && p.control_element_size > 0. && p.control_x0 > 0. &&
                  p.control_lx > 2. * p.control_x0 && p.control_save_frequency > 0,
              "Invalid geometry, time step, or output settings.");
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

  using namespace Sloth1D;
  // ###########################################
  // ###########################################
  //         Spatial Discretization           //
  // ###########################################
  // ###########################################
  const int nx = static_cast<int>(std::round(p.control_lx / p.control_element_size));
  SPA spatial("InlineLineWithSegments", 1, 0, std::make_tuple(nx, p.control_lx));

  // ##############################
  //     Boundary conditions     //
  // ##############################
  auto bcs = BCS(&spatial, Boundary("left", 0, "Neumann"), Boundary("right", 1, "Neumann"));

  // ###########################################
  // ###########################################
  //            Physical models               //
  // ###########################################
  // ###########################################
  // kappa = m = 1, L = 1; D = 1 for the chemical potential; parabolic free energies k = 10,
  // c_alpha = 0.1, c_beta = 0.9, Va = 1 (coefficients.json).
  const double kappa = 1.;
  const double mobility = 1.;
  const double diffusivity = 1.;
  const double k_alpha = 10.;
  const double c_alpha = 0.1;
  const double va = 1.;

  // ####################
  //     variables     //
  // ####################
  // Initial profiles of the paper: tanh of width sqrt(2) centered on x0; mu = mu_m in the matrix
  // (c = c_alpha + Va k_alpha mu: mu_m = 0.5 for c = 0.15) and 0 in the plate (c = c_beta).
  const double mu_matrix = va * k_alpha * (p.control_c_matrix - c_alpha);
  const auto step = [&](const mfem::Vector& x) {
    return 0.5 * (1. + std::tanh((x[0] - p.control_x0) / std::sqrt(2.)));
  };
  auto eta_a =
      VAR(&spatial, bcs, "eta_a", Glossary::PhaseField, 2,
          AnalyticalFunctions<DIM>([&](const mfem::Vector& x, double) { return step(x); }));
  auto eta_b =
      VAR(&spatial, bcs, "eta_b", Glossary::PhaseField, 2,
          AnalyticalFunctions<DIM>([&](const mfem::Vector& x, double) { return 1. - step(x); }));
  for (auto* eta : {&eta_a, &eta_b}) eta->set_additional_information("eta");
  auto mu = VAR(
      &spatial, bcs, "mu", Glossary::ChemicalPotential, 2,
      AnalyticalFunctions<DIM>([&](const mfem::Vector& x, double) { return mu_matrix * step(x); }));
  mu.set_additional_information("mu");

  // ###########################################
  // ###########################################
  //      Post-processing                     //
  // ###########################################
  // ###########################################
  // Half-thickness T = integral of eta_b; wide bounds for mu.
  const std::map<std::string, std::tuple<double, double>> integrals{{"eta_b", {-1.1, 1.1}},
                                                                    {"mu", {-1.e6, 1.e6}}};
  const std::string calculation_path = p.control_monolithic ? "PlateMono" : "Plate";
  // Conservative BDF2: outputs in SavesBDF2, so that it can run next to the default case (CTest)
  const std::string main_folder_path =
      p.control_monolithic && p.control_mono_bdf2 ? "SavesBDF2" : "Saves";
  auto pst = PST(&spatial, Parameters(Parameter("main_folder_path", main_folder_path),
                                      Parameter("calculation_path", calculation_path),
                                      Parameter("frequency", p.control_save_frequency),
                                      Parameter("level_of_detail", 1),
                                      Parameter("enable_compute_energies", true),
                                      Parameter("integral_to_compute", integrals),
                                      Parameter("enable_save_specialized_at_iter", true),
                                      Parameter("csv_precision", 17)));

  // ###########################################
  // ###########################################
  //      Solvers and time-integration        //
  // ###########################################
  // ###########################################
  const auto newton =
      Parameters(Parameter("description", "Newton solver"),
                 Parameter("print_level", p.control_verbose ? 1 : -1), Parameter("iter_max", 20),
                 Parameter("rel_tol", 1.e-10), Parameter("abs_tol", 1.e-14),
                 Parameter("divergence_factor", 1.e2));

  // As in the paper (MOOSE IterationAdaptiveDT): the time step grows when Newton converges in few
  // iterations and is cut back when it needs many or fails.
  const auto time_parameters = Parameters(
      Parameter("initial_time", 0.), Parameter("final_time", p.control_final_time),
      Parameter("time_step", p.control_time_step), Parameter("vtk_unified", true),
      Parameter("adaptive_time_step", p.control_adaptive), Parameter("time_step_min", 1.e-4),
      Parameter("time_step_max", p.control_time_step_max),
      Parameter("time_step_growth_factor", 1.25), Parameter("time_step_cutback_factor", 0.5),
      Parameter("newton_iterations_low", 4), Parameter("newton_iterations_high", 6),
      Parameter("max_time_step_rejections", 20));

  // ####################
  //     Problems      //
  // ####################
  if (p.control_monolithic) {
    // Monolithic scheme: eta_a, eta_b and mu solved together (one Newton), implicit Euler or
    // conservative BDF2 (-mbdf2).
    // - AllenCahn on the three blocks: L (kappa grad eta . grad psi + d omega/d eta psi) for the
    //   order parameters; M grad mu . grad psi for mu (Capillary 1, FreeEnergy 0, M = D chi);
    // - GrandPotentialTimeDerivative: d eta/dt for the order parameters,
    //   (rho(u) - rho(u_old)) / dt for mu, rho = -d omega/d mu (omega: GrandPotential of
    //   block 0), exact discrete conservation of the species.
    const Coefficient omega(Glossary::FreeEnergy, Scheme::Implicit, PlateGrandPotentialMono());
    const Coefficient grad_energy(Glossary::GradEnergy, Scheme::Implicit, PlateGradEnergy());
    const Coefficients eta0_coefficients(
        omega, Coefficient(Glossary::Capillary, kappa), Coefficient(Glossary::Mobility, mobility),
        grad_energy,
        Coefficient(Glossary::GrandPotential, Scheme::Implicit, PlateGrandPotentialMono()));
    const Coefficients eta_coefficients(omega, Coefficient(Glossary::Capillary, kappa),
                                        Coefficient(Glossary::Mobility, mobility), grad_energy);
    const Coefficients mu_coefficients(
        Coefficient(Glossary::FreeEnergy, 0.), Coefficient(Glossary::Capillary, 1.),
        Coefficient(Glossary::Mobility, Scheme::Implicit, PlateSusceptibilityMono(diffusivity)));

    auto mono_vars = VARS(eta_a, eta_b, mu);
    SPAS mono_spatials{&spatial, &spatial, &spatial};
    const TimeScheme::value mono_scheme =
        p.control_mono_bdf2 ? TimeScheme::BDF2 : TimeScheme::EulerImplicit;
    TransientOPE oper(mono_spatials, {"AllenCahn"}, Parameters(Parameter("species_number", 1)),
                      mono_scheme, "GrandPotentialTimeDerivative");
    // Round-off floor of the mu rows (u = u_old + dt k): stop when the residual stagnates
    // (round_off_control, see NewtonRoundOffController)
    oper.overload_nl_solver(NLSolverType::NEWTON, newton + Parameter("round_off_control", true));
    // Indefinite system (convex in eta, concave in mu): GMRES with BoomerAMG
    oper.overload_solver(HypreSolverType::HYPRE_GMRES,
                         Parameters(Parameter("print_level", -1), Parameter("iter_max", 10000),
                                    Parameter("tol", 1.e-12)));
    oper.overload_preconditioner(HyprePreconditionerType::HYPRE_BOOMER_AMG);
    TransientPB problem("Plate", oper, mono_vars,
                        {eta0_coefficients, eta_coefficients, mu_coefficients}, pst);

    Coefficient h_b(Glossary::PhaseField, Scheme::Implicit, PlateFractionMono());
    h_b.set_name("h_b");
    problem.set_vtk_coefficients({h_b});

    // Inventory of the species (column rho_integral): conserved to the Newton tolerance.
    Coefficient rho(Glossary::Density, Scheme::Implicit, PlateDensityMono());
    rho.set_name("rho");
    problem.set_integral_coefficients({rho});

    auto cc = Coupling("Plate growth", problem);
    auto time = TimeDiscretization(time_parameters, cc);
    time.solve();
  } else {
    const Coefficients coefficients(
        Coefficient(Glossary::FreeEnergy, Scheme::Implicit, PlateGrandPotential()),
        Coefficient(Glossary::Capillary, kappa), Coefficient(Glossary::Mobility, mobility),
        Coefficient(Glossary::GradEnergy, Scheme::Implicit, PlateGradEnergy()));
    auto vars = VARS(eta_a, eta_b);
    auto mu_vars = VARS(mu);

    // Order parameters: BDF2 by default, as in the paper.
    SPAS spatials{&spatial, &spatial};
    const TimeScheme::value scheme = p.control_bdf2 ? TimeScheme::BDF2 : TimeScheme::EulerImplicit;
    TransientOPE oper(spatials, {"AllenCahn"}, scheme, "TimeDerivative");
    oper.overload_nl_solver(NLSolverType::NEWTON, newton);
    TransientPB problem("OrderParameters", oper, vars, {coefficients, coefficients}, pst, mu_vars);

    // Chemical potential: implicit Euler, required by PhaseChangeSource for exact conservation.
    // FreeEnergy = rho, so that the energy column of the outputs is the inventory of the species.
    const Coefficients mu_coefficients(
        Coefficient(Glossary::Susceptibility, Scheme::Implicit, PlateSusceptibility()),
        Coefficient(Glossary::Diffusivity, Scheme::Implicit, PlateSusceptibility(diffusivity)),
        Coefficient(Glossary::Density, Scheme::Explicit, PlateDensity()),
        Coefficient(Glossary::FreeEnergy, Scheme::Implicit, PlateDensity()));
    SPAS mu_spatials{&spatial};
    TransientOPE mu_oper(mu_spatials, {"Fick", "PhaseChangeSource"}, TimeScheme::EulerImplicit,
                         "MassTimeDerivative");
    mu_oper.overload_nl_solver(NLSolverType::NEWTON, newton);
    TransientPB mu_problem("ChemicalPotential", mu_oper, mu_vars, {mu_coefficients}, pst, vars);

    Coefficient h_b(Glossary::PhaseField, Scheme::Implicit, PlateFraction());
    h_b.set_name("h_b");
    mu_problem.set_vtk_coefficients({h_b});

    auto cc = Coupling("Plate growth", problem, mu_problem);
    auto time = TimeDiscretization(time_parameters, cc);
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
