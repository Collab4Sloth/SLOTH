/**
 * @file main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @brief Morphology relaxation of Aagesen et al. (2018), grand-potential model: one particle on a
 * grain boundary, staged or monolithic scheme
 * @version 0.2
 * @date 2026-12-12
 *
 * Reproduces Sec. III.A of Aagesen, Gao, Schwen, and Ahmed, "Grand-potential-based phase-field
 * model for multiple phases, grains, and chemical components", Phys. Rev. E 98, 023309 (2018): a
 * circular particle of radius r = 10 on the boundary between two beta grains in a 40 x 40 domain
 * with dx = dy = 0.5, no-flux boundaries, kappa = m = 1, gamma_alpha-beta = 4.5,
 * gamma_beta-beta = 1.5. Young's equation then gives the full dihedral angle phi = 135 deg.
 *
 * Grand-potential model: order parameters eta_a, eta_b1, eta_b2 (Allen-Cahn) coupled with the
 * chemical potential mu (parabolic free energies, k = 10, c_alpha^min = 0.1, c_beta^min = 0.9).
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

  // Schemes. As in the paper (MOOSE): second-order backward difference formula and adaptive time
  // stepping on the number of Newton iterations (SLOTH: "adaptive_time_step", see Time.hpp).
  bool control_bdf2 = true;
  bool control_adaptive = true;
  // Monolithic (eta, mu) scheme, or staged scheme (order parameters then mu)
  bool control_monolithic = true;
  // Time scheme of the monolithic scheme: implicit Euler (default) or conservative BDF2
  bool control_mono_bdf2 = false;

  // Time
  double control_final_time = 100.;
  double control_time_step = 0.01;  // initial time step if adaptive
  double control_time_step_max = 2.;

  // Post-processing
  int control_save_frequency = 10;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time (model units).");
  args.AddOption(&p.control_time_step, "-dt", "--time_step",
                 "Time step (initial time step if adaptive).");
  args.AddOption(&p.control_bdf2, "-bdf2", "--bdf2", "-euler", "--euler_implicit",
                 "Time scheme of the staged scheme: BDF2 or implicit Euler.");
  args.AddOption(&p.control_adaptive, "-adapt", "--adaptive", "-noadapt", "--no_adaptive",
                 "Adaptive time step (number of Newton iterations) or constant time step.");
  args.AddOption(&p.control_monolithic, "-mono", "--monolithic", "-staged", "--staged",
                 "Monolithic (eta, mu) scheme, or staged scheme.");
  args.AddOption(&p.control_mono_bdf2, "-mbdf2", "--mono_bdf2", "-meuler", "--mono_euler_implicit",
                 "Time scheme of the monolithic scheme: conservative BDF2 or implicit Euler.");
  args.AddOption(&p.control_time_step_max, "-dtmax", "--time_step_max",
                 "Largest adaptive time step.");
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
  MFEM_VERIFY(p.control_time_step > 0. && p.control_time_step_max >= p.control_time_step &&
                  p.control_final_time > 0. && p.control_radius > 0. &&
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
  setVerbosity(Verbosity::Debug);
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
  // kappa = m = 1, so the Allen-Cahn mobility is L = 1; D = 1 for the chemical potential.
  const double kappa = 1.;
  const double mobility = 1.;
  const double diffusivity = 1.;

  // Order parameters: grand potential omega(eta, mu), mu being an auxiliary variable.
  const Coefficients coefficients(
      Coefficient(Glossary::FreeEnergy, Scheme::Implicit, GrandPotentialAagesen2018()),
      Coefficient(Glossary::Capillary, kappa), Coefficient(Glossary::Mobility, mobility),
      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradEnergyAagesen2018()));

  // ####################
  //     variables     //
  // ####################
  // Particle centered on a horizontal grain boundary y = ly / 2, beta1 below and beta2 above: the
  // lens elongates along x, as in the measurement of the paper (S along the vertical line through
  // the center, L along the horizontal one).
  const double x_center = 0.5 * p.control_lx;
  const double y_gb = 0.5 * p.control_ly;
  const auto particle = [&](const mfem::Vector& x, double) {
    const double r = std::hypot(x[0] - x_center, x[1] - y_gb);
    return 0.5 * (1. - std::tanh(2. * (r - p.control_radius) / p.control_width));
  };
  const auto grain_below = [&](const mfem::Vector& x, double t) {
    return (1. - particle(x, t)) * 0.5 * (1. - std::tanh(2. * (x[1] - y_gb) / p.control_width));
  };
  const auto grain_above = [&](const mfem::Vector& x, double t) {
    return (1. - particle(x, t)) * 0.5 * (1. + std::tanh(2. * (x[1] - y_gb) / p.control_width));
  };

  auto eta_a =
      VAR(&spatial, bcs, "eta_a", Glossary::PhaseField, 2, AnalyticalFunctions<DIM>(particle));
  auto eta_b1 =
      VAR(&spatial, bcs, "eta_b1", Glossary::PhaseField, 2, AnalyticalFunctions<DIM>(grain_below));
  auto eta_b2 =
      VAR(&spatial, bcs, "eta_b2", Glossary::PhaseField, 2, AnalyticalFunctions<DIM>(grain_above));
  for (auto* eta : {&eta_a, &eta_b1, &eta_b2}) eta->set_additional_information("eta");
  auto vars = VARS(eta_a, eta_b1, eta_b2);

  // Chemical potential, initially zero: the concentration is then the equilibrium one of each
  // phase (c_alpha^min = 0.1, c_beta^min = 0.9), so the particle volume is conserved.
  auto mu = VAR(&spatial, bcs, "mu", Glossary::ChemicalPotential, 2, 0.);
  mu.set_additional_information("mu");
  auto mu_vars = VARS(mu);

  // mu equation: chi dmu/dt = div(D chi grad mu) - sum drho/deta deta/dt.
  // - MassTimeDerivative: susceptibility chi = drho/dmu;
  // - Fick: diffusivity D chi;
  // - PhaseChangeSource: explicit density rho, exact discrete conservation (implicit Euler only).
  // FreeEnergy = rho, so that the energy column of the outputs is the inventory of the species.
  const Coefficients mu_coefficients(
      Coefficient(Glossary::Susceptibility, Scheme::Implicit, SusceptibilityAagesen2018()),
      Coefficient(Glossary::Diffusivity, Scheme::Implicit, SusceptibilityAagesen2018(diffusivity)),
      Coefficient(Glossary::Density, Scheme::Explicit, DensityAagesen2018()),
      Coefficient(Glossary::FreeEnergy, Scheme::Implicit, DensityAagesen2018()));

  // ###########################################
  // ###########################################
  //      Post-processing                     //
  // ###########################################
  // ###########################################
  const std::map<std::string, std::tuple<double, double>> integrals{{"eta_a", {-1.1, 1.1}},
                                                                    {"mu", {-1.e6, 1.e6}}};
  // Conservative BDF2: outputs in SavesBDF2, so that it can run next to the default case (CTest)
  const std::string main_folder_path =
      p.control_monolithic && p.control_mono_bdf2 ? "SavesBDF2" : "Saves";
  auto pst = PST(&spatial, Parameters(Parameter("main_folder_path", main_folder_path),
                                      Parameter("calculation_path", "Morphology"),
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
  // Divergence (||r_k|| > 100 ||r_0||) or no convergence within 20 iterations: the time step is
  // rejected and cut back (TimeStepFailure) instead of iterating on a diverging Newton.
  const auto newton =
      Parameters(Parameter("description", "Newton solver"), Parameter("print_level", 1),
                 Parameter("iter_max", 20), Parameter("rel_tol", 1.e-10),
                 Parameter("abs_tol", 1.e-12), Parameter("divergence_factor", 1.e2));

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
    // Monolithic scheme: eta_a, eta_b1, eta_b2 and mu solved together (one Newton), implicit
    // Euler or conservative BDF2 (-mbdf2).
    // - AllenCahn on the four blocks: L (kappa grad eta . grad psi + d omega/d eta psi) for the
    //   order parameters; M grad mu . grad psi for mu (Capillary 1, FreeEnergy 0, Mobility
    //   M = D chi);
    // - GrandPotentialTimeDerivative: d eta/dt for the order parameters,
    //   (rho(u) - rho(u_old)) / dt for mu, rho = -d omega/d mu (omega: GrandPotential of
    //   block 0), exact discrete conservation of the species.
    const Coefficient omega(Glossary::FreeEnergy, Scheme::Implicit,
                            GrandPotentialMonoAagesen2018());
    const Coefficient grad_energy(Glossary::GradEnergy, Scheme::Implicit, GradEnergyAagesen2018());
    const Coefficients eta0_coefficients(
        omega, Coefficient(Glossary::Capillary, kappa), Coefficient(Glossary::Mobility, mobility),
        grad_energy,
        Coefficient(Glossary::GrandPotential, Scheme::Implicit,
                    GrandPotentialMonoAagesen2018()));
    const Coefficients eta_coefficients(omega, Coefficient(Glossary::Capillary, kappa),
                                        Coefficient(Glossary::Mobility, mobility), grad_energy);
    const Coefficients mu_mono_coefficients(
        Coefficient(Glossary::FreeEnergy, 0.), Coefficient(Glossary::Capillary, 1.),
        Coefficient(Glossary::Mobility, Scheme::Implicit,
                    SusceptibilityMonoAagesen2018(diffusivity)));

    auto mono_vars = VARS(eta_a, eta_b1, eta_b2, mu);
    SPAS mono_spatials{&spatial, &spatial, &spatial, &spatial};
    const TimeScheme::value mono_scheme =
        p.control_mono_bdf2 ? TimeScheme::BDF2 : TimeScheme::EulerImplicit;
    TransientOPE oper(mono_spatials, {"AllenCahn"}, Parameters(Parameter("species_number", 1)),
                      mono_scheme, "GrandPotentialTimeDerivative");
    // Round-off floor of the mu rows (u = u_old + dt k): stop on the Newton correction
    oper.overload_nl_solver(NLSolverType::NEWTON, newton + Parameter("abs_tol", 1.e-14) +
                                                      Parameter("round_off_control", true));
    // Indefinite system (convex in eta, concave in mu): GMRES with BoomerAMG
    oper.overload_solver(HypreSolverType::HYPRE_GMRES,
                         Parameters(Parameter("print_level", -1), Parameter("iter_max", 10000),
                                    Parameter("tol", 1.e-12)));
    oper.overload_preconditioner(HyprePreconditionerType::HYPRE_BOOMER_AMG);
    TransientPB problem(
        "Morphology", oper, mono_vars,
        {eta0_coefficients, eta_coefficients, eta_coefficients, mu_mono_coefficients}, pst);

    // Particle fraction h_alpha in the VTK outputs.
    Coefficient h_a(Glossary::PhaseField, Scheme::Implicit, ParticleFractionMono());
    h_a.set_name("h_a");
    problem.set_vtk_coefficients({h_a});

    // Inventory of the species, integrated at the integration points of the assembly: conserved
    // to the Newton tolerance (column rho_integral of time_specialized.csv).
    Coefficient rho(Glossary::Density, Scheme::Implicit, DensityMonoAagesen2018());
    rho.set_name("rho");
    problem.set_integral_coefficients({rho});

    auto cc = Coupling("Grain-boundary relaxation", problem);
    auto time = TimeDiscretization(time_parameters, cc);
    time.solve();
  } else {
    // Order parameters: BDF2 by default, as in the paper.
    SPAS spatials{&spatial, &spatial, &spatial};
    const TimeScheme::value scheme = p.control_bdf2 ? TimeScheme::BDF2 : TimeScheme::EulerImplicit;
    TransientOPE oper(spatials, {"AllenCahn"}, scheme, "TimeDerivative");
    oper.overload_nl_solver(NLSolverType::NEWTON, newton);
    TransientPB problem("Morphology", oper, vars, {coefficients, coefficients, coefficients}, pst,
                        mu_vars);

    // Chemical potential: implicit Euler, required by PhaseChangeSource for exact conservation.
    SPAS mu_spatials{&spatial};
    TransientOPE mu_oper(mu_spatials, {"Fick", "PhaseChangeSource"}, TimeScheme::EulerImplicit,
                         "MassTimeDerivative");
    mu_oper.overload_nl_solver(NLSolverType::NEWTON, newton);
    TransientPB mu_problem("ChemicalPotential", mu_oper, mu_vars, {mu_coefficients}, pst, vars);

    // Particle fraction h_alpha in the VTK outputs.
    Coefficient h_a(Glossary::PhaseField, Scheme::Implicit, ParticleFraction());
    h_a.set_name("h_a");
    mu_problem.set_vtk_coefficients({h_a});

    auto cc = Coupling("Grain-boundary relaxation", problem, mu_problem);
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
