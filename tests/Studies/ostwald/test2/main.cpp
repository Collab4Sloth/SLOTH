/**
 * @file main.cpp
 * @author ci230846  (clement.introini@cea.fr)
 * @brief Ostwald ripening (PFHub benchmark 2a, square domain, periodic boundary conditions),
 *        compared with the MOOSE reference solutions of Jokisaari et al. 2017
 *        (BDF2, adaptive time-step "IterationAdaptive" and "SolutionTimeAdaptive", AMR)
 *
 * Same main.cpp for the uniform mesh (test2) and the AMR version (test2_amr, option --amr):
 *   - uniform : 200 x 200 elements (default, dx = 1)
 *   - AMR     : 50 x 50 elements + 2 levels of refinement (--amr -n 50 -al 2), i.e. the same finest
 *               mesh size as the uniform case. The mesh is rebalanced between processes after each
 *               AMR pass.
 * By default: BDF2 with an adaptive time-step controlled by the number of Newton iterations (the
 * time-step grows by 5 % if <= 4 iterations, is halved if >= 10 or if Newton diverges, maximum
 * time-step 10), as the MOOSE "IterationAdaptive" reference (which targets 5 +/- 1 nonlinear
 * iterations of its own solver, with a growth of 5 % at most; the numbers of iterations of the two
 * codes are not directly comparable). With a growth of 25 % and no maximum, the time-step becomes
 * 10 to 50 times larger than the MOOSE one and the coarsening is delayed.
 * The number of degrees of freedom (column DOFs[-]) is written in the CSV files.
 *
 * @version 0.1
 * @date 2026-12-20
 *
 * Copyright CEA (c) 2026
 *
 */
#include <cmath>
#include <cstdlib>
#include <functional>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "./OstwaldCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

struct TestParameters {
  // Mesh
  int control_nb_elements = 200;  // in each direction (coarse mesh when AMR is enabled)
  // AMR
  bool control_amr = false;
  int control_amr_level = 2;
  double control_amr_max_elem_error = 1.e-3;
  bool control_rebalance = true;
  // Time
  const char* control_scheme = "BDF2";
  double control_final_time = 1.;
  double control_time_step = 1.e-2;
  bool control_adaptive_dt = true;
  double control_dt_min = 1.e-4;
  double control_dt_max = 10.;
  double control_growth_factor = 1.05;
  double control_cutback_factor = 0.5;
  int control_newton_low = 4;
  int control_newton_high = 10;
  double control_divergence_factor = 1.e2;
  // Post-processing
  int control_vtk_frequency = 1000;
  int control_specialized_frequency = 1;
  const char* control_output = "Saves";
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  args.AddOption(&p.control_nb_elements, "-n", "--nb_elements",
                 "Number of elements in each direction (coarse mesh if AMR).");
  args.AddOption(&p.control_amr, "-amr", "--amr", "-no-amr", "--no-amr", "Enables AMR.");
  args.AddOption(&p.control_amr_level, "-al", "--amr_level", "Maximum AMR level.");
  args.AddOption(&p.control_amr_max_elem_error, "-ae", "--amr_max_elem_error",
                 "Maximum element error for AMR.");
  args.AddOption(&p.control_rebalance, "-rb", "--rebalance", "-no-rb", "--no-rebalance",
                 "Rebalances the mesh between processes after each AMR pass.");
  args.AddOption(&p.control_scheme, "-s", "--scheme",
                 "Time scheme: BDF2, EulerImplicit, EulerExplicit or RungeKutta4.");
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time of the simulation.");
  args.AddOption(&p.control_time_step, "-dt", "--time_step", "(Initial) time-step.");
  args.AddOption(&p.control_adaptive_dt, "-adt", "--adaptive_dt", "-no-adt", "--no-adaptive_dt",
                 "Adaptive time-step (number of Newton iterations).");
  args.AddOption(&p.control_dt_min, "-dtmin", "--time_step_min", "Minimum time-step.");
  args.AddOption(&p.control_dt_max, "-dtmax", "--time_step_max", "Maximum time-step.");
  args.AddOption(&p.control_growth_factor, "-gf", "--growth_factor", "Time-step growth factor.");
  args.AddOption(&p.control_cutback_factor, "-cf", "--cutback_factor", "Time-step cutback factor.");
  args.AddOption(&p.control_newton_low, "-nl", "--newton_low",
                 "The time-step grows if the number of Newton iterations is <= this value.");
  args.AddOption(&p.control_divergence_factor, "-div", "--divergence_factor",
                 "Newton divergence factor: the step is rejected (and dt cut back) if "
                 "||r_k|| > factor * ||r_0||; <= 0 disables the check.");
  args.AddOption(&p.control_newton_high, "-nh", "--newton_high",
                 "The time-step decreases if the number of Newton iterations is >= this value.");
  args.AddOption(&p.control_vtk_frequency, "-f", "--vtk_frequency", "Frequency of VTK outputs.");
  args.AddOption(&p.control_specialized_frequency, "-sf", "--specialized_frequency",
                 "Frequency of CSV outputs.");
  args.AddOption(&p.control_output, "-o", "--output", "Main output directory.");
  args.Parse();
  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) args.PrintUsage(mfem::out);
    std::exit(EXIT_FAILURE);
  }
  if (mfem::Mpi::WorldRank() == 0) args.PrintOptions(mfem::out);
}

// Initial condition of the grain i (PFHub benchmark 2)
double eta_initial_condition(const mfem::Vector& x, const double i) {
  const double epsilon_eta = 0.1;
  const double psi = 1.5;
  const double xx = x[0];
  const double yy = x[1];
  return epsilon_eta *
         std::pow((std::cos(xx * i * 0.01 - 4) * std::cos(yy * (0.007 + 0.01 * i)) +
                   std::cos(xx * (0.11 + 0.01 * i)) * std::cos(yy * (0.11 + 0.01 * i)) +
                   psi * std::pow((std::cos(xx * (0.001 * i + 0.046) + yy * (0.0405 + 0.001 * i)) *
                                   std::cos(xx * (0.031 + 0.001 * i) - yy * (0.004 + 0.001 * i))),
                                  2.0)),
                  2.0);
}

///---------------
/// Main program
///---------------
int main(int argc, char* argv[]) {
  setVerbosity(Verbosity::Verbose);   // output level
  Sloth::Init(argc, argv);            // MPI, HYPRE and device (--device=..., SLOTH_DEVICE)
  Profiling::getInstance().enable();  // Profiling
  using namespace Sloth2D;            // dim., aliases

  TestParameters p;
  mfem::OptionsParser args(argc, argv);
  common_parameters(args, p);
  const auto scheme = TimeScheme::from(p.control_scheme);
  const bool explicit_scheme =
      (scheme == TimeScheme::EulerExplicit || scheme == TimeScheme::RungeKutta4);

  // ###########################################
  // ###########################################
  //         Spatial Discretization           //
  // ###########################################
  // Periodic square, one FE space per variable on the same mesh (nonconforming if AMR)
  const int nx = p.control_nb_elements, ny = p.control_nb_elements;
  const double lx = 200, ly = 200;
  const int fe_order = 1;
  const int level_uniform_refinement = 0;
  mfem::Vector x_translation({lx, 0.0});
  mfem::Vector y_translation({0.0, ly});
  std::vector<mfem::Vector> translations = {x_translation, y_translation};
  SPA spatial_c("InlineSquareWithQuadrangles", fe_order, level_uniform_refinement,
                std::make_tuple(nx, ny, lx, ly), translations, p.control_amr);
  // The FE spaces built on the shared mesh must also be declared periodic
  SPA spatial_mu(spatial_c.get_mesh(), fe_order, true);
  SPA spatial_eta1(spatial_c.get_mesh(), fe_order, true);
  SPA spatial_eta2(spatial_c.get_mesh(), fe_order, true);
  SPA spatial_eta3(spatial_c.get_mesh(), fe_order, true);
  SPA spatial_eta4(spatial_c.get_mesh(), fe_order, true);

  auto boundaries = {Boundary("lower", 0, "Periodic"), Boundary("right", 1, "Periodic"),
                     Boundary("upper", 2, "Periodic"), Boundary("left", 3, "Periodic")};
  auto ch_bcs_c = BoundaryConditions<FECollection, DIM>(&spatial_c, boundaries);
  auto ch_bcs_mu = BoundaryConditions<FECollection, DIM>(&spatial_mu, boundaries);
  auto ac_bcs1 = BoundaryConditions<FECollection, DIM>(&spatial_eta1, boundaries);
  auto ac_bcs2 = BoundaryConditions<FECollection, DIM>(&spatial_eta2, boundaries);
  auto ac_bcs3 = BoundaryConditions<FECollection, DIM>(&spatial_eta3, boundaries);
  auto ac_bcs4 = BoundaryConditions<FECollection, DIM>(&spatial_eta4, boundaries);

  // ####################
  //     Coefficients    //
  // ####################
  // CahnHilliard (M = 5, kappa_c = 3)
  Coefficient ch_grad_energy(Glossary::GradEnergy, Scheme::Implicit, GradC());
  Coefficient ch_energy(Glossary::FreeEnergy, Scheme::Implicit, Gc());
  Coefficient ch_capillary(Glossary::Capillary, 3.);
  Coefficient ch_mobility(Glossary::Mobility, 5.);
  Coefficients ch_coef(ch_energy, ch_capillary, ch_mobility, ch_grad_energy);
  // AllenCahn (L = 5, kappa_eta = 3)
  Coefficient ac_grad_energy(Glossary::GradEnergy, Scheme::Implicit, Gradeta());
  Coefficient ac_energy(Glossary::FreeEnergy, Scheme::Implicit, Geta());
  Coefficient ac_capillary(Glossary::Capillary, 3.);
  Coefficient ac_mobility(Glossary::Mobility, 5.);
  Coefficients ac_coef(ac_energy, ac_capillary, ac_mobility, ac_grad_energy);

  // ####################
  //     variables     //
  // ####################
  auto c_ic = std::function<double(const mfem::Vector&, double)>([](const mfem::Vector& x,
                                                                    [[maybe_unused]] double time) {
    const double co = 0.5;
    const double epsilon = 0.05;
    const double xx = x[0];
    const double yy = x[1];
    return co + epsilon * (std::cos(0.105 * xx) * std::cos(0.11 * yy) +
                           (std::cos(0.13 * xx) * std::cos(0.087 * yy)) *
                               (std::cos(0.13 * xx) * std::cos(0.087 * yy)) +
                           (std::cos(0.025 * xx - 0.15 * yy) * std::cos(0.07 * xx - 0.02 * yy)));
  });
  auto ch_v1 = VAR(&spatial_c, ch_bcs_c, "c", Glossary::PhaseField, 2, c_ic);
  ch_v1.set_additional_information("c");
  auto ch_v2 = VAR(&spatial_mu, ch_bcs_mu, "mu", Glossary::ChemicalPotential, 2, 0.);
  ch_v2.set_additional_information("mu");
  auto ch_vars = VARS(ch_v1, ch_v2);

  auto eta_ic = [](const double i) {
    return AnalyticalFunctions<DIM>(std::function<double(const mfem::Vector&, double)>(
        [i](const mfem::Vector& x, double) { return eta_initial_condition(x, i); }));
  };
  auto ac_v1 = VAR(&spatial_eta1, ac_bcs1, "eta_1", Glossary::PhaseField, 2, eta_ic(1.));
  auto ac_v2 = VAR(&spatial_eta2, ac_bcs2, "eta_2", Glossary::PhaseField, 2, eta_ic(2.));
  auto ac_v3 = VAR(&spatial_eta3, ac_bcs3, "eta_3", Glossary::PhaseField, 2, eta_ic(3.));
  auto ac_v4 = VAR(&spatial_eta4, ac_bcs4, "eta_4", Glossary::PhaseField, 2, eta_ic(4.));
  ac_v1.set_additional_information("eta");
  ac_v2.set_additional_information("eta");
  ac_v3.set_additional_information("eta");
  ac_v4.set_additional_information("eta");
  auto ac_vars = VARS(ac_v1, ac_v2, ac_v3, ac_v4);

  // ###########################################
  //      Post-processing                     //
  // ###########################################
  const std::string main_folder_path = p.control_output;
  std::map<std::string, std::tuple<double, double>> map_threshold_integral = {{"c", {-1.1, 1.1}}};
  // Total free energy in the Cahn-Hilliard CSV (all variables), DOFs in both CSV files
  auto ch_p_pst = Parameters(
      Parameter("main_folder_path", main_folder_path),
      Parameter("calculation_path", "CahnHilliard"),
      Parameter("frequency", p.control_vtk_frequency), Parameter("level_of_detail", 1),
      Parameter("specialized_frequency", p.control_specialized_frequency),
      Parameter("integral_to_compute", map_threshold_integral),
      Parameter("enable_compute_dofs", true), Parameter("enable_save_specialized_at_iter", true));
  auto ac_p_pst = Parameters(
      Parameter("main_folder_path", main_folder_path), Parameter("calculation_path", "AllenCahn"),
      Parameter("frequency", p.control_vtk_frequency), Parameter("level_of_detail", 1),
      Parameter("specialized_frequency", p.control_specialized_frequency),
      Parameter("enable_compute_energies", false), Parameter("enable_compute_dofs", true),
      Parameter("enable_save_specialized_at_iter", true));

  // ####################
  //     operators     //
  // ####################
  const auto newton_params =
      Parameters(Parameter("description", "Newton solver "), Parameter("print_level", 1),
                 Parameter("rel_tol", 1.e-8), Parameter("abs_tol", 1.e-10),
                 Parameter("divergence_factor", p.control_divergence_factor));
  // CahnHilliard
  std::vector<SPA*> ch_spatials{&spatial_c, &spatial_mu};
  TransientOPE ch_oper(ch_spatials, {"CahnHilliard"}, scheme, "SplitTimeDerivative");
  // AllenCahn
  std::vector<SPA*> ac_spatials{&spatial_eta1, &spatial_eta2, &spatial_eta3, &spatial_eta4};
  TransientOPE ac_oper(ac_spatials, {"AllenCahn"}, scheme, "TimeDerivative");
  if (explicit_scheme) {
    ch_oper.overload_mass_solver(HypreSolverType::HYPRE_PCG);
    ch_oper.overload_mass_preconditioner(HyprePreconditionerType::HYPRE_DIAG_SCALE);
    ac_oper.overload_mass_solver(HypreSolverType::HYPRE_PCG);
    ac_oper.overload_mass_preconditioner(HyprePreconditionerType::HYPRE_DIAG_SCALE);
  } else {
    ch_oper.overload_nl_solver(NLSolverType::NEWTON, newton_params);
    ac_oper.overload_nl_solver(NLSolverType::NEWTON, newton_params);
    ac_oper.overload_solver(HypreSolverType::HYPRE_GMRES);
    ac_oper.overload_preconditioner(HyprePreconditionerType::HYPRE_ILU);
  }

  auto ch_pst = PST(&spatial_c, ch_p_pst);
  TransientPB ch_pb("CahnHilliard", ch_oper, ch_vars, {ch_coef, ch_coef}, ch_pst, ac_vars);
  auto ac_pst = PST(&spatial_eta1, ac_p_pst);
  TransientPB ac_pb("AllenCahn", ac_oper, ac_vars, {ac_coef, ac_coef, ac_coef, ac_coef}, ac_pst,
                    ch_vars);

  // ###################################################
  // AMR (option --amr): Kelly estimator, driven by the four grains (mesh shared by c and mu)
  // ###################################################
  mfem::ConstantCoefficient amr_coef{1.0};
  mfem::DiffusionIntegrator amr_integ{amr_coef};
  SlothErrorEstimators estimator(ErrorEstimatorType::KELLY, &amr_integ);
  MultiVariableMaxAMR<VARS> amr(*spatial_eta1.get_mesh(), spatial_eta1.is_nc_simplices(),
                                std::vector<std::string>{"eta_1", "eta_2", "eta_3", "eta_4"});
  if (p.control_amr) {
    auto amr_params =
        Parameters(Parameter("max_elem_error", p.control_amr_max_elem_error),
                   Parameter("amr_max_level", p.control_amr_level), Parameter("nc_limit", 0),
                   Parameter("max_preref_cycles", p.control_amr_level),
                   Parameter("rebalance", p.control_rebalance));
    amr.SetCriteria(&estimator, amr_params);
    ac_pb.set_amr(&amr);
  }

  // Coupling
  auto cc = Coupling("CahnHilliard/AllenCahn Coupling", ac_pb, ch_pb);

  // ###########################################
  // ###########################################
  //            Time-integration              //
  // ###########################################
  // ###########################################
  const double t_initial = 0.0;
  const auto base_time_params = Parameters(Parameter("initial_time", t_initial),
                                           Parameter("final_time", p.control_final_time),
                                           Parameter("time_step", p.control_time_step),
                                           Parameter("adaptive_time_step", p.control_adaptive_dt));
  const auto adaptive_time_params = Parameters(
      Parameter("time_step_min", p.control_dt_min), Parameter("time_step_max", p.control_dt_max),
      Parameter("time_step_growth_factor", p.control_growth_factor),
      Parameter("time_step_cutback_factor", p.control_cutback_factor),
      Parameter("newton_iterations_low", p.control_newton_low),
      Parameter("newton_iterations_high", p.control_newton_high),
      Parameter("max_time_step_rejections", 25));
  const auto time_params =
      p.control_adaptive_dt ? base_time_params + adaptive_time_params : base_time_params;
  auto time = TimeDiscretization(time_params, cc);

  time.solve();
  //---------------------------------------
  // footer
  //---------------------------------------
  Profiling::getInstance().print();
  MPI_Finalize();
  return 0;
}
