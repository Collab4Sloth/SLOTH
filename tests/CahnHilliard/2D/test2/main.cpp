/**
 * @file main.cpp
 * @author ci230846  (clement.introini@cea.fr)
 * @brief 2D spinodal decomposition solved by Cahn-Hilliard equations (PFHub benchmark 1b)
 *
 * Same main.cpp for the uniform mesh (test2) and the AMR version (test2_amr, option --amr):
 *   - uniform : 100 x 100 elements (default)
 *   - AMR     : 25 x 25 elements + 2 levels of refinement (--amr -n 25 -al 2), i.e. the same finest
 *               mesh size as the uniform case. The mesh is rebalanced between processes after each
 *               AMR pass.
 * Time scheme (--scheme): EulerImplicit (default), BDF2, EulerExplicit or RungeKutta4.
 * Adaptive time-step (--adaptive_dt): controlled by the number of Newton iterations (the time-step
 * grows by 25 % if <= 5 iterations, decreases if >= 10), between 0.1 and 20. Without Newton solve
 * (explicit schemes) the time-step is kept constant.
 * The number of degrees of freedom (column DOFs[-]) is written in the CSV file.
 *
 * @version 0.2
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

#include "./CahnHilliardCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

struct TestParameters {
  // Mesh
  int control_nb_elements = 100;  // in each direction (coarse mesh when AMR is enabled)
  // AMR
  bool control_amr = false;
  int control_amr_level = 2;
  double control_amr_max_elem_error = 1.e-3;
  bool control_rebalance = true;
  // Time
  const char* control_scheme = "EulerImplicit";
  double control_final_time = 10.;
  double control_time_step = 1.;
  bool control_adaptive_dt = false;
  double control_dt_min = 1.e-1;
  double control_dt_max = 20.;
  double control_growth_factor = 1.25;
  double control_cutback_factor = 0.5;
  int control_newton_low = 5;
  int control_newton_high = 10;
  // Post-processing
  int control_vtk_frequency = 100;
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
                 "Time scheme: EulerImplicit, BDF2, EulerExplicit or RungeKutta4.");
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
  // One FE space per variable, on the same mesh (nonconforming if AMR)
  const int nx = p.control_nb_elements, ny = p.control_nb_elements;
  const double lx = 200, ly = 200;
  const int fe_order = 1;
  const int level_uniform_refinement = 0;
  SPA spatial_phi("InlineSquareWithQuadrangles", fe_order, level_uniform_refinement,
                  std::make_tuple(nx, ny, lx, ly), p.control_amr);
  SPA spatial_mu(spatial_phi.get_mesh(), fe_order);

  auto boundaries = {Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                     Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann")};
  auto bcs_phi = BCS(&spatial_phi, boundaries);
  auto bcs_mu = BCS(&spatial_mu, boundaries);

  // ####################
  //     coefficients  //
  // ####################
  Coefficient grad_energy(Glossary::GradEnergy, Scheme::Implicit, GradEnergy());
  Coefficient double_well(Glossary::FreeEnergy, Scheme::Implicit, DoubleWell());
  Coefficient capillary(Glossary::Capillary, 2.0);
  Coefficient mobility(Glossary::Mobility, 5.0);
  Coefficients ch_coeffs(double_well, capillary, mobility, grad_energy);

  // ####################
  //     variables     //
  // ####################
  auto phi_ic_fct = std::function<double(const mfem::Vector&, double)>(
      [](const mfem::Vector& x, [[maybe_unused]] double time) {
        const double co = 0.5;
        const double epsilon = 0.01;
        const double xx = x[0];
        const double yy = x[1];
        return co +
               epsilon * (std::cos(0.105 * xx) * std::cos(0.11 * yy) +
                          (std::cos(0.13 * xx) * std::cos(0.087 * yy)) *
                              (std::cos(0.13 * xx) * std::cos(0.087 * yy)) +
                          (std::cos(0.025 * xx - 0.15 * yy) * std::cos(0.07 * xx - 0.02 * yy)));
      });
  auto phi_ic = AnalyticalFunctions<DIM>(phi_ic_fct);
  const double mu_ic = 0.0;
  auto phi = VAR(&spatial_phi, bcs_phi, "phi", Glossary::PhaseField, 2, phi_ic);
  auto mu = VAR(&spatial_mu, bcs_mu, "mu", Glossary::ChemicalPotential, 2, mu_ic);
  auto ch_vars = VARS(phi, mu);

  // ###################################################
  //   One physics = one operator + integrators       //
  //   F(u) : SplitTimeDerivative                     //
  //   G(U) : CahnHilliard                            //
  // ###################################################
  SPAS spatials{&spatial_phi, &spatial_mu};  // One FE space per variable
  TransientOPE ch_oper(spatials, {"CahnHilliard"}, scheme, "SplitTimeDerivative");
  if (explicit_scheme) {
    ch_oper.overload_mass_solver(HypreSolverType::HYPRE_PCG);
    ch_oper.overload_mass_preconditioner(HyprePreconditionerType::HYPRE_DIAG_SCALE);
  } else {
    ch_oper.overload_nl_solver(
        NLSolverType::NEWTON,
        Parameters(Parameter("description", "Newton solver "), Parameter("print_level", 1),
                   Parameter("rel_tol", 1.e-8), Parameter("abs_tol", 1.e-11)));
  }

  // ###################################################
  // Post-Processing
  // ###################################################
  const std::string main_folder_path = p.control_output;
  const std::string calculation_path = "CahnHilliard";
  // Integral of the order parameter (mass conservation)
  std::map<std::string, std::tuple<double, double>> map_threshold_integral = {{"phi", {-1.1, 1.1}}};
  auto p_pst =
      Parameters(Parameter("main_folder_path", main_folder_path),
                 Parameter("calculation_path", calculation_path),
                 Parameter("frequency", p.control_vtk_frequency), Parameter("level_of_detail", 1),
                 Parameter("enable_save_specialized_at_iter", true),
                 Parameter("specialized_frequency", p.control_specialized_frequency),
                 Parameter("enable_compute_dofs", true),
                 Parameter("integral_to_compute", map_threshold_integral));
  auto ch_pst = PST(&spatial_phi, p_pst);

  // ###################################################
  // Problem
  // ###################################################
  TransientPB ch_pb(ch_oper, ch_vars, {ch_coeffs, ch_coeffs}, ch_pst);

  // AMR (option --amr): Kelly estimator on phi
  mfem::ConstantCoefficient amr_coef{1.0};
  mfem::DiffusionIntegrator amr_integ{amr_coef};
  SlothErrorEstimators estimator(ErrorEstimatorType::KELLY, &amr_integ);
  SingleVariableAMR<VARS> amr(*spatial_phi.get_mesh(), spatial_phi.is_nc_simplices(), 0);
  if (p.control_amr) {
    auto amr_params =
        Parameters(Parameter("max_elem_error", p.control_amr_max_elem_error),
                   Parameter("amr_max_level", p.control_amr_level), Parameter("nc_limit", 0),
                   Parameter("max_preref_cycles", p.control_amr_level),
                   Parameter("rebalance", p.control_rebalance));
    amr.SetCriteria(&estimator, amr_params);
    ch_pb.set_amr(&amr);
  }

  // Coupling : here only composed of one problem
  auto cc = Coupling("CahnHilliard Coupling", ch_pb);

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
