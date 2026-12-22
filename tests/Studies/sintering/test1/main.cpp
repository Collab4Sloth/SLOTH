/**
 * @file main.cpp
 * @author ci230846  (clement.introini@cea.fr)
 * @brief  Sintering test taken from "Programming Phase-field modeling - Biner 2017"
 *         (two particles, Cahn-Hilliard for the density c coupled with Allen-Cahn for the grains)
 *
 * Same main.cpp for the uniform mesh (test1) and the AMR version (test1_amr, option --amr):
 *   - uniform : 200 x 200 elements (default)
 *   - AMR     : 50 x 50 elements + 2 levels of refinement (--amr -n 50 -al 2), i.e. the same finest
 *               mesh size as the uniform case. The mesh is rebalanced between processes after each
 *               AMR pass.
 * The physical parameters and the time-step are those of Biner (finite differences, 100 x 100
 * points with dx = 0.5).
 * The number of degrees of freedom (column DOFs[-], all the variables of each problem) is written
 * in the CSV files to compare the uniform and AMR calculations.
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

#include "./SinteringCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

struct TestParameters {
  // Mesh
  int control_nb_elements = 200;  // in each direction (coarse mesh when AMR is enabled)
  // AMR
  bool control_amr = false;
  int control_amr_level = 2;
  double control_amr_max_elem_error = 5.e-4;
  bool control_rebalance = true;
  // Time
  double control_final_time = 2.e-4;
  double control_time_step = 1.e-4;
  // Post-processing
  int control_vtk_frequency = 1;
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
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time of the simulation.");
  args.AddOption(&p.control_time_step, "-dt", "--time_step", "Time-step of the simulation.");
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

  // ###########################################
  // ###########################################
  //         Spatial Discretization           //
  // ###########################################
  // One FE space per variable, all on the same mesh (nonconforming if AMR)
  const int nx = p.control_nb_elements, ny = p.control_nb_elements;
  const double lx = 50, ly = 50;
  const int fe_order = 1;
  const int level_uniform_refinement = 0;
  SPA spatial_c("InlineSquareWithQuadrangles", fe_order, level_uniform_refinement,
                std::make_tuple(nx, ny, lx, ly), p.control_amr);
  SPA spatial_mu(spatial_c.get_mesh(), fe_order);
  SPA spatial_eta1(spatial_c.get_mesh(), fe_order);
  SPA spatial_eta2(spatial_c.get_mesh(), fe_order);

  auto boundaries = {Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                     Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann")};
  // CahnHilliard
  auto ch_bcs_c = BoundaryConditions<FECollection, DIM>(&spatial_c, boundaries);
  auto ch_bcs_mu = BoundaryConditions<FECollection, DIM>(&spatial_mu, boundaries);
  // AllenCahn
  auto ac_bcs_eta1 = BoundaryConditions<FECollection, DIM>(&spatial_eta1, boundaries);
  auto ac_bcs_eta2 = BoundaryConditions<FECollection, DIM>(&spatial_eta2, boundaries);

  // ####################
  //     Coefficients    //
  // ####################

  // CahnHilliard
  Coefficient ch_grad_energy(Glossary::GradEnergy, Scheme::Implicit, GradC());
  Coefficient ch_energy(Glossary::FreeEnergy, Scheme::Implicit, Gc());
  Coefficient ch_capillary(Glossary::Capillary, 5.);
  Coefficient ch_mobility(Glossary::Mobility, Scheme::Explicit, D());
  Coefficients ch_coeffs(ch_energy, ch_capillary, ch_mobility, ch_grad_energy);

  // AllenCahn
  Coefficient ac_grad_energy(Glossary::GradEnergy, Scheme::Implicit, Gradeta());
  Coefficient ac_energy(Glossary::FreeEnergy, Scheme::Implicit, Geta());
  Coefficient ac_capillary(Glossary::Capillary, 2.0);
  Coefficient ac_mobility(Glossary::Mobility, 10.0);
  Coefficients ac_coeffs(ac_energy, ac_capillary, ac_mobility, ac_grad_energy);

  // ####################
  //     variables     //
  // ####################
  // Two particles: radius 10 centred at (25, 20) and radius 5 centred at (25, 35)
  auto in_particle = [](const mfem::Vector& x, const double yc, const double r) {
    const double xx = x[0] - 25;
    const double yy = x[1] - yc;
    return std::sqrt(xx * xx + yy * yy) < r;
  };

  // CahnHilliard
  auto ch_initial_condition =
      std::function<double(const mfem::Vector&, double)>([&](const mfem::Vector& x, double) {
        return (in_particle(x, 20, 10) || in_particle(x, 35, 5)) ? 1. : 0.;
      });
  auto ch_initial_condition_mu =
      std::function<double(const mfem::Vector&, double)>([&](const mfem::Vector& x, double time) {
        const double phi = ch_initial_condition(x, time);
        return 2 * phi * (1 - phi) * (1 - 2 * phi);
      });
  auto ch_v1 = VAR(&spatial_c, ch_bcs_c, "c", Glossary::PhaseField, 2, ch_initial_condition);
  ch_v1.set_additional_information("c");
  auto ch_v2 =
      VAR(&spatial_mu, ch_bcs_mu, "mu", Glossary::ChemicalPotential, 2, ch_initial_condition_mu);
  ch_v2.set_additional_information("mu");
  auto ch_vars = VARS(ch_v1, ch_v2);

  // AllenCahn
  auto ac_initial_condition_1 = std::function<double(const mfem::Vector&, double)>(
      [&](const mfem::Vector& x, double) { return in_particle(x, 20, 10) ? 1. : 0.; });
  auto ac_initial_condition_2 = std::function<double(const mfem::Vector&, double)>(
      [&](const mfem::Vector& x, double) { return in_particle(x, 35, 5) ? 1. : 0.; });
  auto ac_v1 = VAR(&spatial_eta1, ac_bcs_eta1, "eta_1", Glossary::PhaseField, 2,
                   AnalyticalFunctions<DIM>(ac_initial_condition_1));
  ac_v1.set_additional_information("eta");
  auto ac_v2 = VAR(&spatial_eta2, ac_bcs_eta2, "eta_2", Glossary::PhaseField, 2,
                   AnalyticalFunctions<DIM>(ac_initial_condition_2));
  ac_v2.set_additional_information("eta");
  auto ac_vars = VARS(ac_v1, ac_v2);

  // ###################################################
  //   Two physics = two operators + integrators      //
  //   TransientOPE + time scheme (eg. EulerImplicit) //
  //   F(u) : SplitTimeDerivative  , TimeDerivative   //
  //   G(U) : CahnHilliard         ; AllenCahn        //
  // ###################################################

  // CahnHilliard
  std::vector<SPA*> spatials{&spatial_c, &spatial_mu};
  TransientOPE ch_oper(spatials, {"CahnHilliard"}, TimeScheme::EulerImplicit,
                       "SplitTimeDerivative");
  ch_oper.overload_nl_solver(
      NLSolverType::NEWTON,
      Parameters(Parameter("description", "Newton solver "), Parameter("print_level", 1),
                 Parameter("rel_tol", 1.e-10), Parameter("abs_tol", 1.e-14)));
  // AllenCahn
  std::vector<SPA*> ac_spatials{&spatial_eta1, &spatial_eta2};
  TransientOPE ac_oper(ac_spatials, {"AllenCahn"}, TimeScheme::EulerImplicit, "TimeDerivative");
  ac_oper.overload_nl_solver(
      NLSolverType::NEWTON,
      Parameters(Parameter("description", "Newton solver "), Parameter("print_level", 1),
                 Parameter("rel_tol", 1.e-10), Parameter("abs_tol", 1.e-14)));

  // ###################################################
  // Post-Processing
  // VTK -> paraview
  // CSV -> python script
  // ###################################################
  const std::string main_folder_path = p.control_output;
  const std::string calculation_path = "CahnHilliard_AllenCahn";
  // Integral of the density c (mass conservation)
  std::map<std::string, std::tuple<double, double>> map_threshold_integral = {{"c", {-1.1, 1.1}}};
  auto param_unified_pst =
      Parameters(Parameter("main_folder_path", main_folder_path),
                 Parameter("calculation_path", calculation_path),
                 Parameter("frequency", p.control_vtk_frequency),
                 Parameter("enable_save_specialized_at_iter", true),
                 Parameter("specialized_frequency", p.control_specialized_frequency),
                 Parameter("enable_compute_energies", true), Parameter("enable_compute_dofs", true),
                 Parameter("integral_to_compute", map_threshold_integral));

  // Post-processing object (unified) associated with a mesh
  auto unified_pst = PST(&spatial_c, param_unified_pst);

  // ###################################################
  // Problems
  // ###################################################
  // A vector of coefficients must be defined : one per variable, here the same
  // ch_vars = primary variables, ac_vars = auxiliary variables
  TransientPB ch_pb("Cahn-Hilliard", ch_oper, ch_vars, {ch_coeffs, ch_coeffs}, unified_pst,
                    ac_vars);
  // ac_vars = primary variables, ch_vars = auxiliary variables
  TransientPB ac_pb("Allen-Cahn", ac_oper, ac_vars, {ac_coeffs, ac_coeffs}, unified_pst, ch_vars);

  // ###################################################
  // AMR (option --amr): Kelly estimator, driven by the two grains (the mesh is shared by c and mu)
  // ###################################################
  mfem::ConstantCoefficient amr_coef_ac{1.0};
  mfem::DiffusionIntegrator amr_integ_ac{amr_coef_ac};
  SlothErrorEstimators estimator_ac(ErrorEstimatorType::KELLY, &amr_integ_ac);
  MultiVariableMaxAMR<VARS> amr_ac(*spatial_eta1.get_mesh(), spatial_eta1.is_nc_simplices(),
                                   std::vector<std::string>{"eta_1", "eta_2"});
  if (p.control_amr) {
    auto amr_params =
        Parameters(Parameter("max_elem_error", p.control_amr_max_elem_error),
                   Parameter("amr_max_level", p.control_amr_level), Parameter("nc_limit", 0),
                   Parameter("max_preref_cycles", p.control_amr_level),
                   Parameter("rebalance", p.control_rebalance));
    amr_ac.SetCriteria(&estimator_ac, amr_params);
    ac_pb.set_amr(&amr_ac);
  }

  // ###################################################
  // Coupling : here  composed of two problem
  // ###################################################
  auto cc = Coupling("Main coupling ", ac_pb, ch_pb);

  // ###########################################
  // ###########################################
  //            Resolution                    //
  // ###########################################
  // ###########################################
  const double t_initial = 0.0;
  auto time_params = Parameters(
      Parameter("initial_time", t_initial), Parameter("final_time", p.control_final_time),
      Parameter("time_step", p.control_time_step), Parameter("vtk_unified", true));
  auto time = TimeDiscretization(time_params, cc);

  time.solve();
  //---------------------------------------
  // footer
  //---------------------------------------
  Profiling::getInstance().print();
  MPI_Finalize();
  return 0;
}
