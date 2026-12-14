/**
 * @file main.cpp
 * @author ci230846 (clement.introini@cea.fr)
 * @brief 2D Multigrains (30) simulations from "Programming Phase-field modeling - Biner 2017" with
 * partitioned scheme (one problem per grain, the other grains being auxiliary variables) and
 * optional AMR
 * @version 0.2
 * @date 2026-10-19
 *
 * @copyright Copyright (c) 2026
 *
 */
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "./GrainsCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

struct TestParameters {
  // Physics
  double control_mobility = 5.;
  double control_lambda = 0.1;

  // Mesh
  double control_length = 32.;
  int control_nb_elements = 8;  // coarse mesh when AMR is enabled
  int control_refinement_level = 0;

  // AMR
  bool control_amr = true;
  int control_amr_level = 2;
  double control_amr_max_elem_error = 1.e-3;

  // Initial polycrystal
  const char* control_seeds_file = "initial-grain.txt";

  // Time
  double control_initial_time = 0.0;
  double control_final_time = 0.2;
  double control_time_step = 1.e-1;

  // Post-processing
  int control_save_frequency = 2;
  int control_level_of_detail = 1;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  args.AddOption(&p.control_mobility, "-m", "--mobility", "AllenCahn mobility.");
  args.AddOption(&p.control_lambda, "-la", "--lambda", "Capillary coefficient.");
  args.AddOption(&p.control_length, "-L", "--length", "Size of the square domain.");
  args.AddOption(&p.control_nb_elements, "-n", "--nb_elements",
                 "Number of elements in each direction (coarse mesh if AMR).");
  args.AddOption(&p.control_refinement_level, "-rl", "--refinement_level",
                 "Uniform refinement level of the mesh.");
  args.AddOption(&p.control_amr, "-amr", "--amr", "-no-amr", "--no-amr", "Enables AMR.");
  args.AddOption(&p.control_amr_level, "-al", "--amr_level", "Maximum AMR level.");
  args.AddOption(&p.control_amr_max_elem_error, "-ae", "--amr_max_elem_error",
                 "Maximum element error for AMR.");
  args.AddOption(&p.control_seeds_file, "-s", "--seeds", "Seed file: one grain per line (x y).");
  args.AddOption(&p.control_initial_time, "-ti", "--initial_time",
                 "Initial time of the simulation.");
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time of the simulation.");
  args.AddOption(&p.control_time_step, "-dt", "--time_step",
                 "Constant time-step of the simulation.");
  args.AddOption(&p.control_save_frequency, "-f", "--save_frequency", "Save frequency.");
  args.AddOption(&p.control_level_of_detail, "-lod", "--level_of_detail",
                 "Level of detail of the outputs.");

  args.Parse();

  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) {
      args.PrintUsage(mfem::out);
    }
    std::exit(EXIT_FAILURE);
  }
  if (mfem::Mpi::WorldRank() == 0) args.PrintOptions(mfem::out);
}

///---------------
/// Main program
///---------------
int main(int argc, char* argv[]) {
  setVerbosity(Verbosity::Quiet);
  //---------------------------------------
  // Initialize MPI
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

  // Number of grains (compile-time constant required by setCoupling<ngrains>)
  constexpr int ngrains = 30;

  // ###########################################
  // ###########################################
  //            Polycristaline                //
  // ###########################################
  // ###########################################
  const auto L = p.control_length;
  const auto NN = p.control_nb_elements;

  // Periodic Voronoi grains of the seed file (kernel generator, PreProcessing/Microstructure.hpp):
  // step fields (width 0), 1 in the grain of the nearest seed (minimum image) and 0 elsewhere,
  // grain i = seed i of the file (x y per line, other columns ignored). The fields are periodic
  // and defined everywhere, hence the same on every rank.
  Box<DIM> box;
  box.length = {L, L};
  box.periodic = {true, true};
  const auto tessellation = Tessellation<DIM>::from_file(p.control_seeds_file, box);
  const Microstructure<DIM> microstructure(tessellation, Bubbles<DIM>(box, {}), 0.);

  if (tessellation.nb_grains() != ngrains) {
    if (mfem::Mpi::WorldRank() == 0) {
      std::cerr << "The seed file " << p.control_seeds_file << " contains "
                << tessellation.nb_grains() << " grains whereas this test is compiled for "
                << ngrains << " grains." << std::endl;
    }
    return 1;
  }

  std::vector<std::function<double(const mfem::Vector&, double)>> vect_user_func;
  vect_user_func.reserve(ngrains);
  for (int id_grain = 0; id_grain < ngrains; ++id_grain) {
    vect_user_func.emplace_back(microstructure.grain_function(id_grain).getFunction());
  }

  // ###########################################
  // ###########################################
  //         Spatial Discretization           //
  // ###########################################
  // ###########################################
  const auto refinement_level = p.control_refinement_level;
  // Create translation vectors defining the periodicity
  mfem::Vector x_translation({L, 0.0});
  mfem::Vector y_translation({0.0, L});
  std::vector<mfem::Vector> translations = {x_translation, y_translation};

  // One spatial discretization per grain: own FE space, mesh shared by all the grains
  SPAS spatials =
      setPeriodicSpatialDiscretization(ngrains, "InlineSquareWithQuadrangles", 1, refinement_level,
                                       std::make_tuple(NN, NN, L, L), translations, true);

  {  // scope: every object referring to the meshes is destroyed before deleting them
    // ##############################
    //     Boundary conditions     //
    // ##############################
    auto boundaries = {Boundary("lower", 0, "Periodic"), Boundary("right", 1, "Periodic"),
                       Boundary("upper", 2, "Periodic"), Boundary("left", 3, "Periodic")};
    auto bcs = setBoundaryConditions(ngrains, spatials, boundaries);

    // ###########################################
    // ###########################################
    //      Variables
    // ###########################################
    // ###########################################
    std::vector<VARS> vars_grains;
    vars_grains.reserve(ngrains);  // mandatory: auxiliary pointers below point into this vector
    for (int i = 0; i < ngrains; ++i) {
      auto vv = VAR(spatials[i], bcs[i], "phi_" + std::to_string(i), Glossary::PhaseField, 2,
                    AnalyticalFunctions<DIM>(vect_user_func[i]));
      vv.set_additional_information("phi");
      vars_grains.emplace_back(vv);
    }

    // ###########################################
    // ###########################################
    //      Post-processing
    // ###########################################
    // ###########################################
    const std::string main_folder_path = "Saves";
    const auto level_of_detail = p.control_level_of_detail;
    const auto frequency = p.control_save_frequency;
    const bool enable_save_specialized_at_iter = true;
    std::string calculation_path = "GrainsProblem";
    std::map<std::string, std::tuple<double, double>> map_threshold_integral;
    for (int i = 0; i < ngrains; ++i) {
      map_threshold_integral["phi_" + std::to_string(i)] = std::make_tuple(-1.1, 1.1);
    }
    auto p_pst =
        Parameters(Parameter("main_folder_path", main_folder_path),
                   Parameter("calculation_path", calculation_path),
                   Parameter("frequency", frequency), Parameter("level_of_detail", level_of_detail),
                   Parameter("integral_to_compute", map_threshold_integral),
                   Parameter("enable_save_specialized_at_iter", enable_save_specialized_at_iter));
    auto pst_vec = PST(spatials[0], p_pst);

    // ###########################################
    // ###########################################
    //     Coefficients
    // ###########################################
    // ###########################################
    // Partitioned: the other grains are auxiliary variables -> explicit coupling
    const double mob = p.control_mobility;
    const double lambda = p.control_lambda;
    Coefficient grad_energy_i(Glossary::GradEnergy, Scheme::Implicit, GrainGradient());
    Coefficient double_well_exp_i(Glossary::FreeEnergy, Scheme::Implicit, ExplicitGrainGw());
    Coefficient capillary_i(Glossary::Capillary, lambda);
    Coefficient mobility_i(Glossary::Mobility, mob);
    Coefficient squares(Glossary::PhaseField, Scheme::Implicit, SumOfSquares());
    squares.set_name("Squares");
    std::vector<Coefficients> coeffs_i{
        Coefficients(double_well_exp_i, capillary_i, mobility_i, grad_energy_i)};

    // ###########################################
    // ###########################################
    //     Problems
    // ###########################################
    // ###########################################
    const int level_amr = p.control_amr_level;
    auto amr_params = Parameters(Parameter("max_elem_error", p.control_amr_max_elem_error),
                                 Parameter("amr_max_level", level_amr), Parameter("nc_limit", 0),
                                 Parameter("max_preref_cycles", level_amr));
    mfem::ConstantCoefficient amr_coef(1.0);  // must outlive the estimators
    // AMR objects: declared before the problems (destroyed after them) and inside this scope
    // (destroyed before the meshes), in the order integrator -> estimator -> AMR
    std::vector<std::unique_ptr<mfem::DiffusionIntegrator>> amr_integs;
    std::vector<std::unique_ptr<SlothErrorEstimators>> amr_estimators;
    std::vector<std::unique_ptr<MultiVariableMaxAMR<VARS>>> amrs;
    if (p.control_amr) {
      amr_integs.reserve(ngrains);
      amr_estimators.reserve(ngrains);
      amrs.reserve(ngrains);
    }

    // Operators are kept alive for the whole run: a TransientPB refers to its operator
    std::vector<std::unique_ptr<TransientOPE>> opes;
    opes.reserve(ngrains);
    std::vector<TransientPB> ac_pbs;
    ac_pbs.reserve(ngrains);

    for (int i = 0; i < ngrains; ++i) {
      // Operator
      opes.emplace_back(std::make_unique<TransientOPE>(
          std::vector<SPA*>{spatials[i]}, IntegratorList{"AllenCahn"},
          TimeScheme::EulerImplicit, "TimeDerivative"));

      // Auxiliary variables: all the other grains
      std::vector<VARS*> aux_ptrs;
      aux_ptrs.reserve(ngrains - 1);
      for (int j = 0; j < ngrains; ++j) {
        if (j != i) aux_ptrs.push_back(&vars_grains[j]);
      }
      ac_pbs.emplace_back(*opes.back(), vars_grains[i], coeffs_i, pst_vec);
      ac_pbs.back().set_auxvariables(std::move(aux_ptrs));

      // AMR
      // Pilot variable: phi_i (the other grains take part in the derefinement decision as
      // pilot variables of their own problem)
      if (p.control_amr) {
        amr_integs.emplace_back(std::make_unique<mfem::DiffusionIntegrator>(amr_coef));
        amr_estimators.emplace_back(std::make_unique<SlothErrorEstimators>(
            ErrorEstimatorType::KELLY, amr_integs.back().get()));
        amrs.emplace_back(std::make_unique<MultiVariableMaxAMR<VARS>>(
            *spatials[i]->get_mesh(), spatials[i]->is_nc_simplices(),
            std::vector<std::string>{"phi_" + std::to_string(i)}));
        amrs.back()->SetCriteria(amr_estimators.back().get(), amr_params);
        ac_pbs.back().set_amr(amrs.back().get());
      }
    }
    ac_pbs.back().set_vtk_coefficients({squares});

    // ###########################################
    // ###########################################
    //            Coupling                      //
    // ###########################################
    // ###########################################
    auto cc = setCoupling<ngrains>("Multigrains", ac_pbs);

    // ###########################################
    // ###########################################
    //            Time-integration              //
    // ###########################################
    // ###########################################
    const auto t_initial = p.control_initial_time;
    const auto t_final = p.control_final_time;
    const auto dt = p.control_time_step;
    auto time_params =
        Parameters(Parameter("initial_time", t_initial), Parameter("vtk_unified", true),
                   Parameter("final_time", t_final), Parameter("time_step", dt));
    auto time = TimeDiscretization(time_params, cc);

    time.solve();
  }

  deleteSpatialDiscretization(spatials);

  //---------------------------------------
  // Profiling stop
  //---------------------------------------
  Profiling::getInstance().print();
  //---------------------------------------
  // MPI is finalized automatically by mfem::Mpi at exit, i.e. after the
  // destruction of the SLOTH/MFEM/hypre objects.
  //---------------------------------------
  return 0;
}
