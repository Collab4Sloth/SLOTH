/**
 * @file FissionGasRun.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @brief Run options and time-step law shared by the fission-gas cases test2, test3 and test3sym
 * @version 0.1
 * @date 2026-12-09
 *
 * Copyright CEA (c) 2026
 *
 */
#pragma once

#include <algorithm>
#include <cstdlib>
#include <functional>

#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Run options common to the cases: time stepping, model scalings, AMR, solvers, outputs.
 *
 * @details The final time and the largest time step depend on the case and are given to the
 *          constructor. A case derives its own parameters from this structure.
 */
struct FissionGasRunParameters {
  FissionGasRunParameters(const double final_time, const double dt_max)
      : control_final_time(final_time), control_dt_max(dt_max) {}

  double control_initial_time = 0.;
  double control_final_time;
  // dt = dt_ratio * t, bounded by dt_min and dt_max; dt = dt_min past dt_switch (0 disables).
  double control_dt_ratio = 1.e-2;
  double control_dt_min = 1.;
  double control_dt_max;
  double control_dt_switch = 0.;
  // Scaling applied to both production rates (0 isolates the conservation properties).
  double control_source_factor = 1.;
  double control_diffusivity_factor = 1.;
  double control_mobility_factor = 1.;
  // Semi-implicit treatment of the products of distinct order parameters.
  bool control_semi_implicit = true;
  // Time scheme of the monolithic scheme: implicit Euler (default) or conservative BDF2.
  bool control_mono_bdf2 = false;
  // Levels of uniform refinement of the mesh.
  int control_refinement_level = 0;
  // AMR on the order-parameter problem (the bubble/grain-boundary problem).
  bool control_amr = true;
  double error_el_amr = 1e-4;
  int max_level_amr = 2;
  // Solver diagnostics and controls.
  bool control_verbose = false;
  int control_newton_iter = 100;
  double control_newton_rtol = 1.e-10;
  // Number of time steps between two saves of the fields.
  int control_save_frequency = 50;
};

/**
 * @brief Declare the run options common to the cases (call before the options of the case).
 */
inline void add_run_options(mfem::OptionsParser& args, FissionGasRunParameters& p) {
  args.AddOption(&p.control_initial_time, "-i", "--initial_time",
                 "Initial time of the simulation.");
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time of the simulation.");
  args.AddOption(&p.control_dt_ratio, "-dtr", "--time_step_ratio",
                 "Ratio between the time-step and the current time.");
  args.AddOption(&p.control_dt_min, "-dtmin", "--time_step_min", "Smallest time-step.");
  args.AddOption(&p.control_dt_max, "-dtmax", "--time_step_max", "Largest time-step.");
  args.AddOption(&p.control_dt_switch, "-dts", "--dt_switch",
                 "Time past which the time step drops to its minimum (0 disables).");
  args.AddOption(&p.control_source_factor, "-sf", "--source_factor",
                 "Scaling applied to the production rates of gas atoms and vacancies.");
  args.AddOption(&p.control_diffusivity_factor, "-df", "--diffusivity_factor",
                 "Scaling applied to the diffusivity of both species.");
  args.AddOption(&p.control_mobility_factor, "-lf", "--mobility_factor",
                 "Scaling applied to the mobility of the order parameters.");
  args.AddOption(&p.control_semi_implicit, "-si", "--semi_implicit", "-fi", "--fully_implicit",
                 "Treat the products of distinct order parameters semi-implicitly.");
  args.AddOption(&p.control_mono_bdf2, "-mbdf2", "--mono_bdf2", "-meuler", "--mono_euler_implicit",
                 "Time scheme of the monolithic scheme: conservative BDF2 or implicit Euler.");
  args.AddOption(&p.control_refinement_level, "-l", "--refinement_level",
                 "Number of levels of uniform refinement of the mesh.");
  args.AddOption(&p.control_amr, "-amr", "--amr", "-noamr", "--no_amr",
                 "Enable AMR on the order-parameter problem.");
  args.AddOption(&p.error_el_amr, "-erm_amr", "--error_max_amr", "Local AMR error threshold.");
  args.AddOption(&p.max_level_amr, "-elm_amr", "--max_element_amr",
                 "Maximum AMR refinement levels.");
  args.AddOption(&p.control_verbose, "-v", "--verbose", "-q", "--quiet",
                 "Print the convergence history of the nonlinear solvers.");
  args.AddOption(&p.control_newton_iter, "-nit", "--newton_iter",
                 "Maximum number of iterations of the nonlinear solvers.");
  args.AddOption(&p.control_newton_rtol, "-nrt", "--newton_rtol",
                 "Relative tolerance of the nonlinear solvers.");
  args.AddOption(&p.control_save_frequency, "-freq", "--save_frequency",
                 "Number of time steps between two saves of the fields.");
}

/**
 * @brief Parse the options (after those of the case), stop on an invalid option, print them.
 */
inline void parse_run_options(mfem::OptionsParser& args) {
  args.Parse();
  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) args.PrintUsage(mfem::out);
    std::exit(EXIT_FAILURE);
  }
  if (mfem::Mpi::WorldRank() == 0) args.PrintOptions(mfem::out);
}

/**
 * @brief Time-step law: dt = dt_ratio * t bounded by [dt_min, dt_max], and dt_min past dt_switch
 *        (if dt_switch > 0).
 */
inline std::function<double(double)> time_step_law(const FissionGasRunParameters& p) {
  const double dt_ratio = p.control_dt_ratio;
  const double dt_min = p.control_dt_min;
  const double dt_max = p.control_dt_max;
  const double dt_switch = p.control_dt_switch;
  return [dt_ratio, dt_min, dt_max, dt_switch](double time) {
    if (dt_switch > 0. && time >= dt_switch) {
      return dt_min;
    }
    return std::clamp(dt_ratio * time, dt_min, dt_max);
  };
}
