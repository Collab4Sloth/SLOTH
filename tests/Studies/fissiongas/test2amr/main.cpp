/**
 * @file main.cpp
 * @author Tommaso Barani
 * @brief Periodic 2D Voro++ polycrystal with grain-boundary bubbles, based on Kim et al.,
 * Materials Theory 6:7 (2022), Figs. 3–4. AMR version.
 *
 * Model parameters are from Kim et al.'s 1800 K comparison. Lengths are in nm, time
 * in 0.1 s, and energy density in 64e9 J/m3.
 *
 * Copyright CEA (c) 2026
 *
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "./FissionGasCoefficients.hpp"
#include "AnalyticalFunctions/AnalyticalFunctions.hpp"
#include "Coefficients/Coefficient.hpp"
#include "Glossary/Glossary.hpp"
#include "Options/TimeOptions.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"
#include "voro++.hh"

constexpr int NB_GRAINS = 5;
constexpr int NB_OPS = NB_GRAINS + 1;  // grains + bubble
constexpr double BOX_SIZE = 20000.;
constexpr double INTERFACE_WIDTH = 480.;
using Point = std::array<double, 2>;
using Edge = std::array<Point, 2>;
constexpr std::array<Point, NB_GRAINS> grain_seeds{{
    {0.22 * BOX_SIZE, 0.20 * BOX_SIZE}, {0.71 * BOX_SIZE, 0.16 * BOX_SIZE},
    {0.40 * BOX_SIZE, 0.50 * BOX_SIZE}, {0.77 * BOX_SIZE, 0.72 * BOX_SIZE},
    {0.17 * BOX_SIZE, 0.82 * BOX_SIZE},
}};

struct TestParameters {
  double control_initial_time = 0.;
  double control_final_time = 1.2e9;
  // Same time-step ramp as test1: dt = dt_ratio * t, bounded by dt_min and dt_max.
  double control_dt_ratio = 1.e-2;
  double control_dt_min = 1.;
  double control_dt_max = 1.e5;
  // Number of initial bubbles on the grain boundaries, and their radius.
  int control_nb_bubbles = 14;
  double control_bubble_radius = 730.;
  // Scaling applied to both production rates (0 isolates the conservation properties).
  double control_source_factor = 1.;
  // Semi-implicit treatment of the products of order parameters (see test1).
  bool control_semi_implicit = true;
  // Levels of uniform refinement of the mesh.
  int control_refinement_level = 0;
  // AMR on the order-parameter problem (the bubble/grain-boundary problem).
  double error_el_amr = 1e-4;
  int max_level_amr = 2;
  bool control_amr = true;
  // Solver diagnostics and controls.
  bool control_verbose = false;
  int control_newton_iter = 100;
  double control_newton_rtol = 1.e-10;
  // Number of time steps between two saves of the fields.
  int control_save_frequency = 50;
  double control_dt_switch = 0.;
  double control_diffusivity_factor = 1.;
  double control_mobility_factor = 1.;
  double control_element_size = 160.;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  args.AddOption(&p.control_initial_time, "-i", "--initial_time",
                 "Initial time of the simulation.");
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time of the simulation.");
  args.AddOption(&p.control_dt_ratio, "-dtr", "--time_step_ratio",
                 "Ratio between the time-step and the current time.");
  args.AddOption(&p.control_dt_min, "-dtmin", "--time_step_min", "Smallest time-step.");
  args.AddOption(&p.control_dt_max, "-dtmax", "--time_step_max", "Largest time-step.");
  args.AddOption(&p.control_nb_bubbles, "-nb", "--nb_bubbles",
                 "Number of initial bubbles placed on the grain boundaries.");
  args.AddOption(&p.control_bubble_radius, "-r", "--bubble_radius", "Initial radius of the bubbles.");
  args.AddOption(&p.control_source_factor, "-sf", "--source_factor",
                 "Scaling applied to the production rates of gas atoms and vacancies.");
  args.AddOption(&p.control_semi_implicit, "-si", "--semi_implicit", "-fi", "--fully_implicit",
                 "Treat the products of distinct order parameters semi-implicitly.");
  args.AddOption(&p.control_refinement_level, "-l", "--refinement_level",
                 "Number of levels of uniform refinement of the mesh.");
  args.AddOption(&p.error_el_amr, "-erm_amr", "--error_max_amr", "Max error for AMR");
  args.AddOption(&p.max_level_amr, "-elm_amr", "--max_element_amr",
                 "Max #elements for AMR subvision");
  args.AddOption(&p.control_amr, "-amr", "--amr", "-noamr", "--no_amr",
                 "Enable AMR on the order-parameter problem.");
  args.AddOption(&p.control_verbose, "-v", "--verbose", "-q", "--quiet",
                 "Print the convergence history of the nonlinear solvers.");
  args.AddOption(&p.control_newton_iter, "-nit", "--newton_iter",
                 "Maximum number of iterations of the nonlinear solvers.");
  args.AddOption(&p.control_newton_rtol, "-nrt", "--newton_rtol",
                 "Relative tolerance of the nonlinear solvers.");
  args.AddOption(&p.control_diffusivity_factor, "-df", "--diffusivity_factor",
                 "Scaling applied to the diffusivity of both species.");
  args.AddOption(&p.control_mobility_factor, "-lf", "--mobility_factor",
                 "Scaling applied to the mobility of the order parameters.");
  args.AddOption(&p.control_save_frequency, "-freq", "--save_frequency",
                 "Number of time steps between two saves of the fields.");
  args.AddOption(&p.control_dt_switch, "-dts", "--dt_switch",
                 "Time past which the time step drops to its minimum (0 disables).");
  args.AddOption(&p.control_element_size, "-dx", "--element_size", "Approximate element size (nm).");

  args.Parse();

  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) {
      args.PrintUsage(mfem::out);
      std::exit(EXIT_FAILURE);
    }
  }
  if (mfem::Mpi::WorldRank() == 0) args.PrintOptions(mfem::out);
}

std::vector<Edge> voronoi_edges() {
  // Extrude the seeds in a thin container. A vertical face
  // between distinct grains projects to a 2D grain-boundary segment.
  voro::container grains(0., BOX_SIZE, 0., BOX_SIZE, -0.5, 0.5, 3, 3, 1, true, true, false, 8);
  for (int i = 0; i < NB_GRAINS; ++i) {
    grains.put(i, grain_seeds[i][0], grain_seeds[i][1], 0.);
  }
  std::vector<Edge> edges;
  voro::voronoicell_neighbor cell;
  voro::c_loop_all grain(grains);
  std::vector<double> vertices;
  std::vector<int> neighbors, faces;
  if (grain.start()) {
    do {
      MFEM_VERIFY(grains.compute_cell(cell, grain), "Voro++ could not construct a grain cell.");
      double x, y, z;
      grain.pos(x, y, z);
      cell.vertices(x, y, z, vertices);
      cell.neighbors(neighbors);
      cell.face_vertices(faces);
      std::size_t offset = 0;
      for (int neighbor : neighbors) {
        const int size = faces[offset++];
        if (neighbor > grain.pid() && size == 4) {
          Edge edge;
          int ends = 0;
          for (int j = 0; j < size; ++j) {
            const auto vertex = 3 * faces[offset + j];
            if (vertices[vertex + 2] < 0.) {
              MFEM_VERIFY(ends < 2, "Invalid lateral Voronoi face.");
              edge[ends++] = {vertices[vertex], vertices[vertex + 1]};
            }
          }
          MFEM_VERIFY(ends == 2, "Invalid lateral Voronoi face.");
          edges.push_back(edge);
        }
        offset += size;
      }
    } while (grain.inc());
  }
  MFEM_VERIFY(!edges.empty(), "Voro++ produced no grain boundaries.");
  return edges;
}

// Signed distance to the closest bounding bisector, positive in this grain.
// Periodic images of the same grain are not physical interfaces.
double grain_distance(const mfem::Vector& x, int grain) {
  const auto& seed = grain_seeds[grain];
  const double dx = std::remainder(x[0] - seed[0], BOX_SIZE);
  const double dy = std::remainder(x[1] - seed[1], BOX_SIZE);
  double distance = std::numeric_limits<double>::max();
  for (int i = 0; i < NB_GRAINS; ++i) {
    if (i == grain) continue;
    for (int ix = -1; ix <= 1; ++ix) {
      for (int iy = -1; iy <= 1; ++iy) {
        const double sx = grain_seeds[i][0] - seed[0] + ix * BOX_SIZE;
        const double sy = grain_seeds[i][1] - seed[1] + iy * BOX_SIZE;
        const double length = std::hypot(sx, sy);
        distance = std::min(distance, 0.5 * length - (dx * sx + dy * sy) / length);
      }
    }
  }
  return distance;
}

///---------------
/// Main program
///---------------
int main(int argc, char* argv[]) {
  //---------------------------------------
  // Initialize MPI and HYPRE
  //---------------------------------------
  mfem::Mpi::Init(argc, argv);
  mfem::Hypre::Init();
  //---------------------------------------
  Profiling::getInstance().enable();

  TestParameters p;
  mfem::OptionsParser args(argc, argv);
  common_parameters(args, p);

  setVerbosity(p.control_verbose ? Verbosity::Debug : Verbosity::Quiet);

  /////////////////////////
  const int DIM = 2;
  using FECollection = Test<DIM>::FECollection;
  using VARS = Test<DIM>::VARS;
  using VAR = Test<DIM>::VAR;
  using PST = Test<DIM>::PST;
  using SPA = Test<DIM>::SPA;
  /////////////////////////
  using OPE = TransientOperator<FECollection, DIM>;
  using PB = Problem<OPE, VARS, PST>;

  const std::string& main_folder_path = "Saves";

  // ###########################################
  //         Spatial Discretization           //
  // ###########################################
  const int order_fe = 1;
  const int refinement_level = p.control_refinement_level;
  MFEM_VERIFY(p.control_element_size > 0. && p.control_element_size <= BOX_SIZE / 3.,
              "Element size must be positive and leave at least three cells per period.");
  const int n = static_cast<int>(std::round(BOX_SIZE / p.control_element_size));
  const auto dimensions = std::make_tuple(n, n, BOX_SIZE, BOX_SIZE);
  const std::vector<mfem::Vector> translations{
      mfem::Vector({BOX_SIZE, 0.}), mfem::Vector({0., BOX_SIZE})};
  SPA spatial("InlineSquareWithQuadrangles", order_fe, refinement_level, dimensions, translations,
              true);
  const bool periodic = true;
  // The shared-mesh constructor does not inherit the periodic flag: pass it explicitly.
  SPA spatial_muv(spatial.get_mesh(), order_fe, periodic);
  SPA spatial_mug(spatial.get_mesh(), order_fe, periodic);
  // One spatial discretization per grain order parameter, all sharing the mesh.
  std::vector<std::unique_ptr<SPA>> grain_spas;
  for (int i = 0; i < NB_GRAINS; i++) {
    grain_spas.push_back(std::make_unique<SPA>(spatial.get_mesh(), order_fe, periodic));
  }
  // ##############################
  //     Boundary conditions     //
  // ##############################
  const auto boundaries = {Boundary("periodic", 0, "Periodic")};
  auto op_bcs = BoundaryConditions<FECollection, DIM>(&spatial, boundaries);
  auto muv_bcs = BoundaryConditions<FECollection, DIM>(&spatial_muv, boundaries);
  auto mug_bcs = BoundaryConditions<FECollection, DIM>(&spatial_mug, boundaries);

  // ###########################################
  //            Physical models               //
  // ###########################################
  const double kappa = 8.4375;
  const double mobility_value = 1.2544e-4 * p.control_mobility_factor;
  const double diffusivity = 0.23 * p.control_diffusivity_factor;
  const double source_gas = 2.725e-10 * p.control_source_factor;
  const double source_vac = 4. * source_gas;

  // Order parameters: same free energy as test1, generated for NB_OPS order parameters.
  Coefficient op_energy =
      p.control_semi_implicit
          ? Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit, FgFreeEnergySI())
          : Coefficient(Glossary::FreeEnergy, Scheme::Implicit, FgFreeEnergy());
  Coefficient op_grad_energy(Glossary::GradEnergy, Scheme::Implicit, FgGradEnergy());
  Coefficient op_capillary(Glossary::Capillary, kappa);
  Coefficient op_mobility(Glossary::Mobility, mobility_value);
  Coefficients op_coef(op_energy, op_capillary, op_mobility, op_grad_energy);

  // Vacancies and gas atoms: same as test1; the matrix fraction h_m = sum eta_g^2 / sum eta^2
  // now runs over NB_GRAINS grains.
  Coefficient muv_unit(Glossary::Concentration, 1.0);
  Coefficient muv_chi(Glossary::Cp, Scheme::Implicit, FgSusceptibility());
  Coefficient muv_cond(Glossary::Conductivity, Scheme::Implicit, FgSusceptibility(diffusivity));
  Coefficient muv_density(Glossary::DefectDensity, Scheme::Explicit, FgDensityVac());
  Coefficient muv_source(Glossary::Source, Scheme::Implicit, FgMatrixFraction(source_vac));
  Coefficient muv_total(Glossary::FreeEnergy, Scheme::Implicit, FgDensityVac());
  Coefficients muv_coef(muv_unit, muv_chi, muv_cond, muv_density, muv_source, muv_total);

  Coefficient mug_unit(Glossary::Concentration, 1.0);
  Coefficient mug_chi(Glossary::Cp, Scheme::Implicit, FgSusceptibility());
  Coefficient mug_cond(Glossary::Conductivity, Scheme::Implicit, FgSusceptibility(diffusivity));
  Coefficient mug_density(Glossary::DefectDensity, Scheme::Explicit, FgDensityGas());
  Coefficient mug_source(Glossary::Source, Scheme::Implicit, FgMatrixFraction(source_gas));
  Coefficient mug_total(Glossary::FreeEnergy, Scheme::Implicit, FgDensityGas());
  Coefficients mug_coef(mug_unit, mug_chi, mug_cond, mug_density, mug_source, mug_total);

  // post processing
  Coefficient switch_bbl(Glossary::PhaseField, Scheme::Implicit, SwitchingFunctionBubble());
  switch_bbl.set_name("h_b");
  Coefficient switch_mat(Glossary::PhaseField, Scheme::Implicit, FgMatrixFraction());
  switch_mat.set_name("h_m");
  Coefficient g_1(Glossary::PhaseField, Scheme::Implicit, g1());
  g_1.set_name("g1");
  Coefficient g_2(Glossary::PhaseField, Scheme::Implicit, g2());
  g_2.set_name("g2");
  Coefficient g_3(Glossary::PhaseField, Scheme::Implicit, g3());
  g_3.set_name("g3");
  Coefficient g_4(Glossary::PhaseField, Scheme::Implicit, g4());
  g_4.set_name("g4");
  Coefficient g_5(Glossary::PhaseField, Scheme::Implicit, g5());
  g_5.set_name("g5");

  // ####################
  //     variables     //
  // ####################
  const double bubble_radius = p.control_bubble_radius;
  MFEM_VERIFY(p.control_nb_bubbles > 0 && bubble_radius > 0.,
              "Bubble count and radius must be positive.");
  const auto edges = voronoi_edges();
  std::vector<double> lengths;
  for (const auto& [a, b] : edges) lengths.push_back(std::hypot(b[0] - a[0], b[1] - a[1]));
  std::mt19937 random(2019);
  std::discrete_distribution<std::size_t> choose_edge(lengths.begin(), lengths.end());
  std::uniform_real_distribution<double> position(0., 1.);
  const auto distance = [](double dx, double dy) {
    return std::hypot(std::remainder(dx, BOX_SIZE), std::remainder(dy, BOX_SIZE));
  };
  const auto nb_bubbles = static_cast<std::size_t>(p.control_nb_bubbles);
  std::vector<Point> bubbles;
  for (int attempt = 0; attempt < 10000 && bubbles.size() < nb_bubbles; ++attempt) {
    const auto& [a, b] = edges[choose_edge(random)];
    const double t = position(random);
    const Point candidate{std::lerp(a[0], b[0], t), std::lerp(a[1], b[1], t)};
    const auto overlaps = [&](const Point& other) {
      return distance(candidate[0] - other[0], candidate[1] - other[1]) < 2. * bubble_radius;
    };
    if (std::none_of(bubbles.begin(), bubbles.end(), overlaps)) bubbles.push_back(candidate);
  }
  MFEM_VERIFY(bubbles.size() == nb_bubbles, "Could not place the requested separated bubbles.");
  if (mfem::Mpi::WorldRank() == 0) {
    std::cout << "Voro++ polycrystal: " << NB_GRAINS << " grains, " << edges.size()
              << " grain boundaries, " << nb_bubbles << " initial bubbles of radius "
              << bubble_radius << " nm on a " << BOX_SIZE << " nm square periodic box"
              << std::endl;
  }

  auto bubble_field = [&](const mfem::Vector& x) {
    double eta_b = 0.;
    for (const auto& b : bubbles) {
      const double r = distance(x[0] - b[0], x[1] - b[1]);
      eta_b = std::max(eta_b, 0.5 - 0.5 * std::tanh(2. * (r - bubble_radius) / INTERFACE_WIDTH));
    }
    return eta_b;
  };

  // Bubble phase: tanh bubbles on the grain boundaries, everywhere in the domain.
  auto ic_bubble = std::function<double(const mfem::Vector&, double)>(
      [bubble_field](const mfem::Vector& x, [[maybe_unused]] double time) {
        return bubble_field(x);
      });
  VARS op_vars;
  std::vector<SPA*> op_spatials;
  for (int i = 1; i <= NB_GRAINS; i++) {
    SPA* s = grain_spas[i - 1].get();
    auto bcs = BoundaryConditions<FECollection, DIM>(s, boundaries);
    const std::string name = "eta_g" + std::to_string(i);
    const auto ic_grain = AnalyticalFunctions<DIM>([&, grain = i - 1](const mfem::Vector& x, double) {
      return (1. - bubble_field(x)) *
             (0.5 + 0.5 * std::tanh(2. * grain_distance(x, grain) / INTERFACE_WIDTH));
    });
    op_vars.add(VAR(s, bcs, name, Glossary::PhaseField, 2, ic_grain));
    op_vars.get_variable(name).set_additional_information("eta");
    op_spatials.push_back(s);
  }
  auto op_vb = VAR(&spatial, op_bcs, "eta_b", Glossary::PhaseField, 2,
                   AnalyticalFunctions<DIM>(ic_bubble));
  op_vb.set_additional_information("eta");
  op_vars.add(op_vb);
  op_spatials.push_back(&spatial);

  // mu = 0 puts each phase at its own equilibrium composition, as in test1.
  auto ic_mu = std::function<double(const mfem::Vector&, double)>(
      [](const mfem::Vector& x, [[maybe_unused]] double time) { return 0.; });
  auto muv_v = VAR(&spatial_muv, muv_bcs, "mu_v", Glossary::ChemicalPotential, 2,
                   AnalyticalFunctions<DIM>(ic_mu));
  muv_v.set_additional_information("mu");
  auto muv_vars = VARS(muv_v);

  auto mug_v = VAR(&spatial_mug, mug_bcs, "mu_g", Glossary::ChemicalPotential, 2,
                   AnalyticalFunctions<DIM>(ic_mu));
  mug_v.set_additional_information("mu");
  auto mug_vars = VARS(mug_v);

  // Pre-refine around the Allen–Cahn fields before initializing the coupled problems.
  mfem::ConstantCoefficient unit_diffusion(1.);
  mfem::DiffusionIntegrator amr_diffusion(unit_diffusion);
  SlothErrorEstimators estimator(ErrorEstimatorType::KELLY, &amr_diffusion);
  MultiVariableMaxAMR<VARS> amr(*spatial.get_mesh(), spatial.is_nc_simplices());
  if (p.control_amr) {
    const auto set_amr_criteria = [&](int initial_cycles) {
      amr.SetCriteria(&estimator, Parameters(Parameter("max_elem_error", p.error_el_amr),
                                             Parameter("amr_max_level", p.max_level_amr),
                                             Parameter("max_preref_cycles", initial_cycles),
                                             Parameter("nc_limit", 0)));
    };
    set_amr_criteria(3);
    amr.InitialRefine(op_vars, {&muv_vars, &mug_vars});
    // Fill both history slots from the reprojected initial fields. Otherwise
    // PhaseChangeSource would see the change in projection as interface motion.
    for (auto* vars : {&op_vars, &muv_vars, &mug_vars}) {
      for (std::size_t i = 0; i < vars->get_variables_number(); ++i) {
        auto& var = (*vars)[i];
        const auto initial = var.get_unknown();
        var.update(initial);
        var.update(initial);
      }
    }
    set_amr_criteria(0);  // The coupling will only refine during time stepping.
  }

  // ###########################################
  //      Post-processing                     //
  // ###########################################
  const int level_of_detail = 1;
  const int frequency = p.control_save_frequency;

  // Integrated over the whole range of the order parameter (see test1 for why), and wide bounds
  // for the chemical potentials: the last column of the mu problems is the species inventory.
  std::map<std::string, std::tuple<double, double>> var_integral = {
      {"eta_b", {-1.1, 1.1}}, {"mu_v", {-1.e30, 1.e30}}, {"mu_g", {-1.e30, 1.e30}}};

  auto v_p_pst = Parameters(
      Parameter("main_folder_path", main_folder_path), Parameter("calculation_path", "KimVoroAMR"),
      Parameter("frequency", frequency), Parameter("level_of_detail", level_of_detail),
      Parameter("enable_compute_energies", true), Parameter("integral_to_compute", var_integral),
      Parameter("enable_save_specialized_at_iter", true));
  auto v_pst = PST(&spatial, v_p_pst);

  // ####################
  //     operators     //
  // ####################
  auto newton_params =
      Parameters(Parameter("description", "Newton solver "),
                 Parameter("print_level", p.control_verbose ? 1 : -1),
                 Parameter("iter_max", p.control_newton_iter),
                 Parameter("rel_tol", p.control_newton_rtol), Parameter("abs_tol", 1.e-14));

  auto lin_params = Parameters(Parameter("print_level", p.control_verbose ? 3 : -1),
                               Parameter("iter_max", 10000));
  OPE op_oper(op_spatials, {"AllenCahn"}, TimeScheme::EulerImplicit, "TimeDerivative");
  op_oper.overload_nl_solver(NLSolverType::NEWTON, newton_params);
  op_oper.overload_solver(HypreSolverType::HYPRE_GMRES, lin_params);
  op_oper.overload_preconditioner(HyprePreconditionerType::HYPRE_ILU);

  std::vector<SPA*> mu_spatials{&spatial_muv};
  OPE muv_oper(mu_spatials, {"Fourier", "PhaseChangeSource", "MassSource"},
               TimeScheme::EulerImplicit, "HeatTimeDerivative");
  muv_oper.overload_nl_solver(NLSolverType::NEWTON, newton_params);
  muv_oper.overload_solver(HypreSolverType::HYPRE_GMRES, lin_params);
  muv_oper.overload_preconditioner(HyprePreconditionerType::HYPRE_ILU);

  std::vector<SPA*> mug_spatials{&spatial_mug};
  OPE mug_oper(mug_spatials, {"Fourier", "PhaseChangeSource", "MassSource"},
               TimeScheme::EulerImplicit, "HeatTimeDerivative");
  mug_oper.overload_nl_solver(NLSolverType::NEWTON, newton_params);
  mug_oper.overload_solver(HypreSolverType::HYPRE_GMRES, lin_params);
  mug_oper.overload_preconditioner(HyprePreconditionerType::HYPRE_ILU);

  // ####################
  //     problems      //
  // ####################
  // One coefficient block per order parameter (NB_GRAINS grains + the bubble).
  PB op_pb("OrderParameters", op_oper, op_vars, std::vector<Coefficients>(NB_OPS, op_coef), v_pst,
           muv_vars, mug_vars);
  PB muv_pb("MuVac", muv_oper, muv_vars, {muv_coef}, v_pst, op_vars);
  PB mug_pb("MuGas", mug_oper, mug_vars, {mug_coef}, v_pst, op_vars);

  mug_pb.set_vtk_coefficients({switch_mat, switch_bbl, g_1, g_2, g_3, g_4, g_5});

  if (p.control_amr) op_pb.set_amr(&amr);

  auto cc = Coupling("Polycrystal intergranular fission gas bubbles", op_pb, muv_pb, mug_pb);

  // ###########################################
  //            Time-integration              //
  // ###########################################
  const double dt_ratio = p.control_dt_ratio;
  const double dt_min = p.control_dt_min;
  const double dt_max = p.control_dt_max;
  const double dt_switch = p.control_dt_switch;
  auto user_time_step =
      std::function<double(double)>([dt_ratio, dt_min, dt_max, dt_switch](double time) {
        if (dt_switch > 0. && time >= dt_switch) {
          return dt_min;
        }
        return std::clamp(dt_ratio * time, dt_min, dt_max);
      });

  auto time_params =
      Parameters(Parameter("initial_time", p.control_initial_time),
                 Parameter("final_time", p.control_final_time), Parameter("vtk_unified", true));
  auto time = TimeDiscretization(user_time_step, time_params, cc);

  time.solve();

  //---------------------------------------
  Profiling::getInstance().print();
  //---------------------------------------
  MPI_Finalize();
  //---------------------------------------
  return 0;
}
