/**
 * @file main.cpp
 * @author Tommaso Barani
 * @brief Periodic 2D Voro++ polycrystal with grain-boundary bubbles, based on Kim et al.,
 * Materials Theory 6:7 (2022), Figs. 3–4. Kelly AMR on the order parameters (-amr, default) or
 * fixed mesh (-noamr); fixed grain centroids (default) or drawn from -seed.
 *
 * Staged scheme (order parameters, then mu_v, then mu_g; default, CTest references) or monolithic
 * scheme (-mono: all the unknowns in one Newton, fully implicit free energy, see
 * ../common/FissionGasMonolithic.hpp).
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

#include "../common/FissionGasModel.hpp"
#include "../common/FissionGasMonolithic.hpp"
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
// Grain centroids of the reference case
constexpr std::array<Point, NB_GRAINS> fixed_grain_seeds{{
    {0.22 * BOX_SIZE, 0.20 * BOX_SIZE},
    {0.71 * BOX_SIZE, 0.16 * BOX_SIZE},
    {0.40 * BOX_SIZE, 0.50 * BOX_SIZE},
    {0.77 * BOX_SIZE, 0.72 * BOX_SIZE},
    {0.17 * BOX_SIZE, 0.82 * BOX_SIZE},
}};
// Grain centroids of the run: fixed_grain_seeds, or drawn from -seed in main() (same on every rank)
std::array<Point, NB_GRAINS> grain_seeds = fixed_grain_seeds;

// Run options common to the fission-gas cases (../common/FissionGasRun.hpp) and options of
// this case.
struct TestParameters : FissionGasRunParameters {
  TestParameters() : FissionGasRunParameters(/*final_time=*/1.2e9, /*dt_max=*/1.e5) {}

  // Number of initial bubbles on the grain boundaries, and their radius.
  int control_nb_bubbles = 14;
  double control_bubble_radius = 730.;
  // Seed of random grain centroids; negative: fixed_grain_seeds.
  int control_seed = -1;
  double control_element_size = 640.;
  // Staged scheme (CTest references) or monolithic scheme
  bool control_monolithic = false;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  add_run_options(args, p);
  args.AddOption(&p.control_nb_bubbles, "-nb", "--nb_bubbles",
                 "Number of initial bubbles placed on the grain boundaries.");
  args.AddOption(&p.control_bubble_radius, "-r", "--bubble_radius",
                 "Initial radius of the bubbles.");
  args.AddOption(&p.control_element_size, "-dx", "--element_size",
                 "Approximate element size (nm).");
  args.AddOption(&p.control_seed, "-seed", "--seed",
                 "Seed of random grain centroids (negative: fixed centroids of the reference).");
  args.AddOption(&p.control_monolithic, "-mono", "--monolithic", "-staged", "--staged",
                 "Monolithic (eta, mu_v, mu_g) scheme, or staged scheme.");
  parse_run_options(args);
  MFEM_VERIFY(!(p.control_monolithic && p.control_semi_implicit),
              "The monolithic scheme uses the fully implicit free energy (-fi).");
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
  if (p.control_seed >= 0) {
    std::mt19937 rng(static_cast<unsigned>(p.control_seed));
    std::uniform_real_distribution<double> uniform(0., BOX_SIZE);
    for (auto& seed : grain_seeds) seed = {uniform(rng), uniform(rng)};
  }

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
  const std::vector<mfem::Vector> translations{mfem::Vector({BOX_SIZE, 0.}),
                                               mfem::Vector({0., BOX_SIZE})};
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

  // Order parameters (same coefficients for every grain and for the bubble) and chemical
  // potentials of the vacancies and of the gas atoms (../common/FissionGasModel.hpp).
  const Coefficients op_coef =
      order_parameter_coefficients(p.control_semi_implicit, kappa, mobility_value);
  const Coefficients muv_coef = species_coefficients<FgDensityVac>(diffusivity, source_vac);
  const Coefficients mug_coef = species_coefficients<FgDensityGas>(diffusivity, source_gas);

  // Outputs: fraction g_i of each grain (h_m and h_b: phase_fraction_outputs).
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
              << bubble_radius << " nm on a " << BOX_SIZE << " nm square periodic box" << std::endl;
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
    const auto ic_grain =
        AnalyticalFunctions<DIM>([&, grain = i - 1](const mfem::Vector& x, double) {
          return (1. - bubble_field(x)) *
                 (0.5 + 0.5 * std::tanh(2. * grain_distance(x, grain) / INTERFACE_WIDTH));
        });
    op_vars.add(VAR(s, bcs, name, Glossary::PhaseField, 2, ic_grain));
    op_vars.get_variable(name).set_additional_information("eta");
    op_spatials.push_back(s);
  }
  auto op_vb =
      VAR(&spatial, op_bcs, "eta_b", Glossary::PhaseField, 2, AnalyticalFunctions<DIM>(ic_bubble));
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

  // Kelly AMR driven by the Allen–Cahn fields; the chemical potentials share the mesh. The
  // coupling applies the pre-refinement (max_preref_cycles) to the initial condition, and the
  // reprojection resets the whole time history.
  mfem::ConstantCoefficient amr_coef{1.0};
  mfem::DiffusionIntegrator amr_integ{amr_coef};
  SlothErrorEstimators estimator(ErrorEstimatorType::KELLY, &amr_integ);
  // Pilot variables: the order parameters (all the variables of the staged Allen-Cahn problem;
  // the chemical potentials of the monolithic problem are only transferred).
  std::vector<std::string> amr_pilots;
  for (int i = 1; i <= NB_GRAINS; i++) amr_pilots.push_back("eta_g" + std::to_string(i));
  amr_pilots.push_back("eta_b");
  MultiVariableMaxAMR<VARS> amr(*spatial.get_mesh(), spatial.is_nc_simplices(), amr_pilots);
  amr.SetCriteria(&estimator,
                  Parameters(Parameter("max_elem_error", p.error_el_amr),
                             Parameter("amr_max_level", p.max_level_amr),
                             Parameter("max_preref_cycles", 3), Parameter("nc_limit", 0)));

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
      Parameter("main_folder_path", main_folder_path),
      Parameter("calculation_path", std::string(p.control_amr ? "KimVoroAMR" : "KimVoro")),
      Parameter("frequency", frequency), Parameter("level_of_detail", level_of_detail),
      Parameter("enable_compute_energies", true), Parameter("integral_to_compute", var_integral),
      Parameter("enable_save_specialized_at_iter", true));
  auto v_pst = PST(&spatial, v_p_pst);

  auto user_time_step = time_step_law(p);
  auto time_params =
      Parameters(Parameter("initial_time", p.control_initial_time),
                 Parameter("final_time", p.control_final_time), Parameter("vtk_unified", true));

  if (p.control_monolithic) {
    // ###########################################
    //      Monolithic scheme                   //
    // ###########################################
    // Blocks: eta_g1 .. eta_g5, eta_b, mu_v, mu_g (order of the variables of the generated
    // classes). The chemical potentials share the mesh of the order parameters.
    const std::string calculation_path = p.control_amr ? "KimVoroAMR" : "KimVoro";
    const std::string saves_folder = monolithic_saves_folder(p.control_mono_bdf2);
    auto mono_pst =
        PST(&spatial, Parameters(Parameter("main_folder_path", saves_folder),
                                 Parameter("calculation_path", calculation_path),
                                 Parameter("frequency", frequency),
                                 Parameter("level_of_detail", level_of_detail),
                                 Parameter("enable_compute_energies", true),
                                 Parameter("integral_to_compute", var_integral),
                                 Parameter("enable_save_specialized_at_iter", true),
                                 Parameter("csv_precision", 17)));

    VARS mono_vars;
    for (std::size_t i = 0; i < op_vars.get_variables_number(); i++) mono_vars.add(op_vars[i]);
    mono_vars.add(muv_v);
    mono_vars.add(mug_v);
    std::vector<SPA*> mono_spatials(op_spatials);
    mono_spatials.push_back(&spatial_muv);
    mono_spatials.push_back(&spatial_mug);

    std::vector<Coefficients> mono_coefs;
    for (int i = 0; i < NB_OPS; i++) {
      mono_coefs.push_back(monolithic_order_parameter_coefficients(kappa, mobility_value, i == 0));
    }
    mono_coefs.push_back(
        monolithic_species_coefficients(diffusivity, source_vac, p.control_mono_bdf2));
    mono_coefs.push_back(
        monolithic_species_coefficients(diffusivity, source_gas, p.control_mono_bdf2));

    OPE mono_oper(mono_spatials, {"AllenCahn", "SourceTerm"},
                  Parameters(Parameter("species_number", 2)),
                  monolithic_time_scheme(p.control_mono_bdf2),
                  "GrandPotentialTimeDerivative");
    set_monolithic_solvers(mono_oper, p);
    PB mono_pb("Monolithic", mono_oper, mono_vars, mono_coefs, mono_pst);

    auto outputs = monolithic_phase_fraction_outputs();
    Coefficient g_1m(Glossary::PhaseField, Scheme::Implicit, g1Mono());
    g_1m.set_name("g1");
    Coefficient g_2m(Glossary::PhaseField, Scheme::Implicit, g2Mono());
    g_2m.set_name("g2");
    Coefficient g_3m(Glossary::PhaseField, Scheme::Implicit, g3Mono());
    g_3m.set_name("g3");
    Coefficient g_4m(Glossary::PhaseField, Scheme::Implicit, g4Mono());
    g_4m.set_name("g4");
    Coefficient g_5m(Glossary::PhaseField, Scheme::Implicit, g5Mono());
    g_5m.set_name("g5");
    outputs.insert(outputs.end(), {g_1m, g_2m, g_3m, g_4m, g_5m});
    mono_pb.set_vtk_coefficients(outputs);
    mono_pb.set_integral_coefficients(monolithic_inventories());

    if (p.control_amr) mono_pb.set_amr(&amr);

    auto cc = Coupling("Polycrystal intergranular fission gas bubbles", mono_pb);
    auto time = TimeDiscretization(user_time_step, time_params, cc);
    time.solve();

    Profiling::getInstance().print();
    MPI_Finalize();
    return 0;
  }

  // ####################
  //     operators     //
  // ####################
  OPE op_oper(op_spatials, {"AllenCahn"}, TimeScheme::EulerImplicit, "TimeDerivative");
  set_solvers(op_oper, p);

  // Chemical potentials: diffusion, phase change and production (see species_coefficients).
  std::vector<SPA*> mu_spatials{&spatial_muv};
  OPE muv_oper(mu_spatials, {"Fick", "PhaseChangeSource", "SourceTerm"}, TimeScheme::EulerImplicit,
               "MassTimeDerivative");
  set_solvers(muv_oper, p);

  std::vector<SPA*> mug_spatials{&spatial_mug};
  OPE mug_oper(mug_spatials, {"Fick", "PhaseChangeSource", "SourceTerm"}, TimeScheme::EulerImplicit,
               "MassTimeDerivative");
  set_solvers(mug_oper, p);

  // ####################
  //     problems      //
  // ####################
  // One coefficient block per order parameter (NB_GRAINS grains + the bubble).
  PB op_pb("OrderParameters", op_oper, op_vars, std::vector<Coefficients>(NB_OPS, op_coef), v_pst,
           muv_vars, mug_vars);
  PB muv_pb("MuVac", muv_oper, muv_vars, {muv_coef}, v_pst, op_vars);
  PB mug_pb("MuGas", mug_oper, mug_vars, {mug_coef}, v_pst, op_vars);

  auto outputs = phase_fraction_outputs();
  outputs.insert(outputs.end(), {g_1, g_2, g_3, g_4, g_5});
  mug_pb.set_vtk_coefficients(outputs);

  if (p.control_amr) op_pb.set_amr(&amr);

  auto cc = Coupling("Polycrystal intergranular fission gas bubbles", op_pb, muv_pb, mug_pb);

  // ###########################################
  //            Time-integration              //
  // ###########################################
  auto time = TimeDiscretization(user_time_step, time_params, cc);

  time.solve();

  //---------------------------------------
  Profiling::getInstance().print();
  //---------------------------------------
  MPI_Finalize();
  //---------------------------------------
  return 0;
}
