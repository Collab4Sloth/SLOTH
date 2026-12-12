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
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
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

constexpr int NB_GRAINS = 5;
constexpr int NB_OPS = NB_GRAINS + 1;  // grains + bubble
constexpr double BOX_SIZE = 20000.;
constexpr double INTERFACE_WIDTH = 480.;
using Point = std::array<double, 2>;
// Grain centroids of the reference case
constexpr std::array<Point, NB_GRAINS> fixed_grain_seeds{{
    {0.22 * BOX_SIZE, 0.20 * BOX_SIZE},
    {0.71 * BOX_SIZE, 0.16 * BOX_SIZE},
    {0.40 * BOX_SIZE, 0.50 * BOX_SIZE},
    {0.77 * BOX_SIZE, 0.72 * BOX_SIZE},
    {0.17 * BOX_SIZE, 0.82 * BOX_SIZE},
}};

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
  // Microstructure (kernel generator, PreProcessing/Microstructure.hpp): periodic Voronoi
  // tessellation of the grain centroids, grain boundaries from Voro++, bubbles of one radius drawn
  // uniformly on the grain boundaries without overlap (fixed seed: same on every rank).
  const double bubble_radius = p.control_bubble_radius;
  MFEM_VERIFY(p.control_nb_bubbles > 0 && bubble_radius > 0.,
              "Bubble count and radius must be positive.");
  Box<DIM> box;
  box.length = {BOX_SIZE, BOX_SIZE};
  box.periodic = {true, true};
  std::vector<Seed<DIM>> seeds;
  for (int i = 0; i < NB_GRAINS; ++i) seeds.push_back({fixed_grain_seeds[i], 0., i});
  const auto tessellation =
      p.control_seed >= 0
          ? Tessellation<DIM>::random(box, NB_GRAINS, static_cast<std::uint32_t>(p.control_seed))
          : Tessellation<DIM>(box, seeds);
  const auto topology = compute_topology(tessellation);
  BubblePlacement<DIM> on_boundaries;
  on_boundaries.sites = topology.face_sites();
  on_boundaries.count = p.control_nb_bubbles;
  on_boundaries.radius = RadiusLaw::constant(bubble_radius);
  PlacementOptions<DIM> placement_options;
  placement_options.rng_seed = 2019;
  const Microstructure<DIM> microstructure(
      tessellation, Bubbles<DIM>::place(box, {on_boundaries}, placement_options),
      INTERFACE_WIDTH);
  if (mfem::Mpi::WorldRank() == 0) {
    // Geometry for ../../../../scripts/plot_microstructure.py and ParaView (grain boundaries)
    tessellation.write("microstructure_seeds.txt");
    microstructure.bubbles().write("microstructure_bubbles.txt");
    topology.write_vtk("microstructure_boundaries.vtk");
    std::cout << "Voro++ polycrystal: " << NB_GRAINS << " grains, " << topology.faces.size()
              << " grain boundaries, " << p.control_nb_bubbles << " initial bubbles of radius "
              << bubble_radius << " nm on a " << BOX_SIZE << " nm square periodic box" << std::endl;
  }

  // Bubble phase: tanh bubbles on the grain boundaries; grain i: tanh profile of the signed
  // distance to the boundary of the grain, times (1 - eta_b).
  VARS op_vars;
  std::vector<SPA*> op_spatials;
  for (int i = 1; i <= NB_GRAINS; i++) {
    SPA* s = grain_spas[i - 1].get();
    auto bcs = BoundaryConditions<FECollection, DIM>(s, boundaries);
    const std::string name = "eta_g" + std::to_string(i);
    op_vars.add(VAR(s, bcs, name, Glossary::PhaseField, 2, microstructure.grain_function(i - 1)));
    op_vars.get_variable(name).set_additional_information("eta");
    op_spatials.push_back(s);
  }
  auto op_vb =
      VAR(&spatial, op_bcs, "eta_b", Glossary::PhaseField, 2, microstructure.bubble_function());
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
