/**
 * @file main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @brief Fission gas bubbles in a random 3D periodic Voronoi polycrystal, with the model and the
 * parameters of Aagesen et al., Comput. Mater. Sci. 161 (2019) 35-45 (see test3).
 * @version 0.2
 * @date 2026-12-13
 *
 * Unlike the extruded honeycomb of test3, the grains are general polyhedra: grain faces of all
 * orientations, a connected network of triple lines and quadruple points (corners) where four
 * grains meet. The microstructure comes from the kernel generator (PreProcessing): random seeds
 * (Tessellation::random, portable random numbers), grain faces, triple lines and corners computed
 * by Voro++ (compute_topology, SLOTH_USE_VORO), bubbles placed without overlap on the corners,
 * then on the triple lines, then on the grain faces (Bubbles::place), initial fields as a
 * partition of unity (Microstructure). The numbers of bubbles on the triple lines and on the
 * faces follow densities per unit length and area (NTJ = 4/um, about one bubble per triple
 * line, and NGB = 20/um2 as in test3, by default).
 *
 * The mesh is a periodic cube of hexahedra built by SLOTH; the grains are not meshed. Staged
 * (default) or monolithic (-mono) scheme, as in test3.
 *
 * Lengths are in nm, time is in 0.1 s, and energy density is in 64e9 J/m3.
 *
 * Copyright CEA (c) 2026
 *
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "../common/FissionGasModel.hpp"
#include "../common/FissionGasMonolithic.hpp"
#include "./FissionGasCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

// Number of grains = number of grain order parameters. Must match the -ng argument of
// generate_coefficients.py (CMakeLists.txt).
constexpr int NB_GRAINS = 8;
constexpr int NB_OPS = NB_GRAINS + 1;  // grains + bubble

// Run options common to the fission-gas cases (../common/FissionGasRun.hpp) and options of
// this case.
struct TestParameters : FissionGasRunParameters {
  TestParameters() : FissionGasRunParameters(/*final_time=*/1.e6, /*dt_max=*/4.e3) {}

  // Periodic cube and random grain seeds (portable generator), at least min_distance apart:
  // grains of about 600 nm, as the hexagons of test3.
  double control_box_size = 1200.;
  int control_seed = 2026;
  double control_min_distance = 300.;
  // External CSV file of the grain seeds instead of the random seeds (empty: random seeds)
  const char* control_seeds_csv = "";
  // Initial bubbles: densities on the grain faces (per um2, as in test3) and on the triple lines
  // (per um), and number of bubbles on the corners; radius (lognormal if radius_sd > 0). The
  // density of test3 on the triple lines (7.14/um, two bubbles at fixed places on each line)
  // cannot be reached by random placement on the short lines of a 3D network (about 250 nm): 4/um
  // gives about one bubble per triple line, and about 5.8 % of initial porosity.
  double control_gb_density = 20.;
  double control_tj_density = 4.;
  int control_nb_corner_bubbles = 4;
  double control_bubble_radius = 44.;
  double control_radius_sd = 0.;
  // Approximate size of the hexahedra of the periodic box (nm).
  double control_element_size = 30.;
  // Staged scheme (default) or monolithic scheme
  bool control_monolithic = false;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  add_run_options(args, p);
  args.AddOption(&p.control_box_size, "-L", "--box_size", "Size of the periodic cube (nm).");
  args.AddOption(&p.control_seed, "-seed", "--seed", "Seed of the random grain seeds.");
  args.AddOption(&p.control_min_distance, "-dmin", "--min_distance",
                 "Minimal distance between two grain seeds (nm).");
  args.AddOption(&p.control_seeds_csv, "-csv", "--seeds_csv",
                 "External CSV file of the grain seeds (box lengths, then x , y , z , r , phase "
                 "per line; Laguerre weight r^2), instead of the random seeds.");
  args.AddOption(&p.control_gb_density, "-ngb", "--gb_density",
                 "Number of initial bubbles per um2 of grain face.");
  args.AddOption(&p.control_tj_density, "-ntj", "--tj_density",
                 "Number of initial bubbles per um of triple line.");
  args.AddOption(&p.control_nb_corner_bubbles, "-nc", "--nb_corner_bubbles",
                 "Number of initial bubbles on the corners (quadruple points).");
  args.AddOption(&p.control_bubble_radius, "-r", "--bubble_radius",
                 "Initial radius (mean radius if -rsd > 0) of the bubbles (nm).");
  args.AddOption(&p.control_radius_sd, "-rsd", "--radius_sd",
                 "Standard deviation of the lognormal radii (0: constant radius).");
  args.AddOption(&p.control_element_size, "-dx", "--element_size",
                 "Approximate size of the hexahedra (nm).");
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

  const double L = p.control_box_size;
  MFEM_VERIFY(std::isfinite(L) && L > 0., "The box size must be finite and positive.");
  const std::array<double, 3> periods{L, L, L};
  const auto [Lx, Ly, Lz] = periods;
  MFEM_VERIFY(p.control_gb_density >= 0. && p.control_tj_density >= 0. &&
                  p.control_nb_corner_bubbles >= 0 && std::isfinite(p.control_bubble_radius) &&
                  p.control_bubble_radius > 0. && p.control_radius_sd >= 0.,
              "Use nonnegative bubble densities and counts and a finite positive radius.");

  setVerbosity(p.control_verbose ? Verbosity::Debug : Verbosity::Quiet);

  using namespace Sloth3D;

  const std::string& main_folder_path = "Saves";

  // ###########################################
  //         Spatial Discretization           //
  // ###########################################
  // Periodic box of hexahedra, enable_nc_mesh = true so that AMR can refine non-conformingly.
  const int order_fe = 1;
  const int refinement_level = p.control_refinement_level;
  MFEM_VERIFY(p.control_element_size > 0., "The element size must be positive.");
  std::array<int, 3> n_elements;
  for (std::size_t axis = 0; axis < 3; ++axis) {
    n_elements[axis] =
        std::max(3, static_cast<int>(std::round(periods[axis] / p.control_element_size)));
  }
  const std::vector<mfem::Vector> translations{
      mfem::Vector({Lx, 0., 0.}), mfem::Vector({0., Ly, 0.}), mfem::Vector({0., 0., Lz})};
  const bool periodic = true;
  SPA spatial("InlineSquareWithHexaedres", order_fe, refinement_level,
              std::make_tuple(n_elements[0], n_elements[1], n_elements[2], Lx, Ly, Lz),
              translations, true);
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
  const std::vector<Boundary> boundaries{Boundary("periodic", 0, "Periodic")};
  auto op_bcs = BCS(&spatial, boundaries);
  auto muv_bcs = BCS(&spatial_muv, boundaries);
  auto mug_bcs = BCS(&spatial_mug, boundaries);

  // ###########################################
  //            Physical models               //
  // ###########################################
  // Aagesen et al. (2019), Table 1, with the common curvature of generate_coefficients.py.
  const double kappa = 0.52734375;                                  // (3/4) sigma_mm l_int
  const double mobility_value = 0.1 * p.control_mobility_factor;    // L = 1.56e-11 m3/(J s)
  const double diffusivity = 1.e-2 * p.control_diffusivity_factor;  // D_g = D_v = 0.1 nm2/s
  const double source_gas = 2.35e-10 * p.control_source_factor;     // s_g^0
  const double source_vac = 2.35e-9 * p.control_source_factor;      // s_v^0 = 10 s_g^0

  // Order parameters (same coefficients for every grain and for the bubble) and chemical
  // potentials of the vacancies and of the gas atoms (../common/FissionGasModel.hpp).
  const Coefficients op_coef =
      order_parameter_coefficients(p.control_semi_implicit, kappa, mobility_value);
  const Coefficients muv_coef = species_coefficients<FgDensityVac>(diffusivity, source_vac);
  const Coefficients mug_coef = species_coefficients<FgDensityGas>(diffusivity, source_gas);

  // ####################
  //     variables     //
  // ####################
  // Diffuse interface width: l_int = sqrt(8 kappa / m) = 30 nm.
  const double width = 30.;
  const double radius = p.control_bubble_radius;

  // Microstructure (kernel generator, PreProcessing/Microstructure.hpp): random periodic Voronoi
  // tessellation, grain faces, triple lines and corners from Voro++, bubbles placed without
  // overlap (periodic images included) on the corners, then on the triple lines, then on the
  // grain faces, with a portable fixed seed (same on every rank, between runs and platforms).
  // The fields are periodic, defined everywhere, hence independent of the partition.
  Box<DIM> box;
  box.length = periods;
  box.periodic = {true, true, true};
  const std::string seeds_csv(p.control_seeds_csv);
  const auto tessellation =
      seeds_csv.empty()
          ? Tessellation<DIM>::random(box, NB_GRAINS, static_cast<std::uint32_t>(p.control_seed),
                                      p.control_min_distance)
          : Tessellation<DIM>::from_external_csv(seeds_csv, box);
  MFEM_VERIFY(tessellation.nb_grains() == NB_GRAINS,
              "The seeds of " << seeds_csv << " give " << tessellation.nb_grains() << " grains, "
                              << NB_GRAINS << " expected (coefficients).");
  const auto topology = compute_topology(tessellation);
  double gb_area = 0.;
  for (const auto& face : topology.faces) gb_area += topology.face_measure(face);
  double tj_length = 0.;
  for (const auto& line : topology.triple_lines) {
    double l2 = 0.;
    for (int k = 0; k < DIM; ++k) l2 += (line.b[k] - line.a[k]) * (line.b[k] - line.a[k]);
    tj_length += std::sqrt(l2);
  }
  const RadiusLaw radius_law = p.control_radius_sd > 0.
                                   ? RadiusLaw::lognormal(radius, p.control_radius_sd)
                                   : RadiusLaw::constant(radius);
  BubblePlacement<DIM> on_corners;
  on_corners.sites = topology.corner_sites();
  on_corners.count =
      std::min(p.control_nb_corner_bubbles, static_cast<int>(on_corners.sites.points.size()));
  on_corners.radius = radius_law;
  BubblePlacement<DIM> on_triple_lines;
  on_triple_lines.sites = topology.triple_line_sites();
  on_triple_lines.count = static_cast<int>(std::lround(1.e-3 * p.control_tj_density * tj_length));
  on_triple_lines.radius = radius_law;
  BubblePlacement<DIM> on_faces;
  on_faces.sites = topology.face_sites();
  on_faces.count = static_cast<int>(std::lround(1.e-6 * p.control_gb_density * gb_area));
  on_faces.radius = radius_law;
  PlacementOptions<DIM> placement_options;
  placement_options.rng_seed = 2019;
  const Microstructure<DIM> microstructure(
      tessellation,
      Bubbles<DIM>::place(box, {on_corners, on_triple_lines, on_faces}, placement_options), width);
  if (mfem::Mpi::WorldRank() == 0) {
    // Geometry for ../../../../scripts/plot_microstructure.py and ParaView (grain boundaries)
    tessellation.write("microstructure_seeds.txt");
    microstructure.bubbles().write("microstructure_bubbles.txt");
    topology.write_vtk("microstructure_boundaries.vtk");
    std::cout << (seeds_csv.empty() ? "Random Voronoi polycrystal" : "Polycrystal of " + seeds_csv)
              << ", " << n_elements[0] << "^3 hexahedra on a " << L
              << " nm periodic cube: " << NB_GRAINS << " grains, " << topology.faces.size()
              << " grain faces (AGB = " << gb_area << " nm2), " << topology.triple_lines.size()
              << " triple lines (" << tj_length << " nm), " << topology.corners.size()
              << " corners; " << on_faces.count << " face, " << on_triple_lines.count
              << " triple-line and " << on_corners.count << " corner bubbles, radius " << radius
              << " nm" << (p.control_radius_sd > 0. ? " (mean, lognormal)" : "") << std::endl;
  }

  VARS op_vars;
  SPAS op_spatials;
  for (int i = 1; i <= NB_GRAINS; i++) {
    SPA* s = grain_spas[i - 1].get();
    auto bcs = BCS(s, boundaries);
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

  // mu = 0 puts each phase at its own equilibrium composition.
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
      Parameter("main_folder_path", main_folder_path), Parameter("calculation_path", "Voronoi3D"),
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
    // Blocks: eta_g1 .. eta_gN, eta_b, mu_v, mu_g (order of the variables of the generated
    // classes, see ../common/FissionGasMonolithic.hpp). The chemical potentials share the mesh
    // of the order parameters.
    auto mono_pst = PST(
        &spatial,
        Parameters(Parameter("main_folder_path", monolithic_saves_folder(p.control_mono_bdf2)),
                   Parameter("calculation_path", std::string("Voronoi3D")),
                   Parameter("frequency", frequency), Parameter("level_of_detail", level_of_detail),
                   Parameter("enable_compute_energies", true),
                   Parameter("integral_to_compute", var_integral),
                   Parameter("enable_save_specialized_at_iter", true),
                   Parameter("csv_precision", 17)));

    VARS mono_vars;
    for (std::size_t i = 0; i < op_vars.get_variables_number(); i++) mono_vars.add(op_vars[i]);
    mono_vars.add(muv_v);
    mono_vars.add(mug_v);
    SPAS mono_spatials(op_spatials);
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

    TransientOPE mono_oper(
        mono_spatials, {"AllenCahn", "SourceTerm"}, Parameters(Parameter("species_number", 2)),
        monolithic_time_scheme(p.control_mono_bdf2), "GrandPotentialTimeDerivative");
    set_monolithic_solvers(mono_oper, p);
    TransientPB mono_pb("Monolithic", mono_oper, mono_vars, mono_coefs, mono_pst);
    mono_pb.set_vtk_coefficients(monolithic_phase_fraction_outputs());
    mono_pb.set_integral_coefficients(monolithic_inventories());

    if (p.control_amr) mono_pb.set_amr(&amr);

    auto cc = Coupling("Fission gas bubbles in a random 3D Voronoi polycrystal", mono_pb);
    auto time = TimeDiscretization(user_time_step, time_params, cc);
    time.solve();

    Profiling::getInstance().print();
    MPI_Finalize();
    return 0;
  }

  // ####################
  //     operators     //
  // ####################
  TransientOPE op_oper(op_spatials, {"AllenCahn"}, TimeScheme::EulerImplicit, "TimeDerivative");
  set_solvers(op_oper, p);

  // Chemical potentials: diffusion, phase change and production (see species_coefficients).
  SPAS mu_spatials{&spatial_muv};
  TransientOPE muv_oper(mu_spatials, {"Fick", "PhaseChangeSource", "SourceTerm"},
                        TimeScheme::EulerImplicit, "MassTimeDerivative");
  set_solvers(muv_oper, p);

  SPAS mug_spatials{&spatial_mug};
  TransientOPE mug_oper(mug_spatials, {"Fick", "PhaseChangeSource", "SourceTerm"},
                        TimeScheme::EulerImplicit, "MassTimeDerivative");
  set_solvers(mug_oper, p);

  // ####################
  //     problems      //
  // ####################
  // One coefficient block per order parameter (NB_GRAINS grains + the bubble).
  TransientPB op_pb("OrderParameters", op_oper, op_vars, std::vector<Coefficients>(NB_OPS, op_coef),
                    v_pst, muv_vars, mug_vars);
  TransientPB muv_pb("MuVac", muv_oper, muv_vars, {muv_coef}, v_pst, op_vars);
  TransientPB mug_pb("MuGas", mug_oper, mug_vars, {mug_coef}, v_pst, op_vars);

  mug_pb.set_vtk_coefficients(phase_fraction_outputs());

  if (p.control_amr) op_pb.set_amr(&amr);

  auto cc =
      Coupling("Fission gas bubbles in a random 3D Voronoi polycrystal", op_pb, muv_pb, mug_pb);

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
