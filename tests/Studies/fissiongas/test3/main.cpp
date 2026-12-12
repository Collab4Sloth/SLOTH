/**
 * @file main.cpp
 * @author Tommaso Barani
 * @brief 3D version of the Aagesen et al. model on the microstructure of their Fig. 3: four
 * uniform hexagonal grains in the x-y plane, extruded in z, fully periodic (grain faces =
 * vertical grain-boundary surfaces, grain edges = the 8 vertical triple lines).
 *
 * L.K. Aagesen, D. Schwen, M.R. Tonks, Y. Zhang, "Phase-field modeling of fission gas bubble
 * growth on grain boundaries and triple junctions in UO2 nuclear fuel", Comput. Mater. Sci. 161
 * (2019) 35-45, doi:10.1016/j.commatsci.2019.01.019 (the ScienceDirect link S0927025619300229):
 * the 3D simulations of that paper use "a periodic structure of four uniform hexagonal grains in
 * the x-y plane extended in the z-direction", with bubbles growing on the grain faces (grain
 * boundaries) and on the grain edges (triple junctions, lines in 3D).
 *
 * The mesh is a periodic box of hexahedra built by SLOTH ("InlineSquareWithHexaedres" with the
 * translations of the cell [0,3a]x[0,2*sqrt(3)*a]x[0,Lz]). The grains are not meshed: the initial
 * grain fields eta_gi are diffuse profiles of the signed distance to the hexagons of grain i of
 * the ideal honeycomb (periodic, defined everywhere, independent of the partition).
 *
 * Three staggered problems are solved on the shared mesh:
 * Allen-Cahn for the NB_GRAINS grain order parameters plus the bubble order parameter eta_b, and
 * the two chemical-potential problems for vacancies and gas.
 *
 * Initial conditions follow Section 3.1 and Fig. 3 of the paper: the hexagons have an
 * edge-to-edge distance d = 0.6 um (circumradius a = d/sqrt(3) = 346.4 nm, cell
 * 1.039 x 1.2 um, our x being the paper's y), and the reference case of Fig. 4/6c is used:
 * Lz = 0.28 um (NTJ = 7.14/um), 23 grain-boundary bubbles randomly placed on the grain faces
 * with NGB = 20/um2 (AGB = 2 sqrt(3) * 1.2 * 0.28 = 1.164 um2), and two bubbles on each of the
 * eight triple lines (lTJ = Lz/2 = 0.14 um). All initial bubbles are spheres of radius 44 nm
 * (-r); they rapidly equilibrate to lenticular (grain face) and elongated triangular (triple
 * line) shapes. The random grain-face placement is seeded so that it is identical on every MPI
 * rank and between runs. All bubbles are taken with their periodic images.
 *
 * Lengths are in nm, time is in 0.1 s, and energy density is in 64e9 J/m3.
 * The Aagesen parameters use a single curvature of 2.57e9 J/m3 for both
 * species and phases in this case. See generate_coefficients.py (preset aagesen).
 *
 * Copyright CEA (c) 2026
 *
 */
#include <algorithm>
#include <array>
#include <cmath>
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
#include "../common/Honeycomb.hpp"
#include "./FissionGasCoefficients.hpp"
#include "AnalyticalFunctions/AnalyticalFunctions.hpp"
#include "Coefficients/Coefficient.hpp"
#include "Glossary/Glossary.hpp"
#include "Options/TimeOptions.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

// Number of grains of the hexagonal cell = number of grain order parameters. Must match the -ng
// argument of generate_coefficients.py: 4 hexagons in the periodic cell of Aagesen et al. Fig. 3.
constexpr int NB_GRAINS = 4;
constexpr int NB_OPS = NB_GRAINS + 1;  // grains + bubble

// Run options common to the fission-gas cases (../common/FissionGasRun.hpp) and options of
// this case.
struct TestParameters : FissionGasRunParameters {
  TestParameters() : FissionGasRunParameters(/*final_time=*/1.e6, /*dt_max=*/4.e3) {}

  // Initial bubbles of Section 3.1 of the paper, given by their densities as in the paper (and
  // in test4): NGB = 20 bubbles per um2 of grain face placed randomly (nGB = 23 for
  // AGB = 1.164 um2) and NTJ = 7.14 bubbles per um of triple line (two bubbles on each of the eight
  // triple lines for Lz = 0.28 um, lTJ = Lz/2), all spheres of radius 44 nm.
  double control_gb_density = 20.;
  double control_tj_density = 7.14;
  double control_bubble_radius = 44.;
  // Approximate size of the hexahedra of the periodic box (nm).
  double control_element_size = 30.;
  // Periodic box. The reference geometry of the paper:
  // hexagons with edge-to-edge distance d = 0.6 um (circumradius a = d/sqrt(3) = 346.41 nm),
  // cell 1.039 x 1.2 x 0.28 um (our x is the paper's y), so NGB = 20/um2 gives the 23 grain-face
  // bubbles of Table 2 and lTJ = Lz/2 = 0.14 um.
  double control_lx = 1039.2304845413264;
  double control_ly = 1200.;
  double control_lz = 280.;
  // Honeycomb layout: "center" (one grain centered in the box, Fig. 3 of the paper) or "corner".
  std::string control_layout = "center";
  // Staged scheme (default) or monolithic scheme
  bool control_monolithic = false;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  add_run_options(args, p);
  args.AddOption(&p.control_gb_density, "-ngb", "--gb_density",
                 "NGB: initial bubbles per um2 of grain face, randomly placed.");
  args.AddOption(&p.control_tj_density, "-ntj", "--tj_density",
                 "NTJ: initial bubbles per um of triple line, evenly spaced on each line.");
  args.AddOption(&p.control_bubble_radius, "-r", "--bubble_radius",
                 "Initial radius of all bubbles.");
  args.AddOption(&p.control_element_size, "-dx", "--element_size",
                 "Approximate size of the hexahedra (nm).");
  args.AddOption(&p.control_lx, "-lx", "--box_lx",
                 "Box size in x (periodic images of the bubbles).");
  args.AddOption(&p.control_ly, "-ly", "--box_ly",
                 "Box size in y (periodic images of the bubbles).");
  args.AddOption(&p.control_lz, "-lz", "--box_lz",
                 "Box size in z (periodic images of the bubbles).");
  args.AddOption(&p.control_layout, "-layout", "--layout",
                 "Honeycomb layout: center or corner.");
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

  const std::array<double, 3> periods{p.control_lx, p.control_ly, p.control_lz};
  for (const double length : periods) {
    MFEM_VERIFY(std::isfinite(length) && length > 0., "Box lengths must be finite and positive.");
  }
  const auto [Lx, Ly, Lz] = periods;
  MFEM_VERIFY(std::abs(Ly - 2. * std::sqrt(3.) * Lx / 3.) <= 1.e-6 * Ly,
              "The hexagonal cell requires Ly = 2 * sqrt(3) * Lx / 3.");
  MFEM_VERIFY(p.control_layout == "center" || p.control_layout == "corner",
              "The honeycomb layout must be center or corner.");
  MFEM_VERIFY(p.control_gb_density >= 0. && p.control_tj_density >= 0. &&
                  std::isfinite(p.control_bubble_radius) && p.control_bubble_radius > 0.,
              "Use nonnegative bubble densities and a finite positive radius.");

  setVerbosity(p.control_verbose ? Verbosity::Debug : Verbosity::Quiet);

  /////////////////////////
  const int DIM = 3;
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
  auto op_bcs = BoundaryConditions<FECollection, DIM>(&spatial, boundaries);
  auto muv_bcs = BoundaryConditions<FECollection, DIM>(&spatial_muv, boundaries);
  auto mug_bcs = BoundaryConditions<FECollection, DIM>(&spatial_mug, boundaries);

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

  // Initial conditions of Section 3.1 of the paper (Fig. 3): spherical bubbles of radius 44 nm,
  // two on each of the eight triple lines at spacing lTJ = Lz/2, and nGB = NGB * AGB bubbles
  // placed uniformly at random on the grain faces (NGB = 20/um2), centres at least 2r apart
  // (periodic images included). The geometry is the ideal honeycomb (../common/Honeycomb.hpp,
  // grain numbering of ../hex_cell.py), not the mesh, so the bubbles lie exactly on the grain
  // faces and edges. The kernel generator (PreProcessing/Microstructure.hpp) places the bubbles
  // with a portable fixed seed (same on every rank, between runs and platforms) and gives the
  // fields: grain i, tanh profile of the signed distance to its hexagons times (1 - eta_b);
  // bubbles, tanh union of spheres. Both are periodic and defined everywhere, hence independent
  // of the partition.
  const HoneycombCell hc = honeycomb_cell(Lx, Lz, p.control_layout == "center");
  // Numbers of bubbles from the densities: nGB = NGB AGB on the 12 faces (a x Lz, a = Lx/3) of
  // the full cell, and NTJ Lz on each triple line
  const double gb_area = 12. * Lx / 3. * Lz;  // = 2 sqrt(3) * 1.2 um * Lz
  const int nb_gb = static_cast<int>(std::lround(1.e-6 * p.control_gb_density * gb_area));
  const int nb_tj_per_line = static_cast<int>(std::lround(1.e-3 * p.control_tj_density * Lz));
  const bool has_bubbles = nb_gb > 0 || nb_tj_per_line > 0;
  MFEM_VERIFY(!has_bubbles || 2. * radius <= std::min({Lx, Ly, Lz}),
              "A bubble would overlap its own periodic image.");
  BubblePlacement<DIM> on_triple_lines;
  on_triple_lines.sites = triple_line_points(hc.topology, nb_tj_per_line);
  on_triple_lines.count = static_cast<int>(on_triple_lines.sites.points.size());
  on_triple_lines.radius = RadiusLaw::constant(radius);
  BubblePlacement<DIM> on_faces;
  on_faces.sites = hc.topology.face_sites();
  on_faces.count = nb_gb;
  on_faces.radius = RadiusLaw::constant(radius);
  PlacementOptions<DIM> placement_options;
  placement_options.rng_seed = 2019;
  const auto& box = hc.tessellation.box();
  const Microstructure<DIM> microstructure(
      hc.tessellation, Bubbles<DIM>::place(box, {on_triple_lines, on_faces}, placement_options),
      width);
  const int nb_tj = on_triple_lines.count;
  if (mfem::Mpi::WorldRank() == 0) {
    // Geometry for ../../../../scripts/plot_microstructure.py and ParaView (grain boundaries)
    hc.tessellation.write("microstructure_seeds.txt");
    microstructure.bubbles().write("microstructure_bubbles.txt");
    hc.topology.write_vtk("microstructure_boundaries.vtk");
    std::cout << "Hexagonal cell, " << n_elements[0] << " x " << n_elements[1] << " x "
              << n_elements[2] << " hexahedra: " << NB_GRAINS << " grains, "
              << hc.topology.faces.size() << " grain faces (AGB = " << gb_area << " nm2), "
              << hc.topology.triple_lines.size() << " triple lines, " << nb_gb
              << " random grain-face bubbles (NGB = " << 1.e6 * nb_gb / gb_area << "/um2) and "
              << nb_tj << " triple-line bubbles (NTJ = " << 1.e3 * nb_tj_per_line / Lz
              << "/um), radius " << radius << " nm, on a " << Lx << " x " << Ly << " x " << Lz
              << " nm periodic box" << std::endl;
  }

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
      Parameter("main_folder_path", main_folder_path), Parameter("calculation_path", "Hex3D"),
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
    // Blocks: eta_g1 .. eta_g4, eta_b, mu_v, mu_g (order of the variables of the generated
    // classes, see ../common/FissionGasMonolithic.hpp). The chemical potentials share the mesh
    // of the order parameters.
    auto mono_pst = PST(
        &spatial,
        Parameters(Parameter("main_folder_path", monolithic_saves_folder(p.control_mono_bdf2)),
                   Parameter("calculation_path", std::string("Hex3D")),
                   Parameter("frequency", frequency), Parameter("level_of_detail", level_of_detail),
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
    mono_pb.set_vtk_coefficients(monolithic_phase_fraction_outputs());
    mono_pb.set_integral_coefficients(monolithic_inventories());

    if (p.control_amr) mono_pb.set_amr(&amr);

    auto cc = Coupling("3D hexagonal-grain intergranular fission gas bubbles", mono_pb);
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
  OPE muv_oper(mu_spatials, {"Fick", "PhaseChangeSource", "SourceTerm"},
               TimeScheme::EulerImplicit, "MassTimeDerivative");
  set_solvers(muv_oper, p);

  std::vector<SPA*> mug_spatials{&spatial_mug};
  OPE mug_oper(mug_spatials, {"Fick", "PhaseChangeSource", "SourceTerm"},
               TimeScheme::EulerImplicit, "MassTimeDerivative");
  set_solvers(mug_oper, p);

  // ####################
  //     problems      //
  // ####################
  // One coefficient block per order parameter (NB_GRAINS grains + the bubble).
  PB op_pb("OrderParameters", op_oper, op_vars, std::vector<Coefficients>(NB_OPS, op_coef), v_pst,
           muv_vars, mug_vars);
  PB muv_pb("MuVac", muv_oper, muv_vars, {muv_coef}, v_pst, op_vars);
  PB mug_pb("MuGas", mug_oper, mug_vars, {mug_coef}, v_pst, op_vars);

  mug_pb.set_vtk_coefficients(phase_fraction_outputs());

  if (p.control_amr) op_pb.set_amr(&amr);

  auto cc = Coupling("3D hexagonal-grain intergranular fission gas bubbles", op_pb, muv_pb, mug_pb);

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
