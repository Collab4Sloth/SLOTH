/**
 * @file main.cpp
 * @author Tommaso Barani
 * @brief Fission gas growth in a reflection-symmetric half of the four-grain cell of
 * Aagesen et al., Comput. Mater. Sci. 161 (2019) 35–45, Fig. 3. The x faces at 0 and Lx/2
 * have zero normal flux; y and z are periodic. The initial bubbles are mirrored in x.
 *
 * Lengths are in nm, time is in 0.1 s, and energy density is in 64e9 J/m3.
 * The Aagesen parameters use a single curvature of 2.57e9 J/m3 for both
 * species and phases in this case. See coefficients.json.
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
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <random>
#include <set>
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

// Number of grains of the hexagonal cell = number of grain order parameters. Must match the
// number of "grain_k" attribute sets of hex.msh (and the -ng argument of
// generate_coefficients.py): 4 hexagons in the periodic cell of Aagesen et al. Fig. 3.
constexpr int NB_GRAINS = 4;
constexpr int NB_OPS = NB_GRAINS + 1;  // grains + bubble

struct TestParameters {
  double control_initial_time = 0.;
  double control_final_time = 1.e6;
  // dt = dt_ratio * t, bounded by dt_min and dt_max.
  double control_dt_ratio = 1.e-2;
  double control_dt_min = 1.;
  double control_dt_max = 4.e3;
  // Initial bubbles of Section 3.1 of the paper: nGB grain-face bubbles placed randomly with
  // NGB = 20/um2 (nGB = 23 for AGB = 1.164 um2), two bubbles on each of the eight triple lines
  // (lTJ = Lz/2 = 0.14 um), all spheres of radius 44 nm.
  int control_nb_gb_bubbles = 23;
  int control_nb_tj_per_line = 2;
  double control_bubble_radius = 44.;
  // Scaling applied to both production rates (0 isolates the conservation properties).
  double control_source_factor = 1.;
  // Semi-implicit treatment of the products of order parameters.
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
  std::string control_mesh_file = "hex_sym.msh";
  // Dimensions of the reflected full cell, used for minimum-image distances.
  double control_lx = 1039.2304845413264;
  double control_ly = 1200.;
  double control_lz = 280.;
  // Honeycomb layout of the mesh: "center" (one grain centered in the box, Fig. 3 of the paper)
  // or "corner". Must match the --layout used to generate the mesh.
  std::string control_layout = "center";
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  args.AddOption(&p.control_initial_time, "-i", "--initial_time",
                 "Initial time of the simulation.");
  args.AddOption(&p.control_final_time, "-t", "--final_time", "Final time of the simulation.");
  args.AddOption(&p.control_dt_ratio, "-dtr", "--time_step_ratio",
                 "Ratio between the time-step and the current time.");
  args.AddOption(&p.control_dt_min, "-dtmin", "--time_step_min", "Smallest time-step.");
  args.AddOption(&p.control_dt_max, "-dtmax", "--time_step_max", "Largest time-step.");
  args.AddOption(&p.control_nb_gb_bubbles, "-ngb", "--nb_gb_bubbles",
                 "Number of initial grain-face bubbles in the full cell.");
  args.AddOption(&p.control_nb_tj_per_line, "-ntj", "--nb_tj_per_line",
                 "Number of initial bubbles on each of the eight triple lines.");
  args.AddOption(&p.control_bubble_radius, "-r", "--bubble_radius",
                 "Initial radius of all bubbles.");
  args.AddOption(&p.control_source_factor, "-sf", "--source_factor",
                 "Scaling applied to the production rates of gas atoms and vacancies.");
  args.AddOption(&p.control_semi_implicit, "-si", "--semi_implicit", "-fi", "--fully_implicit",
                 "Treat the products of distinct order parameters semi-implicitly.");
  args.AddOption(&p.control_refinement_level, "-l", "--refinement_level",
                 "Number of levels of uniform refinement of the mesh.");
  args.AddOption(&p.error_el_amr, "-erm_amr", "--error_max_amr", "Local AMR error threshold.");
  args.AddOption(&p.max_level_amr, "-elm_amr", "--max_element_amr",
                 "Maximum AMR refinement levels.");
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
  args.AddOption(&p.control_mesh_file, "-m", "--mesh_file",
                 "Gmsh half-cell mesh with x symmetry faces and y/z periodicity.");
  args.AddOption(&p.control_lx, "-lx", "--box_lx", "Full cell size in x (twice the mesh width).");
  args.AddOption(&p.control_ly, "-ly", "--box_ly", "Box size in y (periodic images of the bubbles).");
  args.AddOption(&p.control_lz, "-lz", "--box_lz", "Box size in z (periodic images of the bubbles).");
  args.AddOption(&p.control_layout, "-layout", "--layout",
                 "Honeycomb layout of the mesh: center or corner (bubble placement).");

  args.Parse();

  if (!args.Good()) {
    if (mfem::Mpi::WorldRank() == 0) args.PrintUsage(mfem::out);
    std::exit(EXIT_FAILURE);
  }
  if (mfem::Mpi::WorldRank() == 0) args.PrintOptions(mfem::out);
}

/// Geometry of the ideal honeycomb (used for the initial bubbles, so that they lie exactly on
/// the grain faces and grain edges regardless of the mesh): the periodic cell holds four
/// hexagons of circumradius a = Lx/3. With layout "center" (Fig. 3 of the paper) the centers
/// are (3a/2, sqrt(3)a), (0, 3 sqrt(3)a/2), (3a/2, 0), (0, sqrt(3)a/2): one full grain in the
/// middle of the box, the other three split in half by the periodic boundaries. With layout
/// "corner" the lattice origin is on a hexagon center instead. The grain faces are the 24
/// hexagon edges (each shared by two hexagons, so every face is counted twice - the random
/// placement over the 24 is still uniform), the grain edges (triple lines) are the 8 unique
/// hexagon vertices.
struct Honeycomb {
  std::array<std::array<double, 2>, 4> centers;
  std::array<std::array<std::array<double, 2>, 2>, 24> face_edges;  // (p, q) per hexagon edge
  std::array<std::array<double, 2>, 8> triple_lines;
  double a;  // hexagon circumradius = edge length
};

Honeycomb honeycomb(double lx, bool centered) {
  Honeycomb h{};
  h.a = lx / 3.;
  const double s3 = std::sqrt(3.);
  const double ly = 2. * s3 * h.a;
  if (centered) {
    h.centers = {{{1.5 * h.a, s3 * h.a},
                  {0., 1.5 * s3 * h.a},
                  {1.5 * h.a, 0.},
                  {0., 0.5 * s3 * h.a}}};
  } else {
    h.centers = {{{0., 0.},
                  {1.5 * h.a, 0.5 * s3 * h.a},
                  {0., s3 * h.a},
                  {1.5 * h.a, 1.5 * s3 * h.a}}};
  }
  int ne = 0;
  std::map<std::pair<long, long>, std::array<double, 2>> verts;
  const auto wrap = [](double coord, double length) {
    const double wrapped = coord - length * std::floor(coord / length);
    return std::abs(std::remainder(coord, length)) < 1.e-9 * length ? 0. : wrapped;
  };
  for (const auto& c : h.centers) {
    std::array<std::array<double, 2>, 6> v;
    for (int k = 0; k < 6; k++) {
      const double ang = k * std::numbers::pi / 3.;
      v[k] = {c[0] + h.a * std::cos(ang), c[1] + h.a * std::sin(ang)};
      // Snap roundoff at the periodic seam before deduplicating vertices.
      const double wx = wrap(v[k][0], lx);
      const double wy = wrap(v[k][1], ly);
      verts[{std::llround(wx / lx * 1.e9), std::llround(wy / ly * 1.e9)}] = {wx, wy};
    }
    for (int k = 0; k < 6; k++) {
      h.face_edges[ne++] = {v[k], v[(k + 1) % 6]};
    }
  }
  MFEM_VERIFY(verts.size() == h.triple_lines.size(), "Expected eight honeycomb triple lines.");
  int nv = 0;
  for (const auto& kv : verts) h.triple_lines[nv++] = kv.second;
  return h;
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
  MFEM_VERIFY(p.control_nb_gb_bubbles >= 0 && p.control_nb_tj_per_line >= 0 &&
                  std::isfinite(p.control_bubble_radius) && p.control_bubble_radius > 0.,
              "Use nonnegative bubble counts and a finite positive radius.");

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
  const std::string& mesh_file = p.control_mesh_file;
  const int order_fe = 1;
  const int refinement_level = p.control_refinement_level;

  // MFEM loads the y/z periodic topology. SLOTH still applies BCs on the two x faces.
  SPA spatial("GMSH", order_fe, refinement_level, mesh_file, false, true, true);
  const std::array<double, DIM> mesh_lengths{Lx / 2., Ly, Lz};
  mfem::Vector lower, upper;
  spatial.get_mesh()->GetBoundingBox(lower, upper, 1);
  for (int axis = 0; axis < DIM; ++axis) {
    const double tolerance = 1.e-6 * mesh_lengths[axis];
    MFEM_VERIFY(std::abs(lower[axis]) <= tolerance &&
                    std::abs(upper[axis] - mesh_lengths[axis]) <= tolerance,
                "Mesh bounds do not match -lx/-ly/-lz (test3sym uses half of -lx).");
  }
  SPA spatial_muv(spatial.get_mesh(), order_fe, false);
  SPA spatial_mug(spatial.get_mesh(), order_fe, false);
  // One spatial discretization per grain order parameter, all sharing the mesh.
  std::vector<std::unique_ptr<SPA>> grain_spas;
  for (int i = 0; i < NB_GRAINS; i++) {
    grain_spas.push_back(std::make_unique<SPA>(spatial.get_mesh(), order_fe, false));
  }
  // ##############################
  //     Boundary conditions     //
  // ##############################
  MFEM_VERIFY(spatial.get_max_bdr_attributes() == 1 &&
                  spatial.get_bdr_attributes()->AttributeSetExists("symmetry"),
              "The half-cell mesh must have boundary attribute 1 named symmetry on the x faces.");
  // The periodic y/z seams are interior faces. Both physical x faces have zero normal flux.
  const auto boundaries = {Boundary("symmetry", 0, "Neumann")};
  auto op_bcs = BoundaryConditions<FECollection, DIM>(&spatial, boundaries);
  auto muv_bcs = BoundaryConditions<FECollection, DIM>(&spatial_muv, boundaries);
  auto mug_bcs = BoundaryConditions<FECollection, DIM>(&spatial_mug, boundaries);

  // ###########################################
  //            Physical models               //
  // ###########################################
  // Aagesen et al. (2019), Table 1, with the common curvature in coefficients.json.
  const double kappa = 0.52734375;                                  // (3/4) sigma_mm l_int
  const double mobility_value = 0.1 * p.control_mobility_factor;    // L = 1.56e-11 m3/(J s)
  const double diffusivity = 1.e-2 * p.control_diffusivity_factor;  // D_g = D_v = 0.1 nm2/s
  const double source_gas = 2.35e-10 * p.control_source_factor;     // s_g^0
  const double source_vac = 2.35e-9 * p.control_source_factor;      // s_v^0 = 10 s_g^0

  // Free energy for the four grains and the bubble order parameter.
  Coefficient op_energy =
      p.control_semi_implicit
          ? Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit, FgFreeEnergySI())
          : Coefficient(Glossary::FreeEnergy, Scheme::Implicit, FgFreeEnergy());
  Coefficient op_grad_energy(Glossary::GradEnergy, Scheme::Implicit, FgGradEnergy());
  Coefficient op_capillary(Glossary::Capillary, kappa);
  Coefficient op_mobility(Glossary::Mobility, mobility_value);
  Coefficients op_coef(op_energy, op_capillary, op_mobility, op_grad_energy);

  // The phase-weighted susceptibility and production terms use all four grain fields.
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

  // ####################
  //     variables     //
  // ####################
  // Diffuse interface width: l_int = sqrt(8 kappa / m) = 30 nm.
  const double width = 30.;
  const double radius = p.control_bubble_radius;

  // Initial conditions of Section 3.1 of the paper (Fig. 3): spherical bubbles of radius 44 nm,
  // two on each of the eight triple lines at spacing lTJ = Lz/2, and nGB = NGB * AGB bubbles
  // placed uniformly at random on the grain faces (NGB = 20/um2). The geometry is the ideal
  // honeycomb, not the mesh, so the bubbles lie exactly on the grain faces / grain edges.
  const Honeycomb hc = honeycomb(Lx, p.control_layout == "center");
  using Point = std::array<double, 3>;
  const auto distance_squared = [periods](const Point& a, const Point& b) {
    double squared = 0.;
    for (std::size_t i = 0; i < periods.size(); ++i) {
      const double delta = std::remainder(a[i] - b[i], periods[i]);
      squared += delta * delta;
    }
    return squared;
  };
  const bool has_bubbles = p.control_nb_gb_bubbles > 0 || p.control_nb_tj_per_line > 0;
  MFEM_VERIFY(!has_bubbles || 2. * radius <= std::min({Lx, Ly, Lz}),
              "A bubble would overlap its own periodic image.");
  std::vector<Point> bubbles;
  const double min_dist2 = 4. * radius * radius;
  const auto overlaps = [&](const Point& candidate) {
    return std::any_of(bubbles.begin(), bubbles.end(), [&](const Point& other) {
      return distance_squared(candidate, other) < min_dist2;
    });
  };
  // triple-line bubbles: evenly spaced along each of the 8 vertical triple lines
  for (const auto& xy : hc.triple_lines) {
    for (int k = 0; k < p.control_nb_tj_per_line; k++) {
      const double z = (k + 0.5) * Lz / p.control_nb_tj_per_line;
      const Point center{xy[0], xy[1], z};
      MFEM_VERIFY(!overlaps(center), "Triple-line bubbles overlap; decrease their count or radius.");
      bubbles.push_back(center);
    }
  }
  const int nb_tj = static_cast<int>(bubbles.size());
  // grain-face bubbles: uniform over the 24 hexagon edges (the 12 grain faces, each shared by
  // two hexagons), no overlap (centres at least 2r apart, periodic images included). Fixed
  // seed: identical on every rank and between runs.
  const double gb_area = 12. * hc.a * Lz;  // = 2 sqrt(3) * 1.2 um * Lz
  std::mt19937 rng(2019u);  // fixed seed for a reproducible initial condition
  std::uniform_real_distribution<double> unif(0., 1.);
  for (int k = 0; k < p.control_nb_gb_bubbles;) {
    // An odd full-cell count requires one unpaired seed. At x = Lx/2, the
    // horizontal grain boundaries cross the cut at two y locations.
    const bool on_cut = k == 0 && p.control_nb_gb_bubbles % 2 != 0;
    const auto before = bubbles.size();
    for (int attempt = 0; attempt < 2000; ++attempt) {
      Point center;
      if (on_cut) {
        const double y = p.control_layout == "center" ? Ly / 4. : 0.;
        center = {Lx / 2., y + (unif(rng) < 0.5 ? 0. : Ly / 2.), unif(rng) * Lz};
      } else {
        const auto& e = hc.face_edges[static_cast<std::size_t>(unif(rng) * hc.face_edges.size())];
        const double s = unif(rng) * hc.a;  // along the edge (length a)
        const double z = unif(rng) * Lz;
        center = {e[0][0] + s * (e[1][0] - e[0][0]) / hc.a,
                  e[0][1] + s * (e[1][1] - e[0][1]) / hc.a, z};
      }
      if (overlaps(center)) continue;
      if (!on_cut) {
        const Point reflected{-center[0], center[1], center[2]};
        if (distance_squared(center, reflected) < min_dist2 || overlaps(reflected)) continue;
        bubbles.push_back(reflected);
      }
      bubbles.push_back(center);
      break;
    }
    MFEM_VERIFY(
        bubbles.size() > before,
        "Could not place all grain-face bubbles without overlap; reduce their count or radius.");
    k += static_cast<int>(bubbles.size() - before);
  }
  const auto elements = spatial.get_mesh()->GetGlobalNE();
  if (mfem::Mpi::WorldRank() == 0) {
    std::cout << "Hexagonal half-cell " << mesh_file << ": " << elements << " tetrahedra on "
              << mesh_lengths[0] << " x " << Ly << " x " << Lz << " nm.\n";
    std::cout << "Full-cell geometry: " << NB_GRAINS << " grains, 12 grain faces"
              << " (AGB = " << gb_area << " nm2), " << hc.triple_lines.size()
              << " triple lines, " << p.control_nb_gb_bubbles
              << " reflection-symmetric grain-face bubbles (NGB = "
              << 1.e6 * p.control_nb_gb_bubbles / gb_area << "/um2) and " << nb_tj
              << " triple-line bubbles (NTJ = " << 1.e3 * p.control_nb_tj_per_line / Lz
              << "/um), radius " << radius << " nm." << std::endl;
  }

  // The tanh profile is monotone, so evaluate it only at the nearest center.
  auto bubble_field = [bubbles, width, radius, distance_squared](const mfem::Vector& x) {
    const Point point{x[0], x[1], x[2]};
    double nearest = std::numeric_limits<double>::infinity();
    for (const auto& center : bubbles) {
      nearest = std::min(nearest, distance_squared(point, center));
    }
    return 0.5 - 0.5 * std::tanh(2. * (std::sqrt(nearest) - radius) / width);
  };

  // Bubble phase: tanh bubbles on the grain faces and grain edges, everywhere in the domain.
  auto ic_bubble = std::function<double(const mfem::Vector&, double)>(
      [bubble_field](const mfem::Vector& x, [[maybe_unused]] double time) {
        return bubble_field(x);
      });
  // Grain i: 1 inside grain i (attribute set "grain_i"), cut by the bubbles, 0 elsewhere. The
  // attribute-based initial condition projects the function on "grain_i" only and leaves the
  // rest of the domain at zero.
  auto ic_grain = std::function<double(const mfem::Vector&, double)>(
      [bubble_field](const mfem::Vector& x, [[maybe_unused]] double time) {
        return 1. - bubble_field(x);
      });

  VARS op_vars;
  std::vector<SPA*> op_spatials;
  for (int i = 1; i <= NB_GRAINS; i++) {
    SPA* s = grain_spas[i - 1].get();
    auto bcs = BoundaryConditions<FECollection, DIM>(s, boundaries);
    const std::string name = "eta_g" + std::to_string(i);
    const std::set<std::string> attr = {"grain_" + std::to_string(i)};
    op_vars.add(VAR(s, bcs, name, Glossary::PhaseField, 2, AnalyticalFunctions<DIM>(ic_grain), attr));
    op_vars.get_variable(name).set_additional_information("eta");
    op_spatials.push_back(s);
  }
  auto op_vb = VAR(&spatial, op_bcs, "eta_b", Glossary::PhaseField, 2,
                   AnalyticalFunctions<DIM>(ic_bubble));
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

  // Refine around the Allen–Cahn fields; the chemical potentials share the mesh.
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
    // Pre-refinement reprojects the initial fields. Fill both history slots
    // from that projection so it cannot appear as a phase-change source.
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
      Parameter("main_folder_path", main_folder_path), Parameter("calculation_path", "Hex3DSym"),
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

  mug_pb.set_vtk_coefficients({switch_mat, switch_bbl});

  if (p.control_amr) op_pb.set_amr(&amr);

  auto cc = Coupling("Fission gas bubbles in a symmetric 3D hexagonal half-cell", op_pb, muv_pb,
                     mug_pb);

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
