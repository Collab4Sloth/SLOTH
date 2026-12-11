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
#include <limits>
#include <map>
#include <memory>
#include <numbers>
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

// Number of grains of the hexagonal cell = number of grain order parameters. Must match the -ng
// argument of generate_coefficients.py: 4 hexagons in the periodic cell of Aagesen et al. Fig. 3.
constexpr int NB_GRAINS = 4;
constexpr int NB_OPS = NB_GRAINS + 1;  // grains + bubble

// Run options common to the fission-gas cases (../common/FissionGasRun.hpp) and options of
// this case.
struct TestParameters : FissionGasRunParameters {
  TestParameters() : FissionGasRunParameters(/*final_time=*/1.e6, /*dt_max=*/4.e3) {}

  // Initial bubbles of Section 3.1 of the paper: nGB grain-face bubbles placed randomly with
  // NGB = 20/um2 (nGB = 23 for AGB = 1.164 um2), two bubbles on each of the eight triple lines
  // (lTJ = Lz/2 = 0.14 um), all spheres of radius 44 nm.
  int control_nb_gb_bubbles = 23;
  int control_nb_tj_per_line = 2;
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
  args.AddOption(&p.control_nb_gb_bubbles, "-ngb", "--nb_gb_bubbles",
                 "Number of initial bubbles randomly placed on the grain faces.");
  args.AddOption(&p.control_nb_tj_per_line, "-ntj", "--nb_tj_per_line",
                 "Number of initial bubbles on each of the eight triple lines.");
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
    h.centers = {
        {{1.5 * h.a, s3 * h.a}, {0., 1.5 * s3 * h.a}, {1.5 * h.a, 0.}, {0., 0.5 * s3 * h.a}}};
  } else {
    h.centers = {
        {{0., 0.}, {1.5 * h.a, 0.5 * s3 * h.a}, {0., s3 * h.a}, {1.5 * h.a, 1.5 * s3 * h.a}}};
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
  // placed uniformly at random on the grain faces (NGB = 20/um2). The geometry is the ideal
  // honeycomb, not the mesh, so the bubbles lie exactly on the grain faces / grain edges.
  const Honeycomb hc = honeycomb(Lx, p.control_layout == "center");
  using Point = std::array<double, 3>;
  const auto distance_squared = [periods, periodic](const Point& a, const Point& b) {
    double squared = 0.;
    for (std::size_t i = 0; i < periods.size(); ++i) {
      double delta = a[i] - b[i];
      if (periodic) delta = std::remainder(delta, periods[i]);
      squared += delta * delta;
    }
    return squared;
  };
  const bool has_bubbles = p.control_nb_gb_bubbles > 0 || p.control_nb_tj_per_line > 0;
  MFEM_VERIFY(!has_bubbles || !periodic || 2. * radius <= std::min({Lx, Ly, Lz}),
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
      MFEM_VERIFY(!overlaps(center),
                  "Triple-line bubbles overlap; decrease their count or radius.");
      bubbles.push_back(center);
    }
  }
  const int nb_tj = static_cast<int>(bubbles.size());
  // grain-face bubbles: uniform over the 24 hexagon edges (the 12 grain faces, each shared by
  // two hexagons), no overlap (centres at least 2r apart, periodic images included). Fixed
  // seed: identical on every rank and between runs.
  const double gb_area = 12. * hc.a * Lz;  // = 2 sqrt(3) * 1.2 um * Lz
  std::mt19937 rng(2019u);                 // fixed seed for a reproducible initial condition
  std::uniform_real_distribution<double> unif(0., 1.);
  for (int k = 0; k < p.control_nb_gb_bubbles; k++) {
    const auto before = bubbles.size();
    for (int attempt = 0; attempt < 2000; ++attempt) {
      const auto& e = hc.face_edges[static_cast<std::size_t>(unif(rng) * hc.face_edges.size())];
      const double s = unif(rng) * hc.a;  // along the edge (length a)
      const double z = unif(rng) * Lz;
      const Point center{e[0][0] + s * (e[1][0] - e[0][0]) / hc.a,
                         e[0][1] + s * (e[1][1] - e[0][1]) / hc.a, z};
      if (!periodic && (center[0] < 0. || center[0] > Lx || center[1] < 0. || center[1] > Ly)) {
        continue;
      }
      if (!overlaps(center)) {
        bubbles.push_back(center);
        break;
      }
    }
    MFEM_VERIFY(
        bubbles.size() > before,
        "Could not place all grain-face bubbles without overlap; reduce their count or radius.");
  }
  if (mfem::Mpi::WorldRank() == 0) {
    std::cout << "Hexagonal cell, " << n_elements[0] << " x " << n_elements[1] << " x "
              << n_elements[2] << " hexahedra: " << NB_GRAINS << " grains, 12 grain faces"
              << " (AGB = " << gb_area << " nm2), " << hc.triple_lines.size() << " triple lines, "
              << p.control_nb_gb_bubbles
              << " random grain-face bubbles (NGB = " << 1.e6 * p.control_nb_gb_bubbles / gb_area
              << "/um2) and " << nb_tj
              << " triple-line bubbles (NTJ = " << 1.e3 * p.control_nb_tj_per_line / Lz
              << "/um), radius " << radius << " nm, on a " << Lx << " x " << Ly << " x " << Lz
              << (periodic ? " nm periodic box" : " nm box") << std::endl;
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
  // Grain i: diffuse profile of the signed distance to the boundary of the hexagons of grain i,
  // cut by the bubbles. The hexagons are the Voronoi cells of the honeycomb centers, numbered as
  // in ../hex_cell.py (grain_of): centers (m, n) = (off_m + 3i, off_n + 2j + i % 2) in lattice
  // units x = m a / 2, y = n sqrt(3) a / 2, grain (i % 2) + 2 (j % 2) + 1. The field is defined
  // everywhere and periodic (x is first brought back into the cell), hence the same on every rank
  // and at the periodic images (an initial condition projected on the attribute sets "grain_i"
  // depends on the partition at the shared dofs).
  struct Site {
    double x;
    double y;
    int grain;
  };
  std::vector<Site> sites;
  const bool centered = p.control_layout == "center";
  const int off_m = centered ? 3 : 0;
  const int off_n = centered ? 2 : 0;
  for (int i = -2; i < 4; ++i) {
    for (int j = -2; j < 4; ++j) {
      const int pi = ((i % 2) + 2) % 2;
      const int pj = ((j % 2) + 2) % 2;
      const int m = off_m + 3 * i;
      const int n = off_n + 2 * j + pi;
      sites.push_back({0.5 * m * hc.a, 0.5 * std::sqrt(3.) * n * hc.a, pi + 2 * pj + 1});
    }
  }
  const auto grain_distance = [sites, Lx, Ly](const mfem::Vector& x, const int grain) {
    const double px = x[0] - Lx * std::floor(x[0] / Lx);
    const double py = x[1] - Ly * std::floor(x[1] / Ly);
    const auto dist2 = [px, py](const Site& c) {
      return (px - c.x) * (px - c.x) + (py - c.y) * (py - c.y);
    };
    // Nearest center of the grain, then the closest bisector with the centers of the other grains
    const Site* own = nullptr;
    for (const auto& c : sites) {
      if (c.grain == grain && (own == nullptr || dist2(c) < dist2(*own))) own = &c;
    }
    double distance = std::numeric_limits<double>::infinity();
    for (const auto& c : sites) {
      if (c.grain == grain) continue;
      const double length = std::hypot(c.x - own->x, c.y - own->y);
      distance = std::min(distance, (dist2(c) - dist2(*own)) / (2. * length));
    }
    return distance;
  };

  VARS op_vars;
  std::vector<SPA*> op_spatials;
  for (int i = 1; i <= NB_GRAINS; i++) {
    SPA* s = grain_spas[i - 1].get();
    auto bcs = BoundaryConditions<FECollection, DIM>(s, boundaries);
    const std::string name = "eta_g" + std::to_string(i);
    const auto ic_grain = AnalyticalFunctions<DIM>(
        [bubble_field, grain_distance, width, i](const mfem::Vector& x, double) {
          return (1. - bubble_field(x)) * 0.5 * (1. + std::tanh(2. * grain_distance(x, i) / width));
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
