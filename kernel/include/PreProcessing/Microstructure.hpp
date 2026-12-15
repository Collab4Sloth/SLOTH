/**
 * @file Microstructure.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Microstructure generator: Voronoi and Laguerre tessellations of a box, periodic or not,
 *        for the initial conditions of polycrystals (grains and bubbles)
 * @version 0.1
 * @date 2026-12-12
 *
 * Copyright CEA (C) 2026
 *
 * This file is part of SLOTH.
 *
 * SLOTH is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * SLOTH is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#pragma once

#include <array>
#include <concepts>
#include <cstdint>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "AnalyticalFunctions/AnalyticalFunctions.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Random numbers giving the same sequence on every platform.
 *
 * std::mt19937 is fully specified by the C++ standard, but the algorithms of the
 * std::*_distribution classes are not: libc++ and libstdc++ may give different values for the
 * same seed. The uniform numbers are built from the bits of the engine as genrand_res53 of the
 * reference implementation of the Mersenne Twister (53-bit resolution; same values as
 * numpy.random.RandomState(seed).random_sample()), the normal numbers by the Box-Muller transform.
 *
 * @remark The normal numbers use std::log, std::sqrt and std::cos: they may differ in the last
 * bits between mathematical libraries.
 */
class PortableRandom {
 public:
  explicit PortableRandom(const std::uint32_t seed);

  double uniform();
  double uniform(const double a, const double b);
  double normal();

 private:
  std::mt19937 engine_;
};

/**
 * @brief Box [origin, origin + length], periodic or not in each direction.
 */
template <int DIM>
struct Box {
  using Point = std::array<double, DIM>;

  Point origin{};
  Point length{};
  std::array<bool, DIM> periodic{};

  Point difference(const Point& a, const Point& b) const;
  Point wrap(const Point& a) const;
};

/**
 * @brief Generator of a cell of a tessellation.
 */
template <int DIM>
struct Seed {
  std::array<double, DIM> position{};
  /// Laguerre weight: square of the radius of the generating sphere (0: Voronoi)
  double weight = 0.;
  /// Grain of the cell: several seeds may belong to the same grain (e.g. honeycomb)
  int grain = 0;
};

/**
 * @brief Voronoi or Laguerre (power) tessellation of a box, periodic or not.
 *
 * The cell of the seed i is the set of the points x with the smallest power
 * pi_i(x) = |x - s_i|^2 - w_i (w_i = 0: Voronoi). The signed distance of x to the boundary of
 * the cells of the grain g, positive in the grain, is
 *   d_g(x) = min_{j, grain(j) != g} (pi_j(x) - pi_i(x)) / (2 |s_j - s_i|),
 * i being the seed of g of smallest power at x: each term is the signed distance to the plane
 * pi_i = pi_j. In a periodic direction, x is taken relative to s_i by the minimum image and the
 * other seeds with the images s_j + k L, k in {-1, 0, 1}: the box must be large compared with
 * the cells (at least two cells across). The periodic images of the seeds of g itself are not
 * interfaces (a cell can be its own neighbour across the box).
 *
 * The evaluation is analytical (no geometric library): the same on every MPI rank and at the
 * periodic images, defined everywhere. Its cost grows with the number of seeds (no acceleration
 * structure yet).
 */
template <int DIM>
class Tessellation {
 public:
  using Point = std::array<double, DIM>;

  Tessellation(const Box<DIM>& box, std::vector<Seed<DIM>> seeds);

  static Tessellation from_file(const std::string& path, const Box<DIM>& box,
                                const bool with_radius = false);
  static Tessellation from_external_csv(const std::string& path, const Box<DIM>& box);
  static Tessellation random(const Box<DIM>& box, const int nb_seeds, const std::uint32_t rng_seed,
                             const double min_distance = 0.);

  const Box<DIM>& box() const;
  const std::vector<Seed<DIM>>& seeds() const;
  int nb_grains() const;

  int nearest_seed(const Point& x) const;
  double signed_distance(const Point& x, const int grain) const;
  template <class Vector>
    requires std::same_as<Vector, mfem::Vector>
  double signed_distance(const Vector& x, const int grain) const;
  std::vector<double> signed_distances(const Point& x, const double cutoff) const;

  void write(const std::string& path) const;

 private:
  Box<DIM> box_;
  std::vector<Seed<DIM>> seeds_;
  int nb_grains_ = 0;
  /// Offsets k L of the periodic images, k in {-1, 0, 1} in the periodic directions
  std::vector<Point> image_offsets_;

  double power(const Point& x, const int i) const;
  int nearest_seed_of_grain(const Point& x, const int grain) const;
  static Point to_point(const mfem::Vector& x);
};

/**
 * @brief Law of the radii of the bubbles: constant, uniform in [r_min, r_max), or lognormal of
 * given mean and standard deviation of the radius.
 */
struct RadiusLaw {
  enum class Type { Constant, Uniform, LogNormal };
  Type type = Type::Constant;
  /// Constant: radius; Uniform: r_min; LogNormal: mean of the radius
  double a = 0.;
  /// Uniform: r_max; LogNormal: standard deviation of the radius
  double b = 0.;

  static RadiusLaw constant(const double radius);
  static RadiusLaw uniform(const double r_min, const double r_max);
  static RadiusLaw lognormal(const double mean, const double standard_deviation);
  double draw(PortableRandom& rng) const;
};

/**
 * @brief Bubble: sphere (disk in 2D) of given center and radius.
 */
template <int DIM>
struct Bubble {
  std::array<double, DIM> center{};
  double radius = 0.;
  /// Phase of the bubble (field eta_{b,phase} of Microstructure), e.g. gas bubbles and pores
  int phase = 0;
};

/**
 * @brief Sites where bubbles may be placed: discrete points (e.g. centers of the grain faces,
 * corners of the grains), drawn without replacement, and simplices (segments or triangles, e.g.
 * grain-boundary edges in 2D, triangles of the faces or triple lines in 3D), on which points are
 * drawn uniformly (probability proportional to the length or area).
 */
template <int DIM>
struct BubbleSites {
  std::vector<std::array<double, DIM>> points;
  std::vector<std::vector<std::array<double, DIM>>> simplices;
};

/**
 * @brief Placement of count bubbles on sites, with radii drawn from a law.
 */
template <int DIM>
struct BubblePlacement {
  BubbleSites<DIM> sites;
  int count = 0;
  RadiusLaw radius;
  /// Phase of the bubbles placed
  int phase = 0;
};

/**
 * @brief Mirror plane x_axis = position: each bubble placed is completed by its mirror image.
 */
struct MirrorPlane {
  int axis = 0;
  double position = 0.;
};

/**
 * @brief Options of Bubbles::place.
 */
template <int DIM>
struct PlacementOptions {
  /// Minimal gap between two bubbles: |c_i - c_j| >= r_i + r_j + gap (minimum image)
  double gap = 0.;
  /// Minimal distance of the centers to the non-periodic walls of the box (0: center in the box)
  double wall_distance = 0.;
  /// Mirror planes (e.g. symmetry planes of a half cell): every bubble with its mirror images
  std::vector<MirrorPlane> mirror_planes;
  /// Seed of the random numbers
  std::uint32_t rng_seed = 0;
};

/**
 * @brief Set of bubbles in a box, periodic or not: signed distance to the nearest bubble surface,
 * min_i (|x - c_i| - r_i) with the minimum image, negative inside the bubbles.
 *
 * The bubbles are given, read from a file, or placed on sites (Bubbles::place) without overlap
 * across the periodic boundaries. The placement is deterministic (PortableRandom): the same on
 * every MPI rank and on every platform. Each bubble belongs to a phase (0 .. nb_phases - 1, at
 * least one phase): the bubbles of all the phases are placed together, without overlap between
 * phases, and the signed distance may be restricted to one phase.
 */
template <int DIM>
class Bubbles {
 public:
  using Point = std::array<double, DIM>;

  Bubbles(const Box<DIM>& box, std::vector<Bubble<DIM>> bubbles);

  static Bubbles place(const Box<DIM>& box, const std::vector<BubblePlacement<DIM>>& placements,
                       const PlacementOptions<DIM>& options);
  static Bubbles from_file(const std::string& path, const Box<DIM>& box);
  static Bubbles from_external_csv(const std::string& path, const Box<DIM>& box);

  const Box<DIM>& box() const;
  const std::vector<Bubble<DIM>>& bubbles() const;
  int nb_phases() const;

  double signed_distance(const Point& x) const;
  template <class Vector>
    requires std::same_as<Vector, mfem::Vector>
  double signed_distance(const Vector& x) const;
  double signed_distance(const Point& x, const int phase) const;

  void write(const std::string& path) const;

 private:
  Box<DIM> box_;
  std::vector<Bubble<DIM>> bubbles_;
  int nb_phases_ = 1;
};

/**
 * @brief Initial fields of a polycrystal with bubbles, a partition of unity
 * (sum_g eta_g + sum_k eta_{b,k} = 1 everywhere): for a grain g and a bubble phase k, with the
 * profiles p(d) = 1/2 (1 + tanh(2 d / width)),
 *   eta_{b,k} = p(-d_k) / max(1, sum_l p(-d_l)),
 *   eta_g = (1 - sum_k eta_{b,k}) p(d_g) / sum_h p(d_h),
 * d_g being the signed distance to the boundary of the cells of g (Tessellation, positive in g)
 * and d_k the signed distance to the nearest bubble surface of the phase k (Bubbles, negative
 * inside). The normalization of the grains matters near the triple junctions (on a boundary
 * between two grains p(d_g) + p(d_h) = 1 already); the one of the bubbles only for overlapping
 * bubbles of different phases (e.g. read from files). width = 0 gives step profiles (1/2 on the
 * boundaries). The grains farther than 10 width from x are not evaluated (p < 1e-17).
 *
 * The mixture of values v_m in the matrix (the grains) and v_k in the bubbles of the phase k,
 *   v = (1 - sum_k eta_{b,k}) v_m + sum_k eta_{b,k} v_k,
 * gives the initial condition of another field with the same interfaces (e.g. a chemical
 * potential or a concentration).
 *
 * The fields are analytical, defined everywhere and periodic in the periodic directions: the
 * same on every MPI rank. The functions returned share the data of the microstructure, which may
 * be destroyed before them.
 */
template <int DIM>
class Microstructure {
 public:
  using Point = std::array<double, DIM>;

  Microstructure(Tessellation<DIM> tessellation, Bubbles<DIM> bubbles, const double width);

  int nb_grains() const;
  const Tessellation<DIM>& tessellation() const;
  const Bubbles<DIM>& bubbles() const;

  int nb_bubble_phases() const;

  double grain(const Point& x, const int g) const;
  double bubble(const Point& x, const int phase = 0) const;
  double mixture(const Point& x, const double matrix_value,
                 const std::vector<double>& phase_values) const;

  AnalyticalFunctions<DIM> grain_function(const int g) const;
  AnalyticalFunctions<DIM> bubble_function(const int phase = 0) const;
  AnalyticalFunctions<DIM> mixture_function(const double matrix_value,
                                            std::vector<double> phase_values) const;

 private:
  struct Data {
    Tessellation<DIM> tessellation;
    Bubbles<DIM> bubbles;
    double width;
  };
  std::shared_ptr<const Data> data_;

  static double profile(const double distance, const double width);
  static std::vector<double> bubble_fractions(const Data& data, const Point& x);
  static double matrix_fraction(const std::vector<double>& fractions);
  static std::vector<double> grain_fractions(const Data& data, const Point& x);
};

#include "PreProcessing/Microstructure.tpp"
