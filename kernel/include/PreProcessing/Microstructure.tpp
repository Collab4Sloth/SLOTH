/**
 * @file Microstructure.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Microstructure generator: implementation (see Microstructure.hpp)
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

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <memory>
#include <numbers>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "PreProcessing/Microstructure.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

////////////////////////////////////////////////////////////////////////////////////////////////////
// PortableRandom
////////////////////////////////////////////////////////////////////////////////////////////////////

/**
 * @brief Construct a new PortableRandom object
 *
 * @param seed Seed of the Mersenne Twister engine (std::mt19937)
 */
inline PortableRandom::PortableRandom(const std::uint32_t seed) : engine_(seed) {}

/**
 * @brief Uniform number in [0, 1), built from two numbers of the engine as genrand_res53 of the
 * reference implementation (53-bit resolution)
 *
 * @return double Uniform number in [0, 1)
 */
inline double PortableRandom::uniform() {
  const std::uint64_t a = this->engine_() >> 5;
  const std::uint64_t b = this->engine_() >> 6;
  return (static_cast<double>(a) * 67108864. + static_cast<double>(b)) * (1. / 9007199254740992.);
}

/**
 * @brief Uniform number in [a, b)
 *
 * @param a Lower bound
 * @param b Upper bound
 * @return double Uniform number in [a, b)
 */
inline double PortableRandom::uniform(const double a, const double b) {
  return a + (b - a) * this->uniform();
}

/**
 * @brief Standard normal number by the Box-Muller transform (the second value is not kept, so
 * that each call uses exactly two uniform numbers)
 *
 * @return double Standard normal number
 */
inline double PortableRandom::normal() {
  const double u1 = 1. - this->uniform();  // in (0, 1]: log(u1) finite
  const double u2 = this->uniform();
  return std::sqrt(-2. * std::log(u1)) * std::cos(2. * std::numbers::pi * u2);
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// Box
////////////////////////////////////////////////////////////////////////////////////////////////////

/**
 * @brief
 *
 * @tparam DIM
 * @param a
 * @param b
 * @return Box<DIM>::Point
 */
/**
 * @brief Difference a - b, brought back to [-L/2, L/2] in the periodic directions (minimum image)
 *
 * @tparam DIM Spatial dimension
 * @param a Point
 * @param b Point
 * @return Point Difference a - b
 */
template <int DIM>
typename Box<DIM>::Point Box<DIM>::difference(const Point& a, const Point& b) const {
  Point d;
  for (int k = 0; k < DIM; ++k) {
    d[k] = a[k] - b[k];
    if (this->periodic[k]) d[k] -= this->length[k] * std::round(d[k] / this->length[k]);
  }
  return d;
}

/**
 * @brief
 *
 * @tparam DIM
 * @param a
 * @return Box<DIM>::Point
 */
/**
 * @brief Point brought back into [origin, origin + length) in the periodic directions (unchanged
 * in the other directions)
 *
 * @tparam DIM Spatial dimension
 * @param a Point
 * @return Point Point in the box
 */
template <int DIM>
typename Box<DIM>::Point Box<DIM>::wrap(const Point& a) const {
  Point w = a;
  for (int k = 0; k < DIM; ++k) {
    if (!this->periodic[k]) continue;
    const double shifted = a[k] - this->origin[k];
    w[k] = this->origin[k] + shifted - this->length[k] * std::floor(shifted / this->length[k]);
    // Rounding may give exactly origin + length
    if (w[k] >= this->origin[k] + this->length[k]) w[k] = this->origin[k];
  }
  return w;
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// Reading of the files of spheres
////////////////////////////////////////////////////////////////////////////////////////////////////

namespace microstructure_detail {
/**
 * @brief Spheres of a CSV file of Merope (printCSV): first line, the box lengths (checked against
 * the box); then one sphere per line, "x , y , z , r , phase" (z = 0 in 2D; phase 0 if absent),
 * coordinates relative to the box origin. Separators: commas or spaces.
 *
 * @tparam DIM Spatial dimension
 * @param path CSV file
 * @param box Box of the spheres
 * @return std::vector<Bubble<DIM>> Centers, radii and phases of the spheres
 */
template <int DIM>
std::vector<Bubble<DIM>> read_merope_csv(const std::string& path, const Box<DIM>& box) {
  std::ifstream in(path);
  MFEM_VERIFY(in, "Microstructure: cannot open the Merope file " << path << ".");
  std::vector<Bubble<DIM>> spheres;
  std::string line;
  int line_number = 0;
  bool header = true;
  while (std::getline(in, line)) {
    ++line_number;
    std::ranges::replace(line, ',', ' ');
    if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
    std::istringstream iss(line);
    if (header) {
      // Box lengths: must be those of the box
      for (int k = 0; k < DIM; ++k) {
        double length = 0.;
        iss >> length;
        MFEM_VERIFY(!iss.fail(), "Microstructure: cannot read the box lengths in " << path << ".");
        MFEM_VERIFY(std::abs(length - box.length[k]) <= 1.e-9 * box.length[k],
                    "Microstructure: box length " << length << " of " << path << " different from "
                                                  << box.length[k] << ".");
      }
      header = false;
      continue;
    }
    // x y z r [phase]: three coordinates in 2D too (z = 0)
    std::array<double, 3> coordinates{};
    double radius = 0.;
    for (auto& c : coordinates) iss >> c;
    iss >> radius;
    MFEM_VERIFY(!iss.fail(),
                "Microstructure: cannot read line " << line_number << " of " << path << ".");
    Bubble<DIM> sphere;
    for (int k = 0; k < DIM; ++k) sphere.center[k] = box.origin[k] + coordinates[k];
    sphere.radius = radius;
    int phase = 0;
    if (iss >> phase) sphere.phase = phase;
    spheres.push_back(sphere);
  }
  return spheres;
}

/**
 * @brief Point of the first DIM coordinates of x
 *
 * @tparam DIM Spatial dimension
 * @param x Coordinates (at least DIM)
 * @return std::array<double, DIM> Point
 */
template <int DIM>
std::array<double, DIM> to_point(const mfem::Vector& x) {
  MFEM_VERIFY(x.Size() >= DIM,
              "Microstructure: point of dimension " << x.Size() << " < " << DIM << ".");
  std::array<double, DIM> p;
  for (int k = 0; k < DIM; ++k) p[k] = x[k];
  return p;
}
}  // namespace microstructure_detail

////////////////////////////////////////////////////////////////////////////////////////////////////
// Tessellation
////////////////////////////////////////////////////////////////////////////////////////////////////

/**
 * @brief Construct a new Tessellation object. The seeds are brought back into the box in the
 * periodic directions; the grains must be numbered 0 .. nb_grains - 1, each with at least one seed.
 *
 * @tparam DIM Spatial dimension
 * @param box Box, periodic or not in each direction
 * @param seeds Seeds of the cells
 */
template <int DIM>
Tessellation<DIM>::Tessellation(const Box<DIM>& box, std::vector<Seed<DIM>> seeds)
    : box_(box), seeds_(std::move(seeds)) {
  MFEM_VERIFY(!this->seeds_.empty(), "Tessellation: no seed.");
  for (int k = 0; k < DIM; ++k) {
    MFEM_VERIFY(this->box_.length[k] > 0., "Tessellation: box length " << k << " not positive.");
  }
  int max_grain = -1;
  for (auto& seed : this->seeds_) {
    MFEM_VERIFY(seed.grain >= 0, "Tessellation: negative grain index.");
    seed.position = this->box_.wrap(seed.position);
    max_grain = std::max(max_grain, seed.grain);
  }
  this->nb_grains_ = max_grain + 1;
  std::vector<bool> used(static_cast<std::size_t>(this->nb_grains_), false);
  for (const auto& seed : this->seeds_) used[static_cast<std::size_t>(seed.grain)] = true;
  MFEM_VERIFY(std::ranges::all_of(used, [](const bool u) { return u; }),
              "Tessellation: the grains must be numbered 0 .. nb_grains - 1, each with a seed.");

  // Offsets of the periodic images: {-1, 0, 1} in the periodic directions, {0} otherwise
  this->image_offsets_.assign(1, Point{});
  for (int k = 0; k < DIM; ++k) {
    if (!this->box_.periodic[k]) continue;
    std::vector<Point> offsets;
    for (const auto& offset : this->image_offsets_) {
      for (const int shift : {-1, 0, 1}) {
        Point o = offset;
        o[k] = shift * this->box_.length[k];
        offsets.push_back(o);
      }
    }
    this->image_offsets_ = std::move(offsets);
  }
}

/**
 * @brief
 *
 * @tparam DIM
 * @param path
 * @param box
 * @param with_radius
 * @return Tessellation<DIM>
 */
/**
 * @brief Seeds read from a text file: one seed per line, DIM coordinates, then the radius of the
 * generating sphere if with_radius (Laguerre weight r^2). Other columns are ignored (e.g. z in 2D),
 * empty lines and lines starting with '#' skipped. Grain = index of the seed.
 *
 * @tparam DIM Spatial dimension
 * @param path Seed file
 * @param box Box of the tessellation
 * @param with_radius Radius of the generating sphere after the coordinates
 * @return Tessellation Tessellation of the box
 */
template <int DIM>
Tessellation<DIM> Tessellation<DIM>::from_file(const std::string& path, const Box<DIM>& box,
                                               const bool with_radius) {
  std::ifstream in(path);
  MFEM_VERIFY(in, "Tessellation: cannot open the seed file " << path << ".");
  std::vector<Seed<DIM>> seeds;
  std::string line;
  int line_number = 0;
  while (std::getline(in, line)) {
    ++line_number;
    const auto first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos || line[first] == '#') continue;
    std::istringstream iss(line);
    Seed<DIM> seed;
    for (int k = 0; k < DIM; ++k) iss >> seed.position[k];
    double radius = 0.;
    if (with_radius) iss >> radius;
    MFEM_VERIFY(!iss.fail(),
                "Tessellation: cannot read line " << line_number << " of " << path << ".");
    seed.weight = radius * radius;
    seed.grain = static_cast<int>(seeds.size());
    seeds.push_back(seed);
  }
  return Tessellation(box, std::move(seeds));
}

/**
 * @brief
 *
 * @tparam DIM
 * @param path
 * @param box
 * @return Tessellation<DIM>
 */
/**
 * @brief Spheres of a CSV file of Merope (printCSV): first line, the box lengths (checked against
 * the box); then one sphere per line, "x , y , z , r , phase" (z = 0 in 2D), coordinates relative
 * to the box origin. Separators: commas or spaces. Laguerre weight r^2, grain = index of the
 * sphere.
 *
 * @tparam DIM Spatial dimension
 * @param path CSV file
 * @param box Box of the tessellation
 * @return Tessellation Tessellation of the box
 */
template <int DIM>
Tessellation<DIM> Tessellation<DIM>::from_merope_csv(const std::string& path, const Box<DIM>& box) {
  std::vector<Seed<DIM>> seeds;
  for (const auto& sphere : microstructure_detail::read_merope_csv(path, box)) {
    seeds.push_back({sphere.center, sphere.radius * sphere.radius, static_cast<int>(seeds.size())});
  }
  return Tessellation(box, std::move(seeds));
}

/**
 * @brief Random seeds (Voronoi), uniform in the box, at least min_distance apart with the minimum
 * image (dart throwing, at most 1000 attempts per seed). Same seeds on every platform
 * (PortableRandom).
 *
 * @tparam DIM Spatial dimension
 * @param box Box of the tessellation
 * @param nb_seeds Number of seeds
 * @param rng_seed Seed of the random numbers
 * @param min_distance Minimal distance between two seeds
 * @return Tessellation Tessellation of the box
 */
template <int DIM>
Tessellation<DIM> Tessellation<DIM>::random(const Box<DIM>& box, const int nb_seeds,
                                            const std::uint32_t rng_seed,
                                            const double min_distance) {
  MFEM_VERIFY(nb_seeds > 0, "Tessellation: the number of seeds must be positive.");
  PortableRandom rng(rng_seed);
  std::vector<Seed<DIM>> seeds;
  const std::int64_t max_attempts = 1000 * static_cast<std::int64_t>(nb_seeds);
  std::int64_t attempts = 0;
  while (static_cast<int>(seeds.size()) < nb_seeds) {
    MFEM_VERIFY(++attempts <= max_attempts, "Tessellation: cannot place "
                                                << nb_seeds << " seeds " << min_distance
                                                << " apart; reduce the number or the distance.");
    Seed<DIM> seed;
    for (int k = 0; k < DIM; ++k) {
      seed.position[k] = box.origin[k] + box.length[k] * rng.uniform();
    }
    const bool too_close = std::ranges::any_of(seeds, [&](const Seed<DIM>& other) {
      const Point d = box.difference(seed.position, other.position);
      double d2 = 0.;
      for (const double c : d) d2 += c * c;
      return d2 < min_distance * min_distance;
    });
    if (too_close) continue;
    seed.grain = static_cast<int>(seeds.size());
    seeds.push_back(seed);
  }
  return Tessellation(box, std::move(seeds));
}

/**
 * @brief
 *
 * @tparam DIM
 * @param x
 * @param i
 * @return double
 */
/**
 * @brief Box of the tessellation
 *
 * @tparam DIM Spatial dimension
 * @return const Box<DIM>& Box
 */
template <int DIM>
const Box<DIM>& Tessellation<DIM>::box() const {
  return this->box_;
}

/**
 * @brief Seeds of the tessellation (brought back into the box)
 *
 * @tparam DIM Spatial dimension
 * @return const std::vector<Seed<DIM>>& Seeds
 */
template <int DIM>
const std::vector<Seed<DIM>>& Tessellation<DIM>::seeds() const {
  return this->seeds_;
}

/**
 * @brief Number of grains
 *
 * @tparam DIM Spatial dimension
 * @return int Number of grains
 */
template <int DIM>
int Tessellation<DIM>::nb_grains() const {
  return this->nb_grains_;
}

/**
 * @brief Power of x with respect to the seed i, |x - s_i|^2 - w_i (minimum image)
 *
 * @tparam DIM Spatial dimension
 * @param x Point
 * @param i Index of the seed
 * @return double Power
 */
template <int DIM>
double Tessellation<DIM>::power(const Point& x, const int i) const {
  const auto& seed = this->seeds_[static_cast<std::size_t>(i)];
  const Point d = this->box_.difference(x, seed.position);
  double d2 = 0.;
  for (const double c : d) d2 += c * c;
  return d2 - seed.weight;
}

/**
 * @brief
 *
 * @tparam DIM
 * @param x
 * @return int
 */
/**
 * @brief Seed of smallest power at x, i.e. the cell containing x
 *
 * @tparam DIM Spatial dimension
 * @param x Point
 * @return int Index of the seed
 */
template <int DIM>
int Tessellation<DIM>::nearest_seed(const Point& x) const {
  int nearest = 0;
  double smallest = std::numeric_limits<double>::infinity();
  for (int i = 0; i < static_cast<int>(this->seeds_.size()); ++i) {
    const double p = this->power(x, i);
    if (p < smallest) {
      smallest = p;
      nearest = i;
    }
  }
  return nearest;
}

/**
 * @brief
 *
 * @tparam DIM
 * @param x
 * @param grain
 * @return int
 */
/**
 * @brief Seed of the grain of smallest power at x
 *
 * @tparam DIM Spatial dimension
 * @param x Point
 * @param grain Grain
 * @return int Index of the seed
 */
template <int DIM>
int Tessellation<DIM>::nearest_seed_of_grain(const Point& x, const int grain) const {
  int nearest = -1;
  double smallest = std::numeric_limits<double>::infinity();
  for (int i = 0; i < static_cast<int>(this->seeds_.size()); ++i) {
    if (this->seeds_[static_cast<std::size_t>(i)].grain != grain) continue;
    const double p = this->power(x, i);
    if (p < smallest) {
      smallest = p;
      nearest = i;
    }
  }
  return nearest;
}

/**
 * @brief Signed distance of x to the boundary of the cells of the grain, positive in the grain:
 * minimum over the seeds of the other grains (and their periodic images) of the signed distance
 * to the plane of equal power with the seed of the grain of smallest power at x (see the class).
 *
 * @tparam DIM Spatial dimension
 * @param x Point
 * @param grain Grain
 * @return double Signed distance (+infinity if there is only one grain)
 */
template <int DIM>
double Tessellation<DIM>::signed_distance(const Point& x, const int grain) const {
  MFEM_VERIFY(grain >= 0 && grain < this->nb_grains_,
              "Tessellation: grain " << grain << " out of range.");
  const int own = this->nearest_seed_of_grain(x, grain);
  const auto& s_i = this->seeds_[static_cast<std::size_t>(own)];
  // x relative to s_i (minimum image)
  const Point y = this->box_.difference(x, s_i.position);
  double y2 = 0.;
  for (const double c : y) y2 += c * c;
  const double power_i = y2 - s_i.weight;

  double distance = std::numeric_limits<double>::infinity();
  for (const auto& s_j : this->seeds_) {
    if (s_j.grain == grain) continue;
    const Point t0 = this->box_.difference(s_j.position, s_i.position);
    for (const auto& offset : this->image_offsets_) {
      double t2 = 0.;
      double yt2 = 0.;  // |y - t|^2
      for (int k = 0; k < DIM; ++k) {
        const double t = t0[k] + offset[k];
        t2 += t * t;
        yt2 += (y[k] - t) * (y[k] - t);
      }
      if (t2 == 0.) continue;  // coincident seeds
      const double power_j = yt2 - s_j.weight;
      distance = std::min(distance, (power_j - power_i) / (2. * std::sqrt(t2)));
    }
  }
  return distance;
}

/**
 * @brief Signed distances of x to the boundaries of all the grains (see signed_distance). A grain
 * whose distance is surely below -cutoff is not evaluated and gets -infinity: the plane between
 * its seed of smallest power and the seed of smallest power of all (another grain) is one of the
 * planes of the minimum, hence an upper bound of its distance.
 *
 * @tparam DIM Spatial dimension
 * @param x Point
 * @param cutoff Non-negative cutoff
 * @return std::vector<double> Signed distance of each grain (-infinity beyond the cutoff)
 */
template <int DIM>
std::vector<double> Tessellation<DIM>::signed_distances(const Point& x, const double cutoff) const {
  MFEM_VERIFY(cutoff >= 0., "Tessellation: negative cutoff.");
  const double infinity = std::numeric_limits<double>::infinity();
  const auto nb_grains = static_cast<std::size_t>(this->nb_grains_);
  // Seed of smallest power of each grain, and of all the seeds (same choice as
  // nearest_seed_of_grain: first seed of smallest power)
  std::vector<int> own(nb_grains, -1);
  std::vector<double> own_power(nb_grains, infinity);
  int nearest = -1;
  double smallest = infinity;
  for (int i = 0; i < static_cast<int>(this->seeds_.size()); ++i) {
    const auto g = static_cast<std::size_t>(this->seeds_[static_cast<std::size_t>(i)].grain);
    const double p = this->power(x, i);
    if (p < own_power[g]) {
      own_power[g] = p;
      own[g] = i;
    }
    if (p < smallest) {
      smallest = p;
      nearest = i;
    }
  }
  const auto& s_n = this->seeds_[static_cast<std::size_t>(nearest)];

  std::vector<double> distances(nb_grains, -infinity);
  for (std::size_t g = 0; g < nb_grains; ++g) {
    if (static_cast<int>(g) != s_n.grain) {
      // Upper bound: plane of equal power between the seed of g and s_n (image of offset 0)
      const auto& s_i = this->seeds_[static_cast<std::size_t>(own[g])];
      const Point y = this->box_.difference(x, s_i.position);
      const Point t = this->box_.difference(s_n.position, s_i.position);
      double y2 = 0., t2 = 0., yt2 = 0.;
      for (int k = 0; k < DIM; ++k) {
        y2 += y[k] * y[k];
        t2 += t[k] * t[k];
        yt2 += (y[k] - t[k]) * (y[k] - t[k]);
      }
      if (t2 > 0. &&
          ((yt2 - s_n.weight) - (y2 - s_i.weight)) / (2. * std::sqrt(t2)) < -cutoff) {
        continue;
      }
    }
    distances[g] = this->signed_distance(x, static_cast<int>(g));
  }
  return distances;
}

/**
 * @brief Point of the first DIM coordinates of x
 *
 * @tparam DIM Spatial dimension
 * @param x Coordinates (at least DIM)
 * @return Point Point
 */
template <int DIM>
typename Tessellation<DIM>::Point Tessellation<DIM>::to_point(const mfem::Vector& x) {
  MFEM_VERIFY(x.Size() >= DIM,
              "Tessellation: point of dimension " << x.Size() << " < " << DIM << ".");
  Point p;
  for (int k = 0; k < DIM; ++k) p[k] = x[k];
  return p;
}

/**
 * @brief
 *
 * @tparam DIM
 * @param x
 * @param grain
 * @return double
 */
/**
 * @brief Signed distance of x to the boundary of the cells of the grain (see the Point overload)
 *
 * @tparam DIM Spatial dimension
 * @param x Coordinates (at least DIM)
 * @param grain Grain
 * @return double Signed distance
 */
template <int DIM>
double Tessellation<DIM>::signed_distance(const mfem::Vector& x, const int grain) const {
  return this->signed_distance(to_point(x), grain);
}

/**
 * @brief
 *
 * @tparam DIM
 * @param path
 */
/**
 * @brief Seeds written one per line, "x y [z] radius grain" (17 digits), readable by from_file
 * with with_radius (the grain column is then ignored) and by scripts/plot_microstructure.py
 *
 * @tparam DIM Spatial dimension
 * @param path Output file
 */
template <int DIM>
void Tessellation<DIM>::write(const std::string& path) const {
  std::ofstream out(path);
  MFEM_VERIFY(out, "Tessellation: cannot write " << path << ".");
  out << "# " << DIM << "D tessellation, " << this->seeds_.size() << " seeds, " << this->nb_grains_
      << " grains: x y" << (DIM == 3 ? " z" : "") << " radius grain\n";
  out << std::setprecision(17);
  for (const auto& seed : this->seeds_) {
    for (int k = 0; k < DIM; ++k) out << seed.position[k] << " ";
    out << std::sqrt(std::max(seed.weight, 0.)) << " " << seed.grain << "\n";
  }
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// RadiusLaw
////////////////////////////////////////////////////////////////////////////////////////////////////

/**
 * @brief Constant radius
 *
 * @param radius Radius
 * @return RadiusLaw Law
 */
inline RadiusLaw RadiusLaw::constant(const double radius) {
  MFEM_VERIFY(radius > 0., "RadiusLaw: the radius must be positive.");
  return RadiusLaw{Type::Constant, radius, 0.};
}

/**
 * @brief Radius uniform in [r_min, r_max)
 *
 * @param r_min Smallest radius
 * @param r_max Largest radius
 * @return RadiusLaw Law
 */
inline RadiusLaw RadiusLaw::uniform(const double r_min, const double r_max) {
  MFEM_VERIFY(r_min > 0. && r_max >= r_min, "RadiusLaw: 0 < r_min <= r_max expected.");
  return RadiusLaw{Type::Uniform, r_min, r_max};
}

/**
 * @brief Lognormal radius of given mean and standard deviation
 *
 * @param mean Mean of the radius
 * @param standard_deviation Standard deviation of the radius
 * @return RadiusLaw Law
 */
inline RadiusLaw RadiusLaw::lognormal(const double mean, const double standard_deviation) {
  MFEM_VERIFY(mean > 0. && standard_deviation >= 0.,
              "RadiusLaw: positive mean and non-negative standard deviation expected.");
  return RadiusLaw{Type::LogNormal, mean, standard_deviation};
}

/**
 * @brief Radius drawn from the law. Lognormal: r = exp(mu + sigma z), z standard normal, with
 * sigma^2 = ln(1 + (s/m)^2) and mu = ln(m) - sigma^2 / 2 for the mean m and the standard
 * deviation s of r.
 *
 * @param rng Random numbers
 * @return double Radius
 */
inline double RadiusLaw::draw(PortableRandom& rng) const {
  switch (this->type) {
    case Type::Constant:
      return this->a;
    case Type::Uniform:
      return rng.uniform(this->a, this->b);
    case Type::LogNormal: {
      const double sigma2 = std::log(1. + (this->b / this->a) * (this->b / this->a));
      const double mu = std::log(this->a) - 0.5 * sigma2;
      return std::exp(mu + std::sqrt(sigma2) * rng.normal());
    }
  }
  return this->a;
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// Bubbles
////////////////////////////////////////////////////////////////////////////////////////////////////

/**
 * @brief Construct a new Bubbles object. The centers are brought back into the box in the
 * periodic directions. Number of phases: largest phase + 1, at least 1 (also without bubble).
 *
 * @tparam DIM Spatial dimension
 * @param box Box, periodic or not in each direction
 * @param bubbles Bubbles (positive radii, non-negative phases)
 */
template <int DIM>
Bubbles<DIM>::Bubbles(const Box<DIM>& box, std::vector<Bubble<DIM>> bubbles)
    : box_(box), bubbles_(std::move(bubbles)) {
  for (auto& bubble : this->bubbles_) {
    MFEM_VERIFY(bubble.radius > 0., "Bubbles: the radii must be positive.");
    MFEM_VERIFY(bubble.phase >= 0, "Bubbles: the phases must be non-negative.");
    bubble.center = this->box_.wrap(bubble.center);
    this->nb_phases_ = std::max(this->nb_phases_, bubble.phase + 1);
  }
}

/**
 * @brief Bubbles placed on sites, placement after placement, without overlap across the periodic
 * boundaries: |c_i - c_j| >= r_i + r_j + gap (minimum image).
 *
 * For each placement, the count radii are drawn first and placed in decreasing order (as the
 * random sequential adsorption). A placement has either discrete sites, tried in a random order
 * and used at most once, or simplices, on which up to 1000 positions per bubble are drawn
 * (simplex with a probability proportional to its length or area, then uniform point in it).
 * With mirror planes, each bubble comes with its mirror images (all the combinations of the
 * planes): a center on a plane gives one bubble, a center whose image overlaps it is rejected.
 * count is the number of bubbles drawn, the images not included. The bubbles of all the
 * placements (and phases) avoid each other. In the non-periodic directions,
 * the centers stay at wall_distance from the walls. Throws if a placement cannot be completed.
 *
 * @tparam DIM Spatial dimension
 * @param box Box of the bubbles
 * @param placements Sites, numbers and radius laws
 * @param options Gap, distance to the walls, mirror planes, seed of the random numbers
 * @return Bubbles Bubbles placed
 */
template <int DIM>
Bubbles<DIM> Bubbles<DIM>::place(const Box<DIM>& box,
                                 const std::vector<BubblePlacement<DIM>>& placements,
                                 const PlacementOptions<DIM>& options) {
  for (const auto& plane : options.mirror_planes) {
    MFEM_VERIFY(plane.axis >= 0 && plane.axis < DIM, "Bubbles: mirror plane axis out of range.");
  }
  PortableRandom rng(options.rng_seed);
  std::vector<Bubble<DIM>> placed;
  double box_size = 0.;
  for (const double l : box.length) box_size = std::max(box_size, l);
  const double tolerance = 1.e-9 * box_size;

  const auto distance = [&box](const Point& a, const Point& b) {
    const Point d = box.difference(a, b);
    double d2 = 0.;
    for (const double c : d) d2 += c * c;
    return std::sqrt(d2);
  };
  // Center and its mirror images (closure over the planes), without duplicates
  const auto images = [&](const Point& center) {
    std::vector<Point> group{center};
    for (const auto& plane : options.mirror_planes) {
      const std::size_t size = group.size();
      for (std::size_t i = 0; i < size; ++i) {
        Point image = group[i];
        image[plane.axis] = 2. * plane.position - image[plane.axis];
        const bool known = std::ranges::any_of(
            group, [&](const Point& other) { return distance(image, other) <= tolerance; });
        if (!known) group.push_back(image);
      }
    }
    return group;
  };
  // A group of bubbles of radius r fits: walls, other bubbles, and the group itself
  const auto fits = [&](const std::vector<Point>& group, const double r) {
    for (std::size_t i = 0; i < group.size(); ++i) {
      for (int k = 0; k < DIM; ++k) {
        if (box.periodic[k]) continue;
        if (group[i][k] < box.origin[k] + options.wall_distance ||
            group[i][k] > box.origin[k] + box.length[k] - options.wall_distance) {
          return false;
        }
      }
      for (const auto& other : placed) {
        if (distance(group[i], other.center) < r + other.radius + options.gap) return false;
      }
      for (std::size_t j = 0; j < i; ++j) {
        if (distance(group[i], group[j]) < 2. * r + options.gap) return false;
      }
    }
    return true;
  };
  const auto add = [&](const std::vector<Point>& group, const double r, const int phase) {
    for (const auto& center : group) placed.push_back({center, r, phase});
  };

  for (const auto& placement : placements) {
    const auto& sites = placement.sites;
    MFEM_VERIFY(placement.count >= 0, "Bubbles: negative number of bubbles.");
    MFEM_VERIFY(placement.phase >= 0, "Bubbles: negative phase.");
    if (placement.count == 0) continue;
    MFEM_VERIFY(sites.points.empty() != sites.simplices.empty(),
                "Bubbles: a placement needs either points or simplices.");
    std::vector<double> radii;
    for (int n = 0; n < placement.count; ++n) radii.push_back(placement.radius.draw(rng));
    std::ranges::sort(radii, std::greater<>());

    if (!sites.points.empty()) {
      // Discrete sites in a random order (Fisher-Yates), each used at most once
      std::vector<std::size_t> order(sites.points.size());
      for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
      for (std::size_t i = order.size(); i > 1; --i) {
        const auto j =
            std::min(static_cast<std::size_t>(rng.uniform() * static_cast<double>(i)), i - 1);
        std::swap(order[i - 1], order[j]);
      }
      for (const double r : radii) {
        const auto site = std::ranges::find_if(
            order, [&](const std::size_t i) { return fits(images(sites.points[i]), r); });
        MFEM_VERIFY(site != order.end(), "Bubbles: cannot place "
                                             << placement.count << " bubbles on "
                                             << sites.points.size() << " sites without overlap.");
        add(images(sites.points[*site]), r, placement.phase);
        order.erase(site);
      }
      continue;
    }

    // Simplices: cumulative measures (length or area)
    std::vector<double> cumulative;
    double total = 0.;
    for (const auto& simplex : sites.simplices) {
      MFEM_VERIFY(simplex.size() == 2 || simplex.size() == 3,
                  "Bubbles: the simplices must be segments or triangles.");
      Point u, v;
      double uu = 0., vv = 0., uv = 0.;
      for (int k = 0; k < DIM; ++k) {
        u[k] = simplex[1][k] - simplex[0][k];
        v[k] = simplex.size() == 3 ? simplex[2][k] - simplex[0][k] : 0.;
        uu += u[k] * u[k];
        vv += v[k] * v[k];
        uv += u[k] * v[k];
      }
      total +=
          simplex.size() == 2 ? std::sqrt(uu) : 0.5 * std::sqrt(std::max(uu * vv - uv * uv, 0.));
      cumulative.push_back(total);
    }
    MFEM_VERIFY(total > 0., "Bubbles: the simplices have no length or area.");
    for (const double r : radii) {
      bool done = false;
      for (int attempt = 0; attempt < 1000 && !done; ++attempt) {
        const double target = total * rng.uniform();
        const auto it = std::ranges::upper_bound(cumulative, target);
        const auto& simplex = sites.simplices[std::min(
            static_cast<std::size_t>(it - cumulative.begin()), sites.simplices.size() - 1)];
        Point center;
        if (simplex.size() == 2) {
          const double t = rng.uniform();
          for (int k = 0; k < DIM; ++k) {
            center[k] = simplex[0][k] + t * (simplex[1][k] - simplex[0][k]);
          }
        } else {
          const double s = std::sqrt(rng.uniform());
          const double t = rng.uniform();
          for (int k = 0; k < DIM; ++k) {
            center[k] =
                (1. - s) * simplex[0][k] + s * (1. - t) * simplex[1][k] + s * t * simplex[2][k];
          }
        }
        const auto group = images(center);
        if (fits(group, r)) {
          add(group, r, placement.phase);
          done = true;
        }
      }
      MFEM_VERIFY(done, "Bubbles: cannot place " << placement.count
                                                 << " bubbles on the simplices without overlap; "
                                                 << "reduce their number, radius or gap.");
    }
  }
  return Bubbles(box, std::move(placed));
}

/**
 * @brief Bubbles read from a text file: one bubble per line, DIM coordinates, the radius, then
 * the phase if present (0 otherwise); other columns ignored, empty lines and lines starting with
 * '#' skipped
 *
 * @tparam DIM Spatial dimension
 * @param path Bubble file
 * @param box Box of the bubbles
 * @return Bubbles Bubbles read
 */
template <int DIM>
Bubbles<DIM> Bubbles<DIM>::from_file(const std::string& path, const Box<DIM>& box) {
  std::ifstream in(path);
  MFEM_VERIFY(in, "Bubbles: cannot open the bubble file " << path << ".");
  std::vector<Bubble<DIM>> bubbles;
  std::string line;
  int line_number = 0;
  while (std::getline(in, line)) {
    ++line_number;
    const auto first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos || line[first] == '#') continue;
    std::istringstream iss(line);
    Bubble<DIM> bubble;
    for (int k = 0; k < DIM; ++k) iss >> bubble.center[k];
    iss >> bubble.radius;
    MFEM_VERIFY(!iss.fail(), "Bubbles: cannot read line " << line_number << " of " << path << ".");
    int phase = 0;
    if (iss >> phase) bubble.phase = phase;
    bubbles.push_back(bubble);
  }
  return Bubbles(box, std::move(bubbles));
}

/**
 * @brief Bubbles of a CSV file of Merope (printCSV), e.g. intragranular bubbles of a sphere
 * packing; the phase column of the file gives the phase of the bubbles
 *
 * @tparam DIM Spatial dimension
 * @param path CSV file
 * @param box Box of the bubbles
 * @return Bubbles Bubbles read
 */
template <int DIM>
Bubbles<DIM> Bubbles<DIM>::from_merope_csv(const std::string& path, const Box<DIM>& box) {
  return Bubbles(box, microstructure_detail::read_merope_csv(path, box));
}

/**
 * @brief Box of the bubbles
 *
 * @tparam DIM Spatial dimension
 * @return const Box<DIM>& Box
 */
template <int DIM>
const Box<DIM>& Bubbles<DIM>::box() const {
  return this->box_;
}

/**
 * @brief Bubbles (centers brought back into the box)
 *
 * @tparam DIM Spatial dimension
 * @return const std::vector<Bubble<DIM>>& Bubbles
 */
template <int DIM>
const std::vector<Bubble<DIM>>& Bubbles<DIM>::bubbles() const {
  return this->bubbles_;
}

/**
 * @brief Number of phases of bubbles: largest phase + 1, at least 1
 *
 * @tparam DIM Spatial dimension
 * @return int Number of phases
 */
template <int DIM>
int Bubbles<DIM>::nb_phases() const {
  return this->nb_phases_;
}

/**
 * @brief Signed distance of x to the nearest bubble surface, min_i (|x - c_i| - r_i) with the
 * minimum image: negative inside the bubbles
 *
 * @tparam DIM Spatial dimension
 * @param x Point
 * @return double Signed distance (+infinity without bubble)
 */
template <int DIM>
double Bubbles<DIM>::signed_distance(const Point& x) const {
  double distance = std::numeric_limits<double>::infinity();
  for (const auto& bubble : this->bubbles_) {
    const Point d = this->box_.difference(x, bubble.center);
    double d2 = 0.;
    for (const double c : d) d2 += c * c;
    distance = std::min(distance, std::sqrt(d2) - bubble.radius);
  }
  return distance;
}

/**
 * @brief Signed distance of x to the nearest bubble surface (see the Point overload)
 *
 * @tparam DIM Spatial dimension
 * @param x Coordinates (at least DIM)
 * @return double Signed distance
 */
template <int DIM>
double Bubbles<DIM>::signed_distance(const mfem::Vector& x) const {
  return this->signed_distance(microstructure_detail::to_point<DIM>(x));
}

/**
 * @brief Signed distance of x to the nearest bubble surface of the phase (see the Point overload)
 *
 * @tparam DIM Spatial dimension
 * @param x Point
 * @param phase Phase of the bubbles
 * @return double Signed distance (+infinity without bubble of the phase)
 */
template <int DIM>
double Bubbles<DIM>::signed_distance(const Point& x, const int phase) const {
  MFEM_VERIFY(phase >= 0 && phase < this->nb_phases_,
              "Bubbles: phase " << phase << " out of range.");
  double distance = std::numeric_limits<double>::infinity();
  for (const auto& bubble : this->bubbles_) {
    if (bubble.phase != phase) continue;
    const Point d = this->box_.difference(x, bubble.center);
    double d2 = 0.;
    for (const double c : d) d2 += c * c;
    distance = std::min(distance, std::sqrt(d2) - bubble.radius);
  }
  return distance;
}

/**
 * @brief Bubbles written one per line, "x y [z] radius phase" (17 digits), readable by from_file
 * and by scripts/plot_microstructure.py (--bubbles)
 *
 * @tparam DIM Spatial dimension
 * @param path Output file
 */
template <int DIM>
void Bubbles<DIM>::write(const std::string& path) const {
  std::ofstream out(path);
  MFEM_VERIFY(out, "Bubbles: cannot write " << path << ".");
  out << "# " << DIM << "D bubbles, " << this->bubbles_.size() << " bubbles: x y"
      << (DIM == 3 ? " z" : "") << " radius phase\n";
  out << std::setprecision(17);
  for (const auto& bubble : this->bubbles_) {
    for (int k = 0; k < DIM; ++k) out << bubble.center[k] << " ";
    out << bubble.radius << " " << bubble.phase << "\n";
  }
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// Microstructure
////////////////////////////////////////////////////////////////////////////////////////////////////

/**
 * @brief Construct a new Microstructure object
 *
 * @tparam DIM Spatial dimension
 * @param tessellation Grains
 * @param bubbles Bubbles (possibly none)
 * @param width Width of the diffuse interfaces (0: step profiles)
 */
template <int DIM>
Microstructure<DIM>::Microstructure(Tessellation<DIM> tessellation, Bubbles<DIM> bubbles,
                                    const double width)
    : data_(
          std::make_shared<const Data>(Data{std::move(tessellation), std::move(bubbles), width})) {
  MFEM_VERIFY(width >= 0., "Microstructure: the interface width must be non-negative.");
}

/**
 * @brief Number of grains
 *
 * @tparam DIM Spatial dimension
 * @return int Number of grains
 */
template <int DIM>
int Microstructure<DIM>::nb_grains() const {
  return this->data_->tessellation.nb_grains();
}

/**
 * @brief Tessellation of the grains
 *
 * @tparam DIM Spatial dimension
 * @return const Tessellation<DIM>& Tessellation
 */
template <int DIM>
const Tessellation<DIM>& Microstructure<DIM>::tessellation() const {
  return this->data_->tessellation;
}

/**
 * @brief Bubbles
 *
 * @tparam DIM Spatial dimension
 * @return const Bubbles<DIM>& Bubbles
 */
template <int DIM>
const Bubbles<DIM>& Microstructure<DIM>::bubbles() const {
  return this->data_->bubbles;
}

/**
 * @brief Diffuse profile 1/2 (1 + tanh(2 d / width)) of a signed distance d; step (1/2 at d = 0)
 * for width = 0
 *
 * @tparam DIM Spatial dimension
 * @param distance Signed distance (possibly infinite)
 * @param width Width of the interface
 * @return double Profile in [0, 1]
 */
template <int DIM>
double Microstructure<DIM>::profile(const double distance, const double width) {
  if (width == 0.) return distance > 0. ? 1. : (distance < 0. ? 0. : 0.5);
  return 0.5 * (1. + std::tanh(2. * distance / width));
}

/**
 * @brief Number of phases of bubbles
 *
 * @tparam DIM Spatial dimension
 * @return int Number of phases (at least 1)
 */
template <int DIM>
int Microstructure<DIM>::nb_bubble_phases() const {
  return this->data_->bubbles.nb_phases();
}

/**
 * @brief Fields of the bubble phases at x, eta_{b,k} = p(-d_k) / max(1, sum_l p(-d_l)) with
 * p(d) = 1/2 (1 + tanh(2 d / width))
 *
 * @tparam DIM Spatial dimension
 * @param data Data of the microstructure
 * @param x Point
 * @return std::vector<double> Field of each phase
 */
template <int DIM>
std::vector<double> Microstructure<DIM>::bubble_fractions(const Data& data, const Point& x) {
  std::vector<double> fractions(static_cast<std::size_t>(data.bubbles.nb_phases()));
  for (std::size_t k = 0; k < fractions.size(); ++k) {
    fractions[k] = profile(-data.bubbles.signed_distance(x, static_cast<int>(k)), data.width);
  }
  // Overlapping bubbles of different phases: the bubble fractions sum to 1 at most
  double sum = 0.;
  for (const double f : fractions) sum += f;
  if (sum > 1.) {
    for (double& f : fractions) f /= sum;
  }
  return fractions;
}

/**
 * @brief Fraction of the matrix (the grains), 1 - sum_k eta_{b,k} (max with 0 against the
 * roundoff)
 *
 * @tparam DIM Spatial dimension
 * @param fractions Fields of the bubble phases
 * @return double Fraction of the matrix
 */
template <int DIM>
double Microstructure<DIM>::matrix_fraction(const std::vector<double>& fractions) {
  double sum = 0.;
  for (const double f : fractions) sum += f;
  return std::max(0., 1. - sum);
}

/**
 * @brief Fields of all the grains at x: eta_g = (1 - sum_k eta_{b,k}) p(d_g) / sum_h p(d_h). The
 * grains farther than 10 width are not evaluated (p(-10 width) < 1e-17); the grain of the seed
 * of smallest power at x has d >= 0, so that the sum is at least 1/2.
 *
 * @tparam DIM Spatial dimension
 * @param data Data of the microstructure
 * @param x Point
 * @return std::vector<double> Field of each grain
 */
template <int DIM>
std::vector<double> Microstructure<DIM>::grain_fractions(const Data& data, const Point& x) {
  const double matrix = matrix_fraction(bubble_fractions(data, x));
  const auto distances = data.tessellation.signed_distances(x, 10. * data.width);
  std::vector<double> fractions(distances.size(), 0.);
  double sum = 0.;
  for (std::size_t g = 0; g < distances.size(); ++g) {
    if (distances[g] == -std::numeric_limits<double>::infinity()) continue;
    fractions[g] = profile(distances[g], data.width);
    sum += fractions[g];
  }
  for (double& f : fractions) f *= matrix / sum;
  return fractions;
}

/**
 * @brief Field of the grain g at x (see grain_fractions)
 *
 * @tparam DIM Spatial dimension
 * @param x Point
 * @param g Grain
 * @return double Field of the grain
 */
template <int DIM>
double Microstructure<DIM>::grain(const Point& x, const int g) const {
  MFEM_VERIFY(g >= 0 && g < this->nb_grains(), "Microstructure: grain " << g << " out of range.");
  return grain_fractions(*this->data_, x)[static_cast<std::size_t>(g)];
}

/**
 * @brief Field of the bubble phase at x (see bubble_fractions)
 *
 * @tparam DIM Spatial dimension
 * @param x Point
 * @param phase Phase of the bubbles
 * @return double Field of the bubble phase
 */
template <int DIM>
double Microstructure<DIM>::bubble(const Point& x, const int phase) const {
  MFEM_VERIFY(phase >= 0 && phase < this->nb_bubble_phases(),
              "Microstructure: bubble phase " << phase << " out of range.");
  return bubble_fractions(*this->data_, x)[static_cast<std::size_t>(phase)];
}

/**
 * @brief Mixture of a value in the matrix and of values in the bubble phases at x:
 * (1 - sum_k eta_{b,k}) v_m + sum_k eta_{b,k} v_k
 *
 * @tparam DIM Spatial dimension
 * @param x Point
 * @param matrix_value Value in the matrix (the grains)
 * @param phase_values Value in each bubble phase (nb_bubble_phases values)
 * @return double Mixture
 */
template <int DIM>
double Microstructure<DIM>::mixture(const Point& x, const double matrix_value,
                                    const std::vector<double>& phase_values) const {
  MFEM_VERIFY(static_cast<int>(phase_values.size()) == this->nb_bubble_phases(),
              "Microstructure: " << this->nb_bubble_phases() << " phase values expected.");
  const auto fractions = bubble_fractions(*this->data_, x);
  double value = matrix_fraction(fractions) * matrix_value;
  for (std::size_t k = 0; k < fractions.size(); ++k) value += fractions[k] * phase_values[k];
  return value;
}

/**
 * @brief Field of the grain g as an initial condition (see grain); the function shares the data
 * of the microstructure
 *
 * @tparam DIM Spatial dimension
 * @param g Grain
 * @return AnalyticalFunctions<DIM> Initial condition
 */
template <int DIM>
AnalyticalFunctions<DIM> Microstructure<DIM>::grain_function(const int g) const {
  MFEM_VERIFY(g >= 0 && g < this->nb_grains(), "Microstructure: grain " << g << " out of range.");
  return AnalyticalFunctions<DIM>(std::function<double(const mfem::Vector&, double)>(
      [data = this->data_, g](const mfem::Vector& x, [[maybe_unused]] double time) {
        const auto p = microstructure_detail::to_point<DIM>(x);
        return grain_fractions(*data, p)[static_cast<std::size_t>(g)];
      }));
}

/**
 * @brief Field of the bubble phase as an initial condition (see bubble); the function shares the
 * data of the microstructure
 *
 * @tparam DIM Spatial dimension
 * @param phase Phase of the bubbles
 * @return AnalyticalFunctions<DIM> Initial condition
 */
template <int DIM>
AnalyticalFunctions<DIM> Microstructure<DIM>::bubble_function(const int phase) const {
  MFEM_VERIFY(phase >= 0 && phase < this->nb_bubble_phases(),
              "Microstructure: bubble phase " << phase << " out of range.");
  return AnalyticalFunctions<DIM>(std::function<double(const mfem::Vector&, double)>(
      [data = this->data_, phase](const mfem::Vector& x, [[maybe_unused]] double time) {
        const auto p = microstructure_detail::to_point<DIM>(x);
        return bubble_fractions(*data, p)[static_cast<std::size_t>(phase)];
      }));
}

/**
 * @brief Mixture of a value in the matrix and of values in the bubble phases as an initial
 * condition (see mixture), e.g. for a chemical potential or a concentration; the function shares
 * the data of the microstructure
 *
 * @tparam DIM Spatial dimension
 * @param matrix_value Value in the matrix (the grains)
 * @param phase_values Value in each bubble phase (nb_bubble_phases values)
 * @return AnalyticalFunctions<DIM> Initial condition
 */
template <int DIM>
AnalyticalFunctions<DIM> Microstructure<DIM>::mixture_function(
    const double matrix_value, std::vector<double> phase_values) const {
  MFEM_VERIFY(static_cast<int>(phase_values.size()) == this->nb_bubble_phases(),
              "Microstructure: " << this->nb_bubble_phases() << " phase values expected.");
  return AnalyticalFunctions<DIM>(std::function<double(const mfem::Vector&, double)>(
      [data = this->data_, matrix_value, values = std::move(phase_values)](
          const mfem::Vector& x, [[maybe_unused]] double time) {
        const auto fractions = bubble_fractions(*data, microstructure_detail::to_point<DIM>(x));
        double value = matrix_fraction(fractions) * matrix_value;
        for (std::size_t k = 0; k < fractions.size(); ++k) value += fractions[k] * values[k];
        return value;
      }));
}
