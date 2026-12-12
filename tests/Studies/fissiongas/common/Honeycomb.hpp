/**
 * @file Honeycomb.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Four-grain hexagonal cell of test3 and test3sym for the microstructure generator
 * @version 0.1
 * @date 2026-12-12
 *
 * Copyright CEA (c) 2026
 *
 */
#pragma once

#include <array>
#include <cstdint>
#include <cmath>
#include <map>
#include <numbers>
#include <utility>
#include <vector>

#include "PreProcessing/GrainBoundaryTopology.hpp"
#include "PreProcessing/Microstructure.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Ideal honeycomb of Fig. 3 of Aagesen et al., Comput. Mater. Sci. 161 (2019) 35-45:
 * four hexagonal grains of circumradius a = Lx/3 in the periodic cell
 * [0, Lx] x [0, 2 sqrt(3) a] x [0, Lz], extruded in z.
 *
 * @details Layout "center": grain centers (3a/2, sqrt(3) a), (0, 3 sqrt(3) a/2), (3a/2, 0),
 * (0, sqrt(3) a/2), one full grain in the middle of the cell; layout "corner": (0, 0),
 * (3a/2, sqrt(3) a/2), (0, sqrt(3) a), (3a/2, 3 sqrt(3) a/2). Grain g + 1 of ../hex_cell.py is
 * the grain g of the tessellation. The topology is filled by hand (no Voro++): the 12 vertical
 * grain faces (rectangles a x Lz) and the 8 vertical triple lines, no corner.
 */
struct HoneycombCell {
  Tessellation<3> tessellation;
  GrainBoundaryTopology<3> topology;
};

/**
 * @brief Build the honeycomb cell
 *
 * @param lx Cell size in x (3 a)
 * @param lz Cell size in z
 * @param centered Layout "center" (true) or "corner" (false)
 * @return HoneycombCell Tessellation (seeds at mid-height) and topology
 */
inline HoneycombCell honeycomb_cell(const double lx, const double lz, const bool centered) {
  const double a = lx / 3.;
  const double s3 = std::sqrt(3.);
  Box<3> box;
  box.length = {lx, 2. * s3 * a, lz};
  box.periodic = {true, true, true};
  const std::array<std::array<double, 2>, 4> centers =
      centered ? std::array<std::array<double, 2>, 4>{{{1.5 * a, s3 * a},
                                                       {0., 1.5 * s3 * a},
                                                       {1.5 * a, 0.},
                                                       {0., 0.5 * s3 * a}}}
               : std::array<std::array<double, 2>, 4>{
                     {{0., 0.}, {1.5 * a, 0.5 * s3 * a}, {0., s3 * a}, {1.5 * a, 1.5 * s3 * a}}};
  std::vector<Seed<3>> seeds;
  for (int g = 0; g < 4; ++g) {
    seeds.push_back({{centers[g][0], centers[g][1], 0.5 * lz}, 0., g});
  }
  HoneycombCell cell{Tessellation<3>(box, seeds), {}};

  // Grain whose center is the periodic image of c, and key of a wrapped vertex
  const auto grain_at = [&](const std::array<double, 2>& c) {
    for (int g = 0; g < 4; ++g) {
      const auto d = box.difference({c[0], c[1], 0.}, {centers[g][0], centers[g][1], 0.});
      if (std::hypot(d[0], d[1]) < 1.e-6 * a) return g;
    }
    MFEM_ABORT("honeycomb_cell: no grain at a neighbouring hexagon center.");
    return -1;
  };
  const auto key = [&](const std::array<double, 2>& v) {
    const auto w = box.wrap({v[0], v[1], 0.});
    // Snap the roundoff at the periodic seams before quantizing
    const auto snap = [](const double c, const double l) {
      return std::abs(std::remainder(c, l)) < 1.e-9 * l ? 0. : c;
    };
    const auto quantize = [&](const int k) {
      return static_cast<std::int64_t>(
          std::llround(snap(w[k], box.length[k]) / box.length[k] * 1.e9));
    };
    return std::make_pair(quantize(0), quantize(1));
  };
  // Wrapped vertex -> (position, grains of the hexagons sharing it)
  using Key = std::pair<std::int64_t, std::int64_t>;
  std::map<Key, std::pair<std::array<double, 2>, std::vector<int>>> triple_points;
  for (int g = 0; g < 4; ++g) {
    std::array<std::array<double, 2>, 6> v;
    for (int k = 0; k < 6; ++k) {
      const double angle = k * std::numbers::pi / 3.;
      v[k] = {centers[g][0] + a * std::cos(angle), centers[g][1] + a * std::sin(angle)};
      auto& [position, grains] = triple_points[key(v[k])];
      position = v[k];
      grains.push_back(g);
    }
    for (int k = 0; k < 6; ++k) {
      // Neighbour across the edge (v_k, v_k+1): center + sqrt(3) a in the direction of its middle
      const double angle = (k + 0.5) * std::numbers::pi / 3.;
      const int neighbour = grain_at(
          {centers[g][0] + s3 * a * std::cos(angle), centers[g][1] + s3 * a * std::sin(angle)});
      MFEM_VERIFY(neighbour != g, "honeycomb_cell: a hexagon is its own neighbour.");
      if (neighbour < g) continue;  // each face once
      const auto& p = v[k];
      const auto& q = v[(k + 1) % 6];
      cell.topology.faces.push_back(
          {{{p[0], p[1], 0.}, {q[0], q[1], 0.}, {q[0], q[1], lz}, {p[0], p[1], lz}},
           {g, neighbour}});
    }
  }
  for (const auto& entry : triple_points) {
    const auto& [p, grains] = entry.second;
    MFEM_VERIFY(grains.size() == 3, "honeycomb_cell: a triple line needs three grains.");
    cell.topology.triple_lines.push_back({{p[0], p[1], 0.}, {p[0], p[1], lz}, grains});
  }
  MFEM_VERIFY(cell.topology.faces.size() == 12 && cell.topology.triple_lines.size() == 8,
              "honeycomb_cell: expected 12 grain faces and 8 triple lines.");
  return cell;
}

/**
 * @brief Discrete sites evenly spaced on the vertical triple lines: n per line, at
 * z = (k + 1/2) Lz / n
 *
 * @param topology Topology (vertical triple lines from z = 0 to z = Lz)
 * @param n Number of sites per line
 * @return BubbleSites<3> Sites
 */
inline BubbleSites<3> triple_line_points(const GrainBoundaryTopology<3>& topology, const int n) {
  BubbleSites<3> sites;
  for (const auto& line : topology.triple_lines) {
    for (int k = 0; k < n; ++k) {
      const double t = (k + 0.5) / n;
      sites.points.push_back({line.a[0], line.a[1], line.a[2] + t * (line.b[2] - line.a[2])});
    }
  }
  return sites;
}
