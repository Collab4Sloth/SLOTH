/**
 * @file GrainBoundaryTopology.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Topology of the grain boundaries: implementation (see GrainBoundaryTopology.hpp)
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
#include <fstream>
#include <iomanip>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "PreProcessing/GrainBoundaryTopology.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

#ifdef SLOTH_USE_VORO
#include "voro++.hh"
#endif

namespace topology_detail {
/**
 * @brief Measure and centroid of a simplex fan: segment (2 vertices) or polygon (triangles
 * (v_0, v_i, v_{i+1}))
 *
 * @tparam DIM Spatial dimension
 * @param vertices Vertices (segment or ordered polygon)
 * @param centroid Centroid (output)
 * @return double Length or area
 */
template <int DIM>
double measure_and_centroid(const std::vector<std::array<double, DIM>>& vertices,
                            std::array<double, DIM>& centroid) {
  MFEM_VERIFY(vertices.size() >= 2, "GrainBoundaryTopology: face of fewer than two vertices.");
  centroid = {};
  if (vertices.size() == 2) {
    double length2 = 0.;
    for (int k = 0; k < DIM; ++k) {
      centroid[k] = 0.5 * (vertices[0][k] + vertices[1][k]);
      length2 += (vertices[1][k] - vertices[0][k]) * (vertices[1][k] - vertices[0][k]);
    }
    return std::sqrt(length2);
  }
  double total = 0.;
  for (std::size_t i = 1; i + 1 < vertices.size(); ++i) {
    double uu = 0., vv = 0., uv = 0.;
    for (int k = 0; k < DIM; ++k) {
      const double u = vertices[i][k] - vertices[0][k];
      const double v = vertices[i + 1][k] - vertices[0][k];
      uu += u * u;
      vv += v * v;
      uv += u * v;
    }
    const double area = 0.5 * std::sqrt(std::max(uu * vv - uv * uv, 0.));
    for (int k = 0; k < DIM; ++k) {
      centroid[k] += area * (vertices[0][k] + vertices[i][k] + vertices[i + 1][k]) / 3.;
    }
    total += area;
  }
  MFEM_VERIFY(total > 0., "GrainBoundaryTopology: face of zero area.");
  for (int k = 0; k < DIM; ++k) centroid[k] /= total;
  return total;
}

/**
 * @brief Number of distinct values
 *
 * @param values Values (copied)
 * @return int Number of distinct values
 */
inline int nb_distinct(std::vector<int> values) {
  std::ranges::sort(values);
  return static_cast<int>(std::ranges::unique(values).begin() - values.begin());
}

/**
 * @brief Union of two sets of grains, sorted without duplicates
 *
 * @param a Grains
 * @param b Grains
 * @return std::vector<int> Union
 */
inline std::vector<int> grain_union(const std::vector<int>& a, const std::vector<int>& b) {
  std::vector<int> u = a;
  u.insert(u.end(), b.begin(), b.end());
  std::ranges::sort(u);
  u.erase(std::ranges::unique(u).begin(), u.end());
  return u;
}
}  // namespace topology_detail

/**
 * @brief Length (segment) or area (polygon) of a face
 *
 * @tparam DIM Spatial dimension
 * @param face Face
 * @return double Measure of the face
 */
template <int DIM>
double GrainBoundaryTopology<DIM>::face_measure(const Face& face) const {
  Point centroid;
  return topology_detail::measure_and_centroid<DIM>(face.vertices, centroid);
}

/**
 * @brief Center of a face: middle of a segment, centroid (area-weighted) of a polygon
 *
 * @tparam DIM Spatial dimension
 * @param face Face
 * @return Point Center
 */
template <int DIM>
typename GrainBoundaryTopology<DIM>::Point GrainBoundaryTopology<DIM>::face_center(
    const Face& face) const {
  Point centroid;
  topology_detail::measure_and_centroid<DIM>(face.vertices, centroid);
  return centroid;
}

/**
 * @brief Sites at the centers of the faces (discrete sites)
 *
 * @tparam DIM Spatial dimension
 * @return BubbleSites<DIM> Sites
 */
template <int DIM>
BubbleSites<DIM> GrainBoundaryTopology<DIM>::face_center_sites() const {
  BubbleSites<DIM> sites;
  for (const auto& face : this->faces) sites.points.push_back(this->face_center(face));
  return sites;
}

/**
 * @brief Faces as simplices for uniform draws: segments (2D), triangles (v_0, v_i, v_{i+1}) of the
 * polygons (3D)
 *
 * @tparam DIM Spatial dimension
 * @return BubbleSites<DIM> Sites
 */
template <int DIM>
BubbleSites<DIM> GrainBoundaryTopology<DIM>::face_sites() const {
  BubbleSites<DIM> sites;
  for (const auto& face : this->faces) {
    if (face.vertices.size() == 2) {
      sites.simplices.push_back(face.vertices);
      continue;
    }
    for (std::size_t i = 1; i + 1 < face.vertices.size(); ++i) {
      sites.simplices.push_back({face.vertices[0], face.vertices[i], face.vertices[i + 1]});
    }
  }
  return sites;
}

/**
 * @brief Sites at the middles of the triple lines (discrete sites, 3D)
 *
 * @tparam DIM Spatial dimension
 * @return BubbleSites<DIM> Sites
 */
template <int DIM>
BubbleSites<DIM> GrainBoundaryTopology<DIM>::triple_line_center_sites() const {
  MFEM_VERIFY(DIM == 3, "GrainBoundaryTopology: triple lines in 3D only (2D: corners).");
  BubbleSites<DIM> sites;
  for (const auto& line : this->triple_lines) {
    Point middle;
    for (int k = 0; k < DIM; ++k) middle[k] = 0.5 * (line.a[k] + line.b[k]);
    sites.points.push_back(middle);
  }
  return sites;
}

/**
 * @brief Triple lines as segments for uniform draws (3D)
 *
 * @tparam DIM Spatial dimension
 * @return BubbleSites<DIM> Sites
 */
template <int DIM>
BubbleSites<DIM> GrainBoundaryTopology<DIM>::triple_line_sites() const {
  MFEM_VERIFY(DIM == 3, "GrainBoundaryTopology: triple lines in 3D only (2D: corners).");
  BubbleSites<DIM> sites;
  for (const auto& line : this->triple_lines) sites.simplices.push_back({line.a, line.b});
  return sites;
}

/**
 * @brief Sites at the corners: triple points (2D), quadruple points (3D)
 *
 * @tparam DIM Spatial dimension
 * @return BubbleSites<DIM> Sites
 */
template <int DIM>
BubbleSites<DIM> GrainBoundaryTopology<DIM>::corner_sites() const {
  BubbleSites<DIM> sites;
  for (const auto& corner : this->corners) sites.points.push_back(corner.position);
  return sites;
}

/**
 * @brief Topology written as a legacy VTK polydata file (ParaView, PyVista): faces (polygons in
 * 3D, lines in 2D), triple lines (lines), corners (vertices), with the cell data "kind" (0: face,
 * 1: triple line, 2: corner); z = 0 in 2D
 *
 * @tparam DIM Spatial dimension
 * @param path Output file (.vtk)
 */
template <int DIM>
void GrainBoundaryTopology<DIM>::write_vtk(const std::string& path) const {
  std::ofstream out(path);
  MFEM_VERIFY(out, "GrainBoundaryTopology: cannot write " << path << ".");
  std::vector<Point> points;
  const auto add = [&points](const Point& p) {
    points.push_back(p);
    return static_cast<int>(points.size()) - 1;
  };
  // Cells in the order of the legacy format: vertices, lines, polygons
  std::vector<int> vertex_cells;
  std::vector<std::vector<int>> line_cells, polygon_cells;
  std::vector<int> line_kind;
  for (const auto& corner : this->corners) vertex_cells.push_back(add(corner.position));
  for (const auto& face : this->faces) {
    std::vector<int> ids;
    for (const auto& v : face.vertices) ids.push_back(add(v));
    if (ids.size() == 2) {
      line_cells.push_back(ids);
      line_kind.push_back(0);
    } else {
      polygon_cells.push_back(ids);
    }
  }
  for (const auto& line : this->triple_lines) {
    line_cells.push_back({add(line.a), add(line.b)});
    line_kind.push_back(1);
  }
  const auto size = [](const std::vector<std::vector<int>>& cells) {
    std::size_t s = 0;
    for (const auto& c : cells) s += c.size() + 1;
    return s;
  };

  out << "# vtk DataFile Version 3.0\nGrain boundaries (SLOTH GrainBoundaryTopology)\nASCII\n"
      << "DATASET POLYDATA\n" << std::setprecision(17);
  out << "POINTS " << points.size() << " double\n";
  for (const auto& p : points) {
    out << p[0] << " " << p[1] << " " << (DIM == 3 ? p[DIM - 1] : 0.) << "\n";
  }
  if (!vertex_cells.empty()) {
    out << "VERTICES " << vertex_cells.size() << " " << 2 * vertex_cells.size() << "\n";
    for (const int v : vertex_cells) out << "1 " << v << "\n";
  }
  for (const auto& [keyword, cells] : {std::pair{"LINES", &line_cells},
                                       std::pair{"POLYGONS", &polygon_cells}}) {
    if (cells->empty()) continue;
    out << keyword << " " << cells->size() << " " << size(*cells) << "\n";
    for (const auto& c : *cells) {
      out << c.size();
      for (const int v : c) out << " " << v;
      out << "\n";
    }
  }
  out << "CELL_DATA " << vertex_cells.size() + line_cells.size() + polygon_cells.size() << "\n"
      << "SCALARS kind int 1\nLOOKUP_TABLE default\n";
  for (std::size_t i = 0; i < vertex_cells.size(); ++i) out << "2\n";
  for (const int kind : line_kind) out << kind << "\n";
  for (std::size_t i = 0; i < polygon_cells.size(); ++i) out << "0\n";
}

#ifdef SLOTH_USE_VORO
/**
 * @brief Topology of the grain boundaries of a tessellation, computed with Voro++ (container_poly:
 * radical tessellation with the radii sqrt(w), i.e. the same Laguerre cells as Tessellation).
 *
 * For each cell, the faces are read with their neighbours (same order in neighbors and
 * face_vertices; walls: negative neighbours). A face is kept once (cell of smaller index) if its
 * neighbour is another cell of another grain. In 3D, an edge of a cell is a triple line if the
 * cell and the neighbours of its two faces belong to at least three grains, and a vertex is a
 * corner if the cell and the neighbours of its faces belong to at least four grains; in 2D (thin
 * non-periodic layer in z), the lateral faces give the segments and their bottom vertices the
 * corners (at least three grains). Triple lines and corners seen from several cells are merged
 * (minimum image), with the union of their grains. Elements touching a wall of a non-periodic box
 * are not kept.
 *
 * @remark The seeds must lie in the box in the non-periodic directions (checked). In a periodic
 * direction, Voro++ starts each cell from the half box around its seed; the cell cannot be larger
 * (beyond, the periodic image of the seed is closer), and a face at the half box is the plane of
 * the periodic image of the seed: not a grain boundary.
 *
 * @tparam DIM Spatial dimension (2 or 3)
 * @param tessellation Tessellation (non-negative weights)
 * @return GrainBoundaryTopology<DIM> Topology
 */
template <int DIM>
GrainBoundaryTopology<DIM> compute_topology(const Tessellation<DIM>& tessellation) {
  static_assert(DIM == 2 || DIM == 3, "compute_topology: 2D or 3D only.");
  using Point = std::array<double, DIM>;
  const auto& box = tessellation.box();
  const auto& seeds = tessellation.seeds();
  const int nb_seeds = static_cast<int>(seeds.size());

  // Voro++ works with an absolute tolerance (1e-11): the coordinates are scaled to a box of size
  // 1, x_voro = (x - origin) / box_size. In 2D, a thin non-periodic layer in z (prisms).
  double box_size = 0.;
  for (const double l : box.length) box_size = std::max(box_size, l);
  const auto scaled = [&box, box_size](const int k) { return box.length[k] / box_size; };
  double z_max = 0.5;
  bool z_periodic = false;
  if constexpr (DIM == 3) {
    z_max = scaled(2);
    z_periodic = box.periodic[2];
  }
  const int blocks = std::max(1, static_cast<int>(std::cbrt(nb_seeds / 5.)));
  voro::container_poly container(0., scaled(0), 0., scaled(1), DIM == 3 ? 0. : -0.5, z_max,
                                 blocks, blocks, DIM == 3 ? blocks : 1, box.periodic[0],
                                 box.periodic[1], z_periodic, 8);
  for (int i = 0; i < nb_seeds; ++i) {
    const auto& seed = seeds[static_cast<std::size_t>(i)];
    MFEM_VERIFY(seed.weight >= 0., "compute_topology: negative Laguerre weight.");
    for (int k = 0; k < DIM; ++k) {
      MFEM_VERIFY(box.periodic[k] || (seed.position[k] >= box.origin[k] &&
                                      seed.position[k] <= box.origin[k] + box.length[k]),
                  "compute_topology: seed " << i << " outside the box.");
    }
    const auto to_voro = [&](const int k) {
      return (seed.position[k] - box.origin[k]) / box_size;
    };
    container.put(i, to_voro(0), to_voro(1), DIM == 3 ? to_voro(DIM - 1) : 0.,
                  std::sqrt(seed.weight) / box_size);
  }

  const double tolerance = 1.e-8 * box_size;
  const auto same_point = [&box, tolerance](const Point& a, const Point& b) {
    const Point d = box.difference(a, b);
    double d2 = 0.;
    for (const double c : d) d2 += c * c;
    return d2 <= tolerance * tolerance;
  };
  // In 2D the walls -5 and -6 bound the thin layer in z: not grain boundaries
  const auto z_wall = [](const int neighbour) { return DIM == 2 && neighbour <= -5; };

  GrainBoundaryTopology<DIM> topology;
  voro::voronoicell_neighbor cell;
  voro::c_loop_all loop(container);
  std::vector<int> neighbours, face_list;
  std::vector<double> vertices;
  int nb_cells = 0;
  if (loop.start()) {
    do {
      if (!container.compute_cell(cell, loop)) continue;
      ++nb_cells;
      const int i = loop.pid();
      double x = 0., y = 0., z = 0.;
      loop.pos(x, y, z);
      const int grain = seeds[static_cast<std::size_t>(i)].grain;
      cell.vertices(x, y, z, vertices);
      cell.neighbors(neighbours);
      cell.face_vertices(face_list);
      const auto vertex = [&vertices, &box, box_size](const int v) {
        Point p;
        for (int k = 0; k < DIM; ++k) {
          p[k] = box.origin[k] + box_size * vertices[static_cast<std::size_t>(3 * v + k)];
        }
        return p;
      };
      const auto vertex_z = [&vertices](const int v) {
        return vertices[static_cast<std::size_t>(3 * v + 2)];
      };
      // Faces of the cell (vertex indices), in the order of the neighbours
      std::vector<std::vector<int>> faces;
      for (std::size_t p = 0; p < face_list.size();) {
        const auto n = static_cast<std::size_t>(face_list[p]);
        faces.emplace_back(face_list.begin() + static_cast<std::ptrdiff_t>(p + 1),
                           face_list.begin() + static_cast<std::ptrdiff_t>(p + 1 + n));
        p += n + 1;
      }
      MFEM_VERIFY(faces.size() == neighbours.size(),
                  "compute_topology: faces and neighbours inconsistent.");
      const auto grain_of = [&seeds](const int neighbour) {
        return seeds[static_cast<std::size_t>(neighbour)].grain;
      };
      // Grain across a face: own grain for the cell itself (periodic image) and for the initial
      // half-box faces in a periodic direction (plane of the periodic image of the seed), -1 for a
      // wall of a non-periodic direction
      const auto grain_across = [&](const int neighbour) {
        if (neighbour == i) return grain;
        if (neighbour >= 0) return grain_of(neighbour);
        const int axis = (-neighbour - 1) / 2;  // -1, -2: x; -3, -4: y; -5, -6: z
        if (axis < DIM && box.periodic[axis]) return grain;
        return -1;
      };

      // 1. Faces between two grains, kept by the cell of smaller index
      for (std::size_t f = 0; f < faces.size(); ++f) {
        const int nb = neighbours[f];
        if (nb < 0 || nb == i || grain_of(nb) == grain || nb < i) continue;
        typename GrainBoundaryTopology<DIM>::Face face;
        face.grains = {grain, grain_of(nb)};
        for (const int v : faces[f]) {
          if (DIM == 3 || vertex_z(v) < 0.) face.vertices.push_back(vertex(v));
        }
        MFEM_VERIFY(DIM == 3 || face.vertices.size() == 2,
                    "compute_topology: lateral face without two bottom vertices.");
        topology.faces.push_back(face);
      }

      // 2. Triple lines (3D): edge (u, v) shared by the faces f1 (u -> v) and f2 (v -> u)
      if constexpr (DIM == 3) {
        std::map<std::pair<int, int>, std::size_t> edge_face;
        for (std::size_t f = 0; f < faces.size(); ++f) {
          for (std::size_t j = 0; j < faces[f].size(); ++j) {
            edge_face[{faces[f][j], faces[f][(j + 1) % faces[f].size()]}] = f;
          }
        }
        for (const auto& [edge, f1] : edge_face) {
          if (edge.first > edge.second) continue;
          const auto other = edge_face.find({edge.second, edge.first});
          if (other == edge_face.end()) continue;
          const int g1 = grain_across(neighbours[f1]);
          const int g2 = grain_across(neighbours[other->second]);
          if (g1 < 0 || g2 < 0) continue;  // wall
          const std::vector<int> grains{grain, g1, g2};
          if (topology_detail::nb_distinct(grains) < 3) continue;
          const Point a = vertex(edge.first);
          const Point b = vertex(edge.second);
          Point middle;
          for (int k = 0; k < DIM; ++k) middle[k] = 0.5 * (a[k] + b[k]);
          auto known = std::ranges::find_if(topology.triple_lines, [&](const auto& line) {
            Point m;
            for (int k = 0; k < DIM; ++k) m[k] = 0.5 * (line.a[k] + line.b[k]);
            return same_point(m, middle);
          });
          if (known == topology.triple_lines.end()) {
            topology.triple_lines.push_back({a, b, topology_detail::grain_union(grains, {})});
          } else {
            known->grains = topology_detail::grain_union(known->grains, grains);
          }
        }
      }

      // 3. Corners: vertex where the cell and the neighbours of its faces meet
      std::vector<std::vector<int>> vertex_neighbours(vertices.size() / 3);
      for (std::size_t f = 0; f < faces.size(); ++f) {
        for (const int v : faces[f]) {
          vertex_neighbours[static_cast<std::size_t>(v)].push_back(neighbours[f]);
        }
      }
      for (std::size_t v = 0; v < vertex_neighbours.size(); ++v) {
        if (DIM == 2 && vertex_z(static_cast<int>(v)) >= 0.) continue;
        std::vector<int> grains{grain};
        bool wall = false;
        for (const int nb : vertex_neighbours[v]) {
          if (z_wall(nb)) continue;
          const int g = grain_across(nb);
          if (g < 0) {
            wall = true;
            break;
          }
          grains.push_back(g);
        }
        if (wall || topology_detail::nb_distinct(grains) < (DIM == 2 ? 3 : 4)) continue;
        const Point position = vertex(static_cast<int>(v));
        auto known = std::ranges::find_if(topology.corners, [&](const auto& corner) {
          return same_point(corner.position, position);
        });
        if (known == topology.corners.end()) {
          topology.corners.push_back({position, topology_detail::grain_union(grains, {})});
        } else {
          known->grains = topology_detail::grain_union(known->grains, grains);
        }
      }
    } while (loop.inc());
  }
  MFEM_VERIFY(nb_cells == nb_seeds,
              "compute_topology: " << nb_cells << " cells computed for " << nb_seeds << " seeds.");
  return topology;
}
#endif
