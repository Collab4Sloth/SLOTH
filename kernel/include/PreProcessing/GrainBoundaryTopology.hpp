/**
 * @file GrainBoundaryTopology.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Topology of the grain boundaries of a tessellation (faces, triple lines, corners), for
 *        the placement of bubbles; computed with Voro++ or filled by hand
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
#include <string>
#include <vector>

#include "PreProcessing/Microstructure.hpp"

/**
 * @brief Topology of the grain boundaries of a tessellation, in the coordinates of its box.
 *
 * - faces: boundaries between two grains; polygons in 3D (ordered vertices), segments in 2D;
 * - triple lines (3D only): segments where at least three grains meet;
 * - corners: points where at least three grains (2D: triple points) or four grains (3D: quadruple
 *   points) meet.
 *
 * Only the boundaries between different grains are kept: not the walls of a non-periodic box, not
 * the boundaries between two cells of the same grain (several seeds per grain), not the faces
 * between a cell and its own periodic image. Across a periodic boundary, the vertices of a face
 * may lie outside the box (the bubbles placed there are brought back into the box).
 *
 * The topology is computed by compute_topology (Voro++, SLOTH_USE_VORO) or filled by hand (e.g.
 * for a lattice). The site functions give the BubbleSites of Bubbles::place.
 */
template <int DIM>
struct GrainBoundaryTopology {
  using Point = std::array<double, DIM>;

  struct Face {
    std::vector<Point> vertices;  ///< polygon (3D, ordered) or segment (2D)
    std::array<int, 2> grains{};  ///< grains on both sides
  };
  struct TripleLine {
    Point a{};
    Point b{};
    std::vector<int> grains;  ///< grains meeting along the line
  };
  struct Corner {
    Point position{};
    std::vector<int> grains;  ///< grains meeting at the corner
  };

  std::vector<Face> faces;
  std::vector<TripleLine> triple_lines;
  std::vector<Corner> corners;

  double face_measure(const Face& face) const;
  Point face_center(const Face& face) const;

  BubbleSites<DIM> face_center_sites() const;
  BubbleSites<DIM> face_sites() const;
  BubbleSites<DIM> triple_line_center_sites() const;
  BubbleSites<DIM> triple_line_sites() const;
  BubbleSites<DIM> corner_sites() const;

  void write_vtk(const std::string& path) const;
};

#ifdef SLOTH_USE_VORO
template <int DIM>
GrainBoundaryTopology<DIM> compute_topology(const Tessellation<DIM>& tessellation);
#endif

#include "PreProcessing/GrainBoundaryTopology.tpp"
