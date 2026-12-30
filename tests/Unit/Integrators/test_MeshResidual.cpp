/**
 * @file test_MeshResidual.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests for the data and the result of the residual on the mesh (MeshResidual)
 * @version 0.1
 * @date 2026-12-29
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
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>

#include "Integrators/Physics/ListPhysics.hpp"
#include "Integrators/WeakForm/MeshResidual.hpp"
#include "Integrators/WeakForm/ResidualKernel.hpp"
#include "Sloth/sloth.hpp"
#include "mfem.hpp"

using Catch::Matchers::WithinAbs;

namespace {
/// @brief Displacement of the nodes: the Jacobian is not constant in a quadrangle or a hexahedron
void move_mesh_nodes(const mfem::Vector& from, mfem::Vector& to) {
  to = from;
  to(0) += 0.2 * from(1) + 0.1 * from(0) * from(1);
  to(1) += 0.15 * from(0);
  if (from.Size() == 3) to(2) += 0.1 * from(0) * from(1);
}

/// @brief sum_d sin(k x_d + d)
mfem::GridFunction wave(mfem::FiniteElementSpace& fes, const double k) {
  mfem::FunctionCoefficient c([k](const mfem::Vector& x) {
    double value = 0.;
    for (int d = 0; d < x.Size(); ++d) value += std::sin(k * x(d) + d);
    return value;
  });
  mfem::GridFunction u(&fes);
  u.ProjectCoefficient(c);
  return u;
}

/**
 * @brief Two blocks, D_b grad(u_b) . grad(psi) with u_0 = u and u_1 = theta v + (1 - theta) w:
 * same residual as the element matrices of mfem::DiffusionIntegrator, summed over the elements.
 */
template <int DIM>
void check_diffusion(mfem::Mesh mesh) {
  mesh.Transform(move_mesh_nodes);
  for (const int order : {1, 2}) {
    CAPTURE(DIM, order);
    const mfem::H1_FECollection fec(order, DIM);
    mfem::FiniteElementSpace fes_0(&mesh, &fec), fes_1(&mesh, &fec);
    mfem::Array<mfem::FiniteElementSpace*> fes({&fes_0, &fes_1});
    const mfem::IntegrationRule& ir =
        mfem::IntRules.Get(fes_0.GetFE(0)->GetGeomType(), 2 * order + 2);
    const double theta = 0.3;
    const mfem::GridFunction u = wave(fes_0, 2.), v = wave(fes_1, 3.), w = wave(fes_1, 4.);

    REQUIRE(weak_form::MeshResidual::supports(fes));
    weak_form::MeshResidual residual;
    residual.setup(fes, ir, true, 2);
    residual.set_field(0, 0, u);
    residual.set_field(1, 1, theta, v, 1. - theta, w);

    // Equations of the two blocks: a constant diffusivity for each one
    const double D[] = {2., 5.};
    mfem::Vector D_0(1), D_1(1);
    D_0 = D[0];
    D_1 = D[1];
    mfem::Array<weak_form::CoefficientView> views(2);
    views[0] = {};
    views[1] = {};
    views[0].F = D_0.Read();
    views[1].F = D_1.Read();
    views[0].uniform = views[1].uniform = true;
    mfem::Array<int> blocks({0, 1}), field_offsets({0, 1});

    weak_form::ResidualKernelData data = residual.start();
    data.nb_replicas = 2;
    data.nb_members = 1;
    data.row_blocks = blocks.Read();
    data.point.field_slots = blocks.Read();
    data.point.field_blocks = blocks.Read();
    data.point.field_offsets = field_offsets.Read();
    data.point.nb_fields = 1;
    data.point.coefficients = views.Read();
    data.point.nb_coefficients = 1;
    CHECK_FALSE(residual.available());
    weak_form::residual_on_mesh<physics::DiffusionFlux, DIM, DIM>(data);
    residual.finish();
    REQUIRE(residual.available());

    mfem::DiffusionIntegrator diffusion(&ir);
    mfem::DenseMatrix K;
    mfem::Array<int> dofs;
    mfem::Vector u_e, v_e, w_e, expected_e;
    mfem::Vector expected[2];  // local dofs of each block
    for (int b = 0; b < 2; ++b) {
      expected[b].SetSize(fes[b]->GetVSize());
      expected[b] = 0.;
    }
    for (int e = 0; e < mesh.GetNE(); ++e) {
      diffusion.AssembleElementMatrix(*fes_0.GetFE(e), *fes_0.GetElementTransformation(e), K);
      expected_e.SetSize(K.Height());
      for (int b = 0; b < 2; ++b) {
        fes[b]->GetElementVDofs(e, dofs);
        if (b == 0) {
          u.GetSubVector(dofs, u_e);
        } else {
          v.GetSubVector(dofs, v_e);
          w.GetSubVector(dofs, w_e);
          u_e.SetSize(v_e.Size());
          for (int i = 0; i < u_e.Size(); ++i) u_e(i) = theta * v_e(i) + (1. - theta) * w_e(i);
        }
        K.Mult(u_e, expected_e);
        expected_e *= D[b];
        expected[b].AddElementVector(dofs, expected_e);
      }
    }
    for (int b = 0; b < 2; ++b) {
      CAPTURE(b);
      // Added to the values of y
      mfem::Vector computed(expected[b].Size());
      computed = 1.;
      residual.add_to(b, computed);
      computed.HostRead();
      double difference = 0., largest = 0.;
      for (int i = 0; i < computed.Size(); ++i) {
        difference = std::max(difference, std::abs(computed(i) - 1. - expected[b](i)));
        largest = std::max(largest, std::abs(expected[b](i)));
      }
      REQUIRE(largest > 0.);
      CHECK_THAT(difference, WithinAbs(0., 1.e-12 * (1. + largest)));
    }

    residual.clear();
    CHECK_FALSE(residual.available());
  }
}
}  // namespace

TEST_CASE("MeshResidual: diffusion of two blocks, as mfem::DiffusionIntegrator", "[Integrators]") {
  using mfem::Element;
  using mfem::Mesh;
  SECTION("Triangles") { check_diffusion<2>(Mesh::MakeCartesian2D(3, 3, Element::TRIANGLE)); }
  SECTION("Quadrilaterals") {
    check_diffusion<2>(Mesh::MakeCartesian2D(3, 3, Element::QUADRILATERAL));
  }
  SECTION("Tetrahedra") {
    check_diffusion<3>(Mesh::MakeCartesian3D(2, 2, 2, Element::TETRAHEDRON));
  }
  SECTION("Hexahedra") { check_diffusion<3>(Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON)); }
}

TEST_CASE("MeshResidual: supported spaces and meshes", "[Integrators]") {
  using weak_form::MeshResidual;
  mfem::Mesh quads = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
  const mfem::H1_FECollection p1(1, 2), p2(2, 2);
  const mfem::L2_FECollection l2(1, 2);
  mfem::FiniteElementSpace fes_p1(&quads, &p1), fes_p2(&quads, &p2), fes_l2(&quads, &l2);
  mfem::FiniteElementSpace fes_vector(&quads, &p1, 2);
  using Spaces = mfem::Array<mfem::FiniteElementSpace*>;
  CHECK(MeshResidual::supports(Spaces({&fes_p1, &fes_p1})));
  CHECK_FALSE(MeshResidual::supports(Spaces({&fes_p1, &fes_p2})));
  CHECK_FALSE(MeshResidual::supports(Spaces({&fes_l2})));
  CHECK_FALSE(MeshResidual::supports(Spaces({&fes_vector})));

  // One quadrilateral and one triangle
  mfem::Mesh mixed(2, 5, 2);
  const double vertices[5][2] = {{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}, {2., 0.}};
  for (const auto& x : vertices) mixed.AddVertex(x);
  mixed.AddQuad(0, 1, 2, 3);
  mixed.AddTriangle(1, 4, 2);
  mixed.FinalizeMesh();
  mfem::FiniteElementSpace fes_mixed(&mixed, &p1);
  CHECK_FALSE(MeshResidual::supports(Spaces({&fes_mixed})));
}
