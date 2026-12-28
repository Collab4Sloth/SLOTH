/**
 * @file test_ResidualKernel.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests for the residual on all the elements of the mesh (residual_on_mesh)
 * @version 0.1
 * @date 2026-12-28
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
#include <cstddef>
#include <memory>
#include <vector>

#include "Integrators/Physics/ListPhysics.hpp"
#include "Integrators/ReferenceShapes.hpp"
#include "Integrators/WeakForm/ResidualKernel.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"
#include "mfem.hpp"

using Catch::Matchers::WithinAbs;

namespace {
/// @brief Values of a coefficient at the points of the mesh (uniform: at one point)
struct CoefficientValues {
  mfem::Vector F, dF;
  int nb = 0;
  int var_blk = 0;
  bool uniform = false;

  weak_form::CoefficientView view() const {
    weak_form::CoefficientView v{};
    v.F = F.Read();
    if (this->dF.Size() > 0) v.dF = this->dF.Read();
    v.nb = this->nb;
    v.var_blk = this->var_blk;
    v.uniform = this->uniform;
    return v;
  }
};

/// @brief Integrator to test and the coefficients of the same equations for the kernel
struct Case {
  std::vector<Coefficients> coefficients;  ///< given to the integrator, one per block
  std::vector<CoefficientValues> values;   ///< read by the kernel: [r nc + c]
};

/// @brief Displacement of the nodes: the Jacobian is not constant in a quadrangle or a hexahedron
void move_nodes(const mfem::Vector& from, mfem::Vector& to) {
  to = from;
  const int dim = from.Size();
  to(0) += 0.1 * from(0) * from(0);
  if (dim < 2) return;
  to(0) += 0.2 * from(1) + 0.1 * from(0) * from(1);
  to(1) += 0.15 * from(0);
  if (dim < 3) return;
  to(1) += 0.1 * from(2);
  to(2) += 0.1 * from(0) * from(1);
}

/// @brief Unknowns, one per block, all different
std::vector<mfem::ParGridFunction> unknowns(mfem::ParFiniteElementSpace& fes, const int nb) {
  std::vector<mfem::ParGridFunction> u;
  for (int b = 0; b < nb; ++b) {
    mfem::FunctionCoefficient c([b](const mfem::Vector& x) {
      double value = 0.5 + 0.1 * b;
      for (int d = 0; d < x.Size(); ++d) value += 0.15 * std::sin((2. + b + d) * x(d));
      return value;
    });
    mfem::ParGridFunction u_b(&fes);
    u_b.ProjectCoefficient(c);
    u.push_back(u_b);
  }
  return u;
}

/// @brief Arrays of the mesh read by the kernel, filled on the host
struct MeshArrays {
  int ne = 0, nq = 0, nd = 0, nd_mesh = 0, nb = 0;
  mfem::Vector weights, shape, dshape, mesh_dshape, nodes, fields;

  MeshArrays(const std::vector<mfem::ParGridFunction>& u, const mfem::IntegrationRule& ir) {
    mfem::ParFiniteElementSpace& fes = *u[0].ParFESpace();
    mfem::ParMesh& mesh = *fes.GetParMesh();
    const int dim = mesh.Dimension();
    const auto transformation = [&mesh](const int e) {
      return dynamic_cast<mfem::IsoparametricTransformation*>(mesh.GetElementTransformation(e));
    };
    // Tables copied: in the kernel they are read on the device, ReferenceShapes on the host
    const ReferenceShapes shapes(*fes.GetFE(0), ir, true);
    const ReferenceShapes mesh_shapes(*transformation(0)->GetFE(), ir, true);
    this->ne = mesh.GetNE();
    this->nq = ir.GetNPoints();
    this->nd = shapes.dof();
    this->nd_mesh = mesh_shapes.dof();
    this->nb = static_cast<int>(u.size());

    this->weights.SetSize(this->nq);
    this->shape.SetSize(this->nd * this->nq);
    this->dshape.SetSize(this->nd * dim * this->nq);
    this->mesh_dshape.SetSize(this->nd_mesh * dim * this->nq);
    for (int q = 0; q < this->nq; ++q) {
      this->weights(q) = ir.IntPoint(q).weight;
      for (int i = 0; i < this->nd; ++i) this->shape(i + this->nd * q) = shapes.shape(q)[i];
      for (int d = 0; d < dim; ++d) {
        for (int i = 0; i < this->nd; ++i) {
          this->dshape(i + this->nd * (d + dim * q)) = shapes.dshape(q)(i, d);
        }
        for (int a = 0; a < this->nd_mesh; ++a) {
          this->mesh_dshape(a + this->nd_mesh * (d + dim * q)) = mesh_shapes.dshape(q)(a, d);
        }
      }
    }

    this->nodes.SetSize(dim * this->nd_mesh * this->ne);
    this->fields.SetSize(this->nd * this->ne * this->nb);
    mfem::Array<int> dofs;
    mfem::Vector u_e;
    for (int e = 0; e < this->ne; ++e) {
      const mfem::DenseMatrix& x = transformation(e)->GetPointMat();
      for (int a = 0; a < this->nd_mesh; ++a) {
        for (int s = 0; s < dim; ++s) this->nodes(s + dim * (a + this->nd_mesh * e)) = x(s, a);
      }
      fes.GetElementVDofs(e, dofs);
      for (int b = 0; b < this->nb; ++b) {
        u[static_cast<std::size_t>(b)].GetSubVector(dofs, u_e);
        for (int i = 0; i < this->nd; ++i) this->fields(i + this->nd * (e + this->ne * b)) = u_e(i);
      }
    }
  }

  /// Values of the block b at the points of the mesh (before the call of the kernel)
  mfem::Vector values(const int b) const {
    mfem::Vector v(this->ne * this->nq);
    v = 0.;
    for (int e = 0; e < this->ne; ++e) {
      for (int q = 0; q < this->nq; ++q) {
        for (int i = 0; i < this->nd; ++i) {
          v(e * this->nq + q) +=
              this->shape(i + this->nd * q) * this->fields(i + this->nd * (e + this->ne * b));
        }
      }
    }
    return v;
  }
};

/// @brief Constant coefficient: values of one point only
CoefficientValues uniform(const double value) {
  CoefficientValues c;
  c.F.SetSize(1);
  c.F = value;
  c.uniform = true;
  return c;
}

/// @brief Coefficient F(u_b), layout of the integrators: dF[q nb + b], zero for the other blocks
template <class EVAL>
CoefficientValues of_block(const EVAL& eval, const MeshArrays& mesh, const int b) {
  const int npts = mesh.ne * mesh.nq;
  const mfem::Vector u = mesh.values(b), none;
  mfem::Vector dF(npts);
  CoefficientValues c;
  c.F.SetSize(npts);
  eval_at_points(eval, npts, 0., u, none, none, none, &c.F, &dF);
  c.nb = mesh.nb;
  c.var_blk = b;
  c.dF.SetSize(npts * mesh.nb);
  c.dF = 0.;
  for (int q = 0; q < npts; ++q) c.dF(q * mesh.nb + b) = dF(q);
  return c;
}

/// @brief Fick with a constant diffusivity, different on each block
Case fick_constant(const MeshArrays& mesh) {
  Case c;
  for (int b = 0; b < mesh.nb; ++b) {
    const double D = 2. + b;
    c.coefficients.emplace_back(Coefficient(Glossary::Diffusivity, D));
    c.values.push_back(uniform(D));
  }
  return c;
}

/// @brief Fick with the diffusivity D = H(u_b)
Case fick_variable(const MeshArrays& mesh) {
  Case c;
  for (int b = 0; b < mesh.nb; ++b) {
    const double factor = 2. + b;
    c.coefficients.emplace_back(Coefficient(Glossary::Diffusivity, Scheme::Implicit, H(factor)));
    c.values.push_back(of_block(HEval{factor}, mesh, b));
  }
  return c;
}

/// @brief Allen-Cahn: constant mobility and capillary, double well W(u_b)
Case allen_cahn(const MeshArrays& mesh) {
  const double lambda = 0.15;
  const double height = 12.;
  Case c;
  for (int b = 0; b < mesh.nb; ++b) {
    const double M = 1. + b;
    c.coefficients.emplace_back(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(height)),
                                Coefficient(Glossary::Capillary, lambda),
                                Coefficient(Glossary::Mobility, M));
    // Order of AllenCahnForce::Coef: M, lambda, W
    c.values.push_back(uniform(M));
    c.values.push_back(uniform(lambda));
    c.values.push_back(of_block(WEval{height}, mesh, b));
  }
  return c;
}

/// @brief Residual computed by residual_on_mesh: [i + nd (e + ne b)]
template <class Integrand, int DIM>
mfem::Vector kernel_residual(const MeshArrays& mesh, const std::vector<CoefficientValues>& values) {
  // One field and one equation for each block
  mfem::Array<int> blocks(mesh.nb), field_offsets(2);
  for (int b = 0; b < mesh.nb; ++b) blocks[b] = b;
  field_offsets[0] = 0;
  field_offsets[1] = 1;
  mfem::Array<weak_form::CoefficientView> views(static_cast<int>(values.size()));
  for (int i = 0; i < views.Size(); ++i) views[i] = values[static_cast<std::size_t>(i)].view();
  mfem::Vector residual(mesh.nd * mesh.ne * mesh.nb);
  residual = 0.;

  weak_form::ResidualKernelData data;
  data.ne = mesh.ne;
  data.nq = mesh.nq;
  data.nd = mesh.nd;
  data.nd_mesh = mesh.nd_mesh;
  data.weights = mesh.weights.Read();
  data.shape = mesh.shape.Read();
  data.dshape = mesh.dshape.Read();
  data.mesh_dshape = mesh.mesh_dshape.Read();
  data.nodes = mesh.nodes.Read();
  data.nb_fields = mesh.nb;
  data.fields = mesh.fields.Read();
  data.nb_replicas = mesh.nb;
  data.nb_members = 1;
  data.row_blocks = blocks.Read();
  data.point.field_slots = blocks.Read();
  data.point.field_blocks = blocks.Read();
  data.point.field_offsets = field_offsets.Read();
  data.point.nb_fields = 1;
  data.point.coefficients = views.Read();
  data.point.nb_coefficients = views.Size() / mesh.nb;
  data.residual = residual.ReadWrite();
  weak_form::residual_on_mesh<Integrand, DIM, DIM>(data);
  residual.HostRead();
  return residual;
}

/// @brief Residual computed by the integrator, element by element: [i + nd (e + ne b)]
template <class VARS, class Integrator>
mfem::Vector integrator_residual(const std::vector<mfem::ParGridFunction>& u,
                                 const std::vector<Coefficients>& coefficients) {
  const auto integrator = std::make_unique<Integrator>(
      Geometry::Cartesian, 0.1, u, std::vector<mfem::ParGridFunction>{},
      Parameters(std::vector<Parameter>{}), std::vector<VARS*>{}, coefficients);
  integrator->init();

  mfem::ParFiniteElementSpace& fes = *u[0].ParFESpace();
  const int ne = fes.GetNE();
  const int nd = fes.GetFE(0)->GetDof();
  const int nb = static_cast<int>(u.size());
  std::vector<mfem::Vector> u_e(u.size()), r_e(u.size());
  mfem::Array<const mfem::FiniteElement*> el(nb);
  mfem::Array<const mfem::Vector*> elfun(nb);
  mfem::Array<mfem::Vector*> elvect(nb);
  mfem::Array<int> dofs;
  mfem::Vector residual(nd * ne * nb);
  for (int e = 0; e < ne; ++e) {
    fes.GetElementVDofs(e, dofs);
    for (int b = 0; b < nb; ++b) {
      const auto ub = static_cast<std::size_t>(b);
      u[ub].GetSubVector(dofs, u_e[ub]);
      el[b] = fes.GetFE(e);
      elfun[b] = &u_e[ub];
      elvect[b] = &r_e[ub];
    }
    integrator->AssembleElementVector(el, *fes.GetElementTransformation(e), elfun, elvect);
    for (int b = 0; b < nb; ++b) {
      for (int i = 0; i < nd; ++i) residual(i + nd * (e + ne * b)) = (*elvect[b])(i);
    }
  }
  return residual;
}

/// @brief residual_on_mesh = PointIntegrator::AssembleElementVector, on each element
template <class VARS, class Integrator, class Integrand, int DIM>
void check_residual(const std::vector<mfem::ParGridFunction>& u, const mfem::IntegrationRule& ir,
                    Case (*make_case)(const MeshArrays&)) {
  const MeshArrays mesh(u, ir);
  const Case c = make_case(mesh);
  const mfem::Vector expected = integrator_residual<VARS, Integrator>(u, c.coefficients);
  const mfem::Vector residual = kernel_residual<Integrand, DIM>(mesh, c.values);
  REQUIRE(residual.Size() == expected.Size());
  const double largest = expected.Normlinf();
  REQUIRE(largest > 0.);
  double difference = 0.;
  for (int i = 0; i < residual.Size(); ++i) {
    difference = std::max(difference, std::abs(residual(i) - expected(i)));
  }
  CHECK_THAT(difference, WithinAbs(0., 1.e-12 * largest));
}

/// @brief Fick and Allen-Cahn on one mesh: orders 1 and 2, one and three blocks
template <int DIM, class VARS>
void check_mesh(mfem::Mesh mesh) {
  mesh.Transform(move_nodes);
  mfem::ParMesh pmesh(MPI_COMM_WORLD, mesh);
  for (const int order : {1, 2}) {
    const mfem::H1_FECollection fec(order, DIM);
    mfem::ParFiniteElementSpace fes(&pmesh, &fec);
    // Rule of SlothNLFormIntegrator::integration_rule
    const mfem::IntegrationRule& ir = mfem::IntRules.Get(
        fes.GetFE(0)->GetGeomType(), 2 * order + fes.GetElementTransformation(0)->OrderW());
    for (const int nb : {1, 3}) {
      CAPTURE(DIM, order, nb);
      const std::vector<mfem::ParGridFunction> u = unknowns(fes, nb);
      using Fick = physics::FickIntegrator<VARS>;
      using AllenCahn = physics::AllenCahnIntegrator<VARS>;
      {
        INFO("Fick, constant diffusivity");
        check_residual<VARS, Fick, physics::DiffusionFlux, DIM>(u, ir, fick_constant);
      }
      {
        INFO("Fick, diffusivity H(u)");
        check_residual<VARS, Fick, physics::DiffusionFlux, DIM>(u, ir, fick_variable);
      }
      {
        INFO("Allen-Cahn");
        check_residual<VARS, AllenCahn, physics::AllenCahnForce, DIM>(u, ir, allen_cahn);
      }
    }
  }
}
}  // namespace

TEST_CASE("residual_on_mesh: same residual as PointIntegrator", "[Integrators]") {
  using mfem::Element;
  using mfem::Mesh;
  SECTION("Segments") { check_mesh<1, Sloth1D::VARS>(Mesh::MakeCartesian1D(6)); }
  SECTION("Triangles") {
    check_mesh<2, Sloth2D::VARS>(Mesh::MakeCartesian2D(3, 3, Element::TRIANGLE));
  }
  SECTION("Quadrilaterals") {
    check_mesh<2, Sloth2D::VARS>(Mesh::MakeCartesian2D(3, 3, Element::QUADRILATERAL));
  }
  SECTION("Tetrahedra") {
    check_mesh<3, Sloth3D::VARS>(Mesh::MakeCartesian3D(2, 2, 2, Element::TETRAHEDRON));
  }
  SECTION("Hexahedra") {
    check_mesh<3, Sloth3D::VARS>(Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON));
  }
}
