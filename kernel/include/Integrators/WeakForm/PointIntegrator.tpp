/**
 * @file PointIntegrator.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Integrator of a physics described by the weak form of its equations at the integration
 * points: one element loop for all the equations of its system
 * @version 0.1
 * @date 2026-12-13
 *
 * @copyright CEA (C) 2026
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

#include <cstddef>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "Integrators/WeakForm/PointContributions.hpp"
#include "Integrators/WeakForm/PointIntegrator.hpp"
#include "Integrators/WeakForm/ResidualKernel.hpp"
#include "MAToolsProfiling/MATimersAPI.hxx"

namespace weak_form {

/**
 * @brief Integrator of the physics in the domain.
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @param geometry Geometry of the problem
 * @param time_step Time step given to the integrator
 * @param u_old Unknowns at the beginning of the step, one per block
 * @param aux_old Auxiliary variables at the beginning of the step
 * @param params Parameters of the operator
 * @param auxvars Auxiliary variables
 * @param coefficients Coefficients of each block
 */
template <class VARS, PhysicsSystem Physics>
PointIntegrator<VARS, Physics>::PointIntegrator(Geometry geometry, const double time_step,
                                                const std::vector<mfem::ParGridFunction>& u_old,
                                                const std::vector<mfem::ParGridFunction>& aux_old,
                                                const Parameters& params,
                                                std::vector<VARS*> auxvars,
                                                const std::vector<Coefficients>& coefficients)
    : Base(geometry, time_step, u_old, aux_old, params, std::move(auxvars), coefficients,
           Physics::name, kNbEquations, uses_gradients<Physics>(), on_boundary<Physics>()) {}

/**
 * @brief Integrator of the physics on a boundary (Physics::on_boundary).
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @param geometry Geometry of the problem
 * @param time_step Time step given to the integrator
 * @param u_old Unknowns at the beginning of the step, one per block
 * @param aux_old Auxiliary variables at the beginning of the step
 * @param params Parameters of the operator
 * @param auxvars Auxiliary variables
 * @param coefficients Coefficients of each block
 * @param block Block of the boundary condition
 * @param bdr_id Boundary
 */
template <class VARS, PhysicsSystem Physics>
PointIntegrator<VARS, Physics>::PointIntegrator(Geometry geometry, const double time_step,
                                                const std::vector<mfem::ParGridFunction>& u_old,
                                                const std::vector<mfem::ParGridFunction>& aux_old,
                                                const Parameters& params,
                                                std::vector<VARS*> auxvars,
                                                const std::vector<Coefficients>& coefficients,
                                                const unsigned int block, const unsigned int bdr_id)
  requires(on_boundary<Physics>())
    : PointIntegrator(geometry, time_step, u_old, aux_old, params, std::move(auxvars),
                      coefficients) {
  this->boundary_block_ = static_cast<int>(block);
  this->bdr_id_ = static_cast<int>(bdr_id);
}

/**
 * @brief True if the physics implements the theta-scheme (Physics::supports_theta, false by
 * default).
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @return True if theta may differ from 1
 */
template <class VARS, PhysicsSystem Physics>
bool PointIntegrator<VARS, Physics>::supports_theta() const {
  if constexpr (requires { Physics::supports_theta; }) {
    return Physics::supports_theta;
  } else {
    return false;
  }
}

/**
 * @brief Variable whose time derivative is held by each row, for the split systems solved with an
 * explicit scheme (Physics::time_derivative_map, none by default).
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @return Pairs (row, variable)
 */
template <class VARS, PhysicsSystem Physics>
std::vector<std::pair<int, int>> PointIntegrator<VARS, Physics>::time_derivative_map() const {
  const Blocks blocks(static_cast<int>(this->nb_blk_));
  if constexpr (requires { Physics::time_derivative_map(blocks); }) {
    return Physics::time_derivative_map(blocks);
  } else {
    return {};
  }
}

//////////////////////////////////////////////////////////////////////////////
// Composition of the system
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Builds the system of the physics, sets up its equations and declares the coefficients
 * evaluated at all the integration points of the local mesh.
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::init() {
  int dim = 0;
  if (!this->u_old_.empty()) {
    const mfem::ParMesh& mesh = *this->u_old_[0].ParFESpace()->GetParMesh();
    dim = mesh.Dimension();
    MFEM_VERIFY(mesh.SpaceDimension() == VARS::dimension,
                "Error in " + this->integrator_name_ + ": dimension of the mesh (" +
                    std::to_string(mesh.SpaceDimension()) +
                    ") different from the dimension of the variables (" +
                    std::to_string(VARS::dimension) + ").");
  }
  this->system_.emplace(make_system<Physics>(
      Blocks(static_cast<int>(this->nb_blk_), this->boundary_block_, dim, this->geometry_),
      this->params_));
  if constexpr (requires { Physics::check(this->coefficients_); }) {
    Physics::check(this->coefficients_);
  }
  this->for_each_equations([this](const auto& equations, EquationsData& data) {
    this->setup_equations(equations_decl(equations), data);
  });
  this->init_coefficients();
}

/**
 * @brief Calls f(equations, data) for each Equations of the system.
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @tparam F Type of the function
 * @param f Function to call
 */
template <class VARS, PhysicsSystem Physics>
template <class F>
void PointIntegrator<VARS, Physics>::for_each_equations(F&& f) {
  this->for_each_equations(std::forward<F>(f), std::make_index_sequence<kNbEquations>{});
}

/**
 * @brief Calls f(equations, data) for the Equations I of the system.
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @tparam F Type of the function
 * @tparam I Indices of the Equations
 * @param f Function to call
 */
template <class VARS, PhysicsSystem Physics>
template <class F, std::size_t... I>
void PointIntegrator<VARS, Physics>::for_each_equations(F&& f, std::index_sequence<I...>) {
  (f(std::get<I>(this->system_->equations), this->equations_data_[I]), ...);
}

//////////////////////////////////////////////////////////////////////////////
// Residual of all the elements, before the assembly
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Before each assembly: coefficients on the local mesh then, for a residual, residual of all
 * the elements if it can be computed on the mesh.
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @param fes Finite element space of each block
 * @param x Local dofs of each block
 * @param assembly Residual or Jacobian
 * @param bdr_marker Boundary attributes of a boundary integrator, nullptr in the domain
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::prepare_quadrature_points(
    const mfem::Array<mfem::FiniteElementSpace*>& fes, const mfem::BlockVector& x,
    const typename SlothNLFormIntegrator<VARS>::Assembly assembly,
    const mfem::Array<int>* bdr_marker) {
  Base::prepare_quadrature_points(fes, x, assembly, bdr_marker);
  this->mesh_residual_.clear();
  if (assembly == SlothNLFormIntegrator<VARS>::Assembly::Residual) {
    this->compute_residual_on_mesh(fes, x);
  }
}

/**
 * @brief Residual of all the elements by residual_on_mesh, once for each Equations of the system.
 * Nothing is done if it must be computed element by element.
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @param fes Finite element space of each block
 * @param x Local dofs of each block
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::compute_residual_on_mesh(
    const mfem::Array<mfem::FiniteElementSpace*>& fes, const mfem::BlockVector& x) {
  if constexpr (!on_boundary<Physics>()) {
    if (!this->prepare_residual_on_mesh(fes, x)) return;
    Catch_Time_Section("PointIntegrator::residual_on_mesh");
    const ResidualKernelData mesh = this->mesh_residual_.start();
    this->for_each_equations([&](const auto& equations, const EquationsData& data) {
      using Integrand = typename std::decay_t<decltype(equations)>::IntegrandType;
      residual_on_mesh<Integrand, VARS::dimension, kGradientDim>(
          this->residual_kernel_data(mesh, data));
    });
    this->mesh_residual_.finish();
  }
}

//////////////////////////////////////////////////////////////////////////////
// Assembly
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Residual of all the equations: at each point, R(psi) of each replica added to its row,
 * elvect += w (R.psi psi + R.grad_psi . grad(psi)).
 *
 * The residual already computed on the mesh (compute_residual_on_mesh) is only copied.
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @param elfun Element dofs of each block
 * @param elvect Element residual of each block
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun, const mfem::Array<mfem::Vector*>& elvect) {
  if (this->mesh_residual_.available()) {
    for (int b = 0; b < el.Size(); ++b) {
      this->mesh_residual_.copy_element(b, Tr.ElementNo, *elvect[b]);
    }
    return;
  }

  const int dim = Tr.GetSpaceDim();
  const mfem::IntegrationRule& ir = this->shared_integration_rule(el, Tr);
  for (int b = 0; b < el.Size(); ++b) {
    elvect[b]->SetSize(el[b]->GetDof());
    *elvect[b] = 0.;
  }
  this->geometry_at_points_.compute(Tr, ir);
  this->prepare_element(el, Tr, elfun, ir, false);
  this->prepare_block_shapes(el, ir, dim);
  this->start_lumped_masses(el);

  for (int q = 0; q < ir.GetNPoints(); ++q) {
    this->calc_block_shapes(q);
    this->interpolate_fields(dim);
    const double w = this->point_weight(Tr, q);
    this->for_each_equations([&](const auto& equations, const EquationsData& data) {
      using Integrand = typename std::decay_t<decltype(equations)>::IntegrandType;
      for (int r = 0; r < data.rows.size(); ++r) {
        const int row = data.rows.block(r);
        const Point<Integrand> p(data.point_data[static_cast<std::size_t>(r)], q);
        if (data.lumped) {
          this->add_lumped_mass(p, data, r, w);
          continue;
        }
        WeakForm R;
        Integrand::residual(p, R);
        add_point_residual<kGradientDim>(R, w, elvect[row]->Size(),
                                         this->block_shape(row).GetData(),
                                         this->block_dshape(row).GetData(), elvect[row]->GetData());
      }
    });
  }
  this->add_lumped_residual(elvect);
}

/**
 * @brief Jacobian of all the equations: at each point, the derivative given by Integrand::jacobian
 * for each replica and each column block is added to the block (row, column).
 *
 * The blocks which may receive a contribution are always sized, so that the sparsity does not
 * depend on the values (see complete_element_matrices). The others stay empty.
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @param el Finite element of each block
 * @param Tr Transformation of the element
 * @param elfun Element dofs of each block
 * @param elmats Element matrices (row, column)
 */
template <class VARS, PhysicsSystem Physics>
void PointIntegrator<VARS, Physics>::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr,
    const mfem::Array<const mfem::Vector*>& elfun,
    const mfem::Array2D<mfem::DenseMatrix*>& elmats) {
  const int nb = el.Size();
  const int dim = Tr.GetSpaceDim();
  const mfem::IntegrationRule& ir = this->shared_integration_rule(el, Tr);
  for (int b = 0; b < nb; ++b) {
    for (int j = 0; j < nb; ++j) elmats(b, j)->SetSize(0, 0);
  }
  this->geometry_at_points_.compute(Tr, ir);
  this->prepare_element(el, Tr, elfun, ir, true);
  this->prepare_block_shapes(el, ir, dim);
  this->start_lumped_masses(el);

  for (int q = 0; q < ir.GetNPoints(); ++q) {
    this->calc_block_shapes(q);
    this->interpolate_fields(dim);
    const double w = this->point_weight(Tr, q);
    this->for_each_equations([&](const auto& equations, const EquationsData& data) {
      using Integrand = typename std::decay_t<decltype(equations)>::IntegrandType;
      if constexpr (has_jacobian<Integrand>()) {
        for (int r = 0; r < data.rows.size(); ++r) {
          const int row = data.rows.block(r);
          const Point<Integrand> p(data.point_data[static_cast<std::size_t>(r)], q);
          if (data.lumped) {
            this->add_lumped_mass(p, data, r, w);
            continue;
          }
          const int* field_blocks = data.field_blocks.data() + r * data.nb_members;
          const int* field_offsets = data.field_offsets.data();
          for (int j = 0; j < nb; ++j) {
            WeakFormDerivative dR;
            const Column<Integrand> col(j, field_blocks, field_offsets, data.nb_fields);
            if (!Integrand::jacobian(p, col, dR)) continue;
            mfem::DenseMatrix& elmat = *elmats(row, j);
            if (elmat.Height() == 0) {
              elmat.SetSize(el[row]->GetDof(), el[j]->GetDof());
              elmat = 0.;
            }
            add_point_jacobian<kGradientDim>(
                dR, w, elmat.Height(), this->block_shape(row).GetData(),
                this->block_dshape(row).GetData(), elmat.Width(), this->block_shape(j).GetData(),
                this->block_dshape(j).GetData(), elmat.GetData());
          }
        }
      }
    });
  }
  this->complete_element_matrices(el, elmats);
}

/**
 * @brief Lumped mass term at the point: m_a += w c psi_a, c = dR.psi.du given by
 * Integrand::jacobian on the column of the field of the replica r.
 *
 * @tparam VARS Variables of the problem
 * @tparam Physics Physics of the integrator
 * @tparam Integrand Integrand of the equations
 * @param p Point
 * @param data Data of the equations
 * @param r Replica
 * @param w Weight of the point
 */
template <class VARS, PhysicsSystem Physics>
template <class Integrand>
void PointIntegrator<VARS, Physics>::add_lumped_mass(const Point<Integrand>& p,
                                                     const EquationsData& data, const int r,
                                                     const double w) {
  if constexpr (has_jacobian<Integrand>()) {
    const int* field_blocks = data.field_blocks.data() + r * data.nb_members;
    const Column<Integrand> col(field_blocks[0], field_blocks, data.field_offsets.data(),
                                data.nb_fields);
    WeakFormDerivative dR;
    if (!Integrand::jacobian(p, col, dR)) return;
    data.lumped_mass[static_cast<std::size_t>(r)].Add(w * dR.psi.du,
                                                      this->block_shape(data.rows.block(r)));
  }
}

//////////////////////////////////////////////////////////////////////////////
// Variants of a physics
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Integrator of the first variant of a physics whose applies(coefficients) is true, else of
 * the last variant.
 *
 * @tparam VARS Variables of the problem
 * @tparam First First variant
 * @tparam Others Other variants
 * @param geometry Geometry of the problem
 * @param time_step Time step given to the integrator
 * @param u_old Unknowns at the beginning of the step, one per block
 * @param aux_old Auxiliary variables at the beginning of the step
 * @param params Parameters of the operator
 * @param auxvars Auxiliary variables
 * @param coefficients Coefficients of each block
 * @return New integrator, owned by the caller
 */
template <class VARS, PhysicsSystem First, PhysicsSystem... Others>
SlothNLFormIntegrator<VARS>* make_integrator(Geometry geometry, const double time_step,
                                             const std::vector<mfem::ParGridFunction>& u_old,
                                             const std::vector<mfem::ParGridFunction>& aux_old,
                                             const Parameters& params, std::vector<VARS*> auxvars,
                                             const std::vector<Coefficients>& coefficients) {
  if constexpr (sizeof...(Others) == 0) {
    return new PointIntegrator<VARS, First>(geometry, time_step, u_old, aux_old, params, auxvars,
                                            coefficients);
  } else {
    if (First::applies(coefficients)) {
      return new PointIntegrator<VARS, First>(geometry, time_step, u_old, aux_old, params, auxvars,
                                              coefficients);
    }
    return make_integrator<VARS, Others...>(geometry, time_step, u_old, aux_old, params, auxvars,
                                            coefficients);
  }
}

}  // namespace weak_form
