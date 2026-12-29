/**
 * @file PointIntegrator.hpp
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
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

#include "Coefficients/Coefficients.hpp"
#include "Integrators/WeakForm/Composition.hpp"
#include "Integrators/WeakForm/Point.hpp"
#include "Integrators/WeakForm/PointIntegratorBase.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

namespace weak_form {

/**
 * @brief Integrator of the physics Physics (see Composition.hpp): the equations of its system are
 * assembled in one pass over the integration points of each element.
 *
 * At each point, the fields of all the equations (unknowns at their instant) are interpolated
 * once; for each equation and each replica, Integrand::residual gives the weak form added to its
 * row, and Integrand::jacobian is called for each column block, the block (row, column) being
 * added if it returns true. The coefficients are declared at init() with prepare_on_mesh.
 */
template <class VARS, PhysicsSystem Physics>
class PointIntegrator : public PointIntegratorBase<VARS> {
 public:
  PointIntegrator(Geometry geometry, const double time_step,
                  const std::vector<mfem::ParGridFunction>& u_old,
                  const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
                  std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients);

  PointIntegrator(Geometry geometry, const double time_step,
                  const std::vector<mfem::ParGridFunction>& u_old,
                  const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
                  std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients,
                  const unsigned int block, const unsigned int bdr_id)
    requires(on_boundary<Physics>());

  void init() override;
  bool supports_theta() const override;

  std::vector<std::pair<int, int>> time_derivative_map() const override;

  void prepare_quadrature_points(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                                 const mfem::BlockVector& x,
                                 const typename SlothNLFormIntegrator<VARS>::Assembly assembly,
                                 const mfem::Array<int>* bdr_marker) override;

  void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el,
                             mfem::ElementTransformation& Tr,
                             const mfem::Array<const mfem::Vector*>& elfun,
                             const mfem::Array<mfem::Vector*>& elvect) override;
  void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                           mfem::ElementTransformation& Tr,
                           const mfem::Array<const mfem::Vector*>& elfun,
                           const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;

 private:
  using Base = PointIntegratorBase<VARS>;
  using typename Base::EquationsData;
  static_assert(!on_boundary<Physics>() || !uses_gradients<Physics>(),
                "PointIntegrator: a boundary physics must declare uses_gradients = false");
  using SystemType = decltype(make_system<Physics>(std::declval<const Blocks&>(),
                                                   std::declval<const Parameters&>()));
  using EquationsTuple = decltype(std::declval<SystemType>().equations);
  static constexpr std::size_t kNbEquations = std::tuple_size_v<EquationsTuple>;
  /// Dimension of the gradients in the contributions of a point (0: physics without gradients)
  static constexpr int kGradientDim = uses_gradients<Physics>() ? VARS::dimension : 0;

  std::optional<SystemType> system_;

  void compute_residual_on_mesh(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                                const mfem::BlockVector& x);

  template <class Integrand>
  void add_lumped_mass(const Point<Integrand>& p, const EquationsData& data, const int r,
                       const double w);

  template <class F>
  void for_each_equations(F&& f);
  template <class F, std::size_t... I>
  void for_each_equations(F&& f, std::index_sequence<I...>);
};

/**
 * @brief Integrator of the first variant of a physics whose applies(coefficients) is true, else
 * of the last variant (default, without applies). Chosen once, at the construction.
 */
template <class VARS, PhysicsSystem First, PhysicsSystem... Others>
SlothNLFormIntegrator<VARS>* make_integrator(Geometry geometry, const double time_step,
                                             const std::vector<mfem::ParGridFunction>& u_old,
                                             const std::vector<mfem::ParGridFunction>& aux_old,
                                             const Parameters& params, std::vector<VARS*> auxvars,
                                             const std::vector<Coefficients>& coefficients);

}  // namespace weak_form

#include "Integrators/WeakForm/PointIntegrator.tpp"
