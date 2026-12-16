/**
 * @file Elasticity.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Linear elasticity, one block per displacement component
 * @version 0.1
 * @date 2026-12-14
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

#include "Physics/Vocabulary.hpp"

namespace physics {

/**
 * @brief Row i of linear elasticity (displacement component u_i):
 *   R(psi) = integral of sigma_i . grad(psi),
 *   sigma_i = mu (grad(u_i) + d_i u) + lambda div(u) e_i,  d_i u = (d_i u_0, d_i u_1, ...).
 * Field u: all the components (All). lambda and mu are not derived.
 */
struct ElasticStress {
  enum Field { u };
  enum Coef { lambda, mu };

  MFEM_HOST_DEVICE static void residual(const Point<ElasticStress>& p, WeakForm& R) {
    const int i = p.replica();
    double div = 0.;
    Vector3 di_u;
    for (int c = 0; c < p.dim(); ++c) {
      const Vector3 grad_c = p.grad(u, c);
      div += grad_c[c];
      di_u[c] = grad_c[i];
    }
    R.grad_psi = p.coef(mu) * (p.grad(u, i) + di_u);
    R.grad_psi[i] += p.coef(lambda) * div;
  }

  /// Column of the component k: d sigma_i / d(grad u_k) = mu (delta_ik I + e_k e_i^T)
  /// + lambda e_i e_k^T
  MFEM_HOST_DEVICE static bool jacobian(const Point<ElasticStress>& p,
                                        const Column<ElasticStress>& col,
                                        WeakFormDerivative& dR) {
    const int k = col.member(u);
    if (k < 0) return false;
    const int i = p.replica();
    dR.grad_psi.grad_du = p.coef(mu) * unit_matrix(k, i) + p.coef(lambda) * unit_matrix(i, k);
    if (i == k) dR.grad_psi.grad_du += p.coef(mu) * identity();
    return true;
  }
};

/// Linear elasticity: one block per displacement component (as many blocks as the dimension),
/// Cartesian geometry; Lame parameters of the block 0 for all the rows
struct LinearElasticity {
  static constexpr const char* name = "LinearElasticity";

  static auto system(const Blocks& blocks) {
    MFEM_VERIFY(blocks.geometry() == Geometry::Cartesian,
                "LinearElasticity integrator: only the Cartesian geometry is available.");
    MFEM_VERIFY(blocks.nb() == blocks.dim(),
                "LinearElasticity integrator: one variable per displacement component is expected ("
                    << blocks.dim() << " variables in dimension " << blocks.dim() << ", "
                    << blocks.nb() << " given). Please check your data.");
    const Family u = blocks.all();
    const Family first = blocks.range(0, 1);
    return System{Equations<ElasticStress>{
        .rows = u,
        .fields = {All(u)},
        .coefficients = {
            Coefficient(GlossaryType::LameFirstParameter).from_block(first).value_only(),
            Coefficient(GlossaryType::ShearModulus).from_block(first).value_only()}}};
  }
};

template <class VARS>
using LinearElasticityIntegrator = PointIntegrator<VARS, LinearElasticity>;

}  // namespace physics
