/**
 * @file Projection.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Lumped L2 projections of quantities computed at the points: elastic energy density
 * (ElasticEnergy)
 * @version 0.1
 * @date 2026-12-16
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

#include <string>
#include <vector>

#include "Physics/Vocabulary.hpp"
#include "mfem/linalg/kernels.hpp"  // NOLINT [CalcEigenvalues, not included by mfem.hpp]

namespace physics {

/**
 * @brief Mass term of the block u, linear in u:
 *   R(psi) = integral of u psi,
 * assembled lumped (Equations::lumped): R_a = m_a u_a, m_a = integral of psi_a.
 * Field u: the unknown.
 */
struct Mass {
  enum Field { u };

  MFEM_HOST_DEVICE static void residual(const Point<Mass>& p, WeakForm& R) {
    R.psi = p.value(u);
  }

  /// Column u: dR = integral of du psi
  MFEM_HOST_DEVICE static bool jacobian(const Point<Mass>& p, const Column<Mass>& col,
                                        WeakFormDerivative& dR) {
    if (!col.is(u)) return false;
    dR.psi.du = 1.;
    return true;
  }
};

/**
 * @brief Elastic energy density of the displacement (auxiliary components ux, uy, uz),
 * eps = sym(grad u):
 *   R(psi) = - integral of q(eps) psi,
 *   q = lambda/2 tr(eps)^2 + mu eps : eps (energy),
 *   q = lambda/2 <tr(eps)>+^2 + mu sum_a <eps_a>+^2 (spectral_split, eps_a eigenvalues of eps),
 *   q = (lambda + 2 mu / 3) tr(eps) (hydrostatic_stress, plane strain in 2D: sigma_zz =
 *       lambda tr(eps)).
 * q does not depend on the unknowns.
 */
struct ElasticEnergyDensity {
  enum Field {};
  enum Coef { lambda, mu, spectral_split, hydrostatic_stress };
  enum Aux { ux, uy, uz };

  MFEM_HOST_DEVICE static double positive(const double x) { return x > 0. ? x : 0.; }

  /// Quantity q at the point
  MFEM_HOST_DEVICE static double quantity(const Point<ElasticEnergyDensity>& p) {
    const int dim = p.dim();
    MFEM_ASSERT_KERNEL(dim == 2 || dim == 3, "ElasticEnergyDensity: dimension 2 or 3 expected");
    const Aux components[3] = {ux, uy, uz};
    Vector3 grad_u[3];  // grad_u[i][j] = d_j u_i
    for (int i = 0; i < dim; ++i) grad_u[i] = p.grad_aux(components[i]);
    double eps[9] = {};  // dim x dim, symmetric (column-major for mfem::kernels)
    double tr = 0.;
    for (int i = 0; i < dim; ++i) {
      for (int j = 0; j < dim; ++j) eps[i + j * dim] = 0.5 * (grad_u[i][j] + grad_u[j][i]);
      tr += eps[i + i * dim];
    }
    const double l = p.coef(lambda);
    const double m = p.coef(mu);
    if (p.coef(hydrostatic_stress) != 0.) return (l + 2. * m / 3.) * tr;
    if (p.coef(spectral_split) == 0.) {
      double eps_eps = 0.;
      for (int k = 0; k < dim * dim; ++k) eps_eps += eps[k] * eps[k];
      return 0.5 * l * tr * tr + m * eps_eps;
    }
    double eigenvalues[3] = {0., 0., 0.};
    double eigenvectors[9];
    if (dim == 2) {
      mfem::kernels::CalcEigenvalues<2>(eps, eigenvalues, eigenvectors);
    } else {
      mfem::kernels::CalcEigenvalues<3>(eps, eigenvalues, eigenvectors);
    }
    double q = 0.5 * l * positive(tr) * positive(tr);
    for (int a = 0; a < dim; ++a) q += m * positive(eigenvalues[a]) * positive(eigenvalues[a]);
    return q;
  }

  MFEM_HOST_DEVICE static void residual(const Point<ElasticEnergyDensity>& p, WeakForm& R) {
    R.psi = -quantity(p);
  }

  /// No dependence on the unknowns
  MFEM_HOST_DEVICE static bool jacobian(const Point<ElasticEnergyDensity>&,
                                        const Column<ElasticEnergyDensity>&,
                                        WeakFormDerivative&) {
    return false;
  }
};

/**
 * @brief Lumped L2 projection of the elastic energy density (or of the hydrostatic stress) on one
 * block: m_a q_a = integral of q(eps) psi_a. Displacement components: auxiliary variables of
 * symbols "ux", "uy" (, "uz"). Lame parameters (LameFirstParameter, ShearModulus) of the block.
 * Parameters "elastic_split" (none or spectral) and "quantity" (energy or hydrostatic_stress).
 * Cartesian geometry.
 */
struct ElasticEnergy {
  static constexpr const char* name = "ElasticEnergy";

  static auto system(const Blocks& blocks, const Parameters& params) {
    MFEM_VERIFY(blocks.geometry() == Geometry::Cartesian,
                "ElasticEnergy integrator: only the Cartesian geometry is available.");
    MFEM_VERIFY(blocks.nb() == 1, "ElasticEnergy integrator: one variable is expected.");
    MFEM_VERIFY(blocks.dim() == 2 || blocks.dim() == 3,
                "ElasticEnergy integrator: dimension 2 or 3 expected.");
    const auto split = params.get_param_value_or_default<std::string>("elastic_split", "none");
    MFEM_VERIFY(split == "none" || split == "spectral",
                "ElasticEnergy integrator: unknown elastic split '"
                    << split << "' (expected 'none' or 'spectral').");
    const auto quantity = params.get_param_value_or_default<std::string>("quantity", "energy");
    MFEM_VERIFY(quantity == "energy" || quantity == "hydrostatic_stress",
                "ElasticEnergy integrator: unknown quantity '"
                    << quantity << "' (expected 'energy' or 'hydrostatic_stress').");
    std::vector<AuxDecl> displacement = {AuxWithSymbol("ux"), AuxWithSymbol("uy")};
    if (blocks.dim() == 3) displacement.push_back(AuxWithSymbol("uz"));
    const Family q = blocks.all();
    return System{
        Equations<Mass>{.rows = q, .fields = {Current(q)}, .lumped = true},
        Equations<ElasticEnergyDensity>{
            .rows = q,
            .fields = {},
            .coefficients = {Coefficient(GlossaryType::LameFirstParameter).value_only(),
                             Coefficient(GlossaryType::ShearModulus).value_only(),
                             Constant(split == "spectral" ? 1. : 0.).value_only(),
                             Constant(quantity == "hydrostatic_stress" ? 1. : 0.).value_only()},
            .aux = std::move(displacement)}};
  }
};

template <class VARS>
using ElasticEnergyIntegrator = PointIntegrator<VARS, ElasticEnergy>;

}  // namespace physics
