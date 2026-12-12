/**
 * @file AdvectionBoundaryNLFormIntegrator.hpp
 * @author Tom Schnetz (tom.schnetz@cea.fr)
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Inflow/outflow boundary term of the conservative advection operator div(v u)
 * @version 0.5
 * @date 2026-10-17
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

#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Integrators/Terms/AdvectionTerms.hpp"
#include "Integrators/VelocityField.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Upwinded boundary term of the advection operator on boundary bdr_id:
 *
 *   R_r  = ( (v.n)^+ u_c + (v.n)^- u_in , psi_r )_Gamma
 *   J_rc = ( (v.n)^+ phi_c, psi_r )_Gamma
 *
 * with (a)^+ = max(a, 0), (a)^- = min(a, 0):
 *  - outflow (v.n > 0): the interior value u_c leaves the domain,
 *  - inflow  (v.n < 0): the incoming flux (v.n) u_in is imposed.
 *
 * v is given by the (domain) velocity coefficients of the advected block (see VelocityField:
 * Velocity_X/Y/Z or v = alpha grad(a)), u_in by the Inflow coefficient attached to the
 * boundary. Both can depend on the coordinates, the time and the auxiliary variables, not on the
 * unknowns.
 *
 * The integrator is added automatically (see OperatorBase::build_rhs_nonlinear_form) on each
 * boundary holding an Inflow coefficient. Default: r = c = block.
 * See AdvectionBoundaryCH for the split Cahn-Hilliard case.
 *
 * @tparam VARS Template parameter defining the variables used in the integrator.
 */
template <class VARS>
class AdvectionBoundaryNLFormIntegrator : public SlothNLFormIntegrator<VARS> {
 private:
  /// Base class of the nonlinear integrators of SLOTH
  using SlothNLBase = SlothNLFormIntegrator<VARS>;

  // Work arrays reused across elements and integration points
  std::vector<mfem::Vector> shape_;  ///< shape functions of each block at a point
  std::vector<double> u_values_;     ///< [u_0..u_{n-1}, u_old_0..u_old_{n-1}] at a point
  std::vector<double> aux_values_;   ///< auxiliary fields at a point
  mfem::Vector nor_;
  mfem::Vector v_;
  /// (v.n) / |J|, u_var_old and imposed value at the integration points of the current boundary
  /// element (see boundary_values_at_points)
  std::vector<double> vn_at_points_, u_old_at_points_, inflow_values_;

  /// Velocity and inflow value at the integration points of the current boundary element, when
  /// all the blocks have the same finite element: v_d at point q = velocity_at_points_(d, q)
  mfem::DenseMatrix velocity_at_points_;
  CoefficientAtPoints inflow_at_points_;
  /// Velocity component or prefactor at the integration points (see
  /// SlothNLFormIntegrator::eval_coefficient_at_points)
  CoefficientAtPoints coefficient_at_points_;
  mfem::Vector grad_;  ///< gradient of the auxiliary variable (Gradient mode)

  void prepare_element(const mfem::Array<const mfem::FiniteElement*>& el,
                       mfem::ElementTransformation& Tr);
  bool values_at_points(const mfem::Array<const mfem::FiniteElement*>& el,
                        mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
                        const mfem::Array<const mfem::Vector*>& elfun, const bool with_inflow);
  void boundary_values_at_points(const mfem::Array<const mfem::FiniteElement*>& el,
                                 mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
                                 const mfem::Array<const mfem::Vector*>& elfun,
                                 const bool by_element, const bool with_inflow);
  AdvectionBoundaryTerm boundary_term() const;
  static const mfem::IntegrationRule& get_integration_rule(
      const mfem::Array<const mfem::FiniteElement*>& el, const mfem::ElementTransformation& Tr);

 protected:
  std::vector<mfem::ParGridFunction> vaux_gf_;
  const unsigned int vel_blk_;     ///< block holding the Velocity coefficients
  const unsigned int row_blk_;     ///< residual row receiving the boundary term
  const unsigned int var_blk_;     ///< advected variable
  const unsigned int inflow_blk_;  ///< block holding the Inflow coefficient
  const unsigned int bdr_id_;      ///< boundary id

  int sdim_{0};
  VelocityField velocity_;
  Coefficient inflow_;
  bool needs_aux_{false};
  double inflow_time_{0.};  ///< time of the inflow coefficient saved by set_theta_time()
  void set_theta_time();
  void restore_time();

  void get_coefficients() override;

  AdvectionBoundaryNLFormIntegrator(Geometry geometry, const double time_step,
                                    const std::vector<mfem::ParGridFunction>& u_old,
                                    const std::vector<mfem::ParGridFunction>& aux_old,
                                    const Parameters& params, std::vector<VARS*> auxvars,
                                    const std::vector<Coefficients>& coefficients,
                                    const unsigned int vel_blk, const unsigned int row_blk,
                                    const unsigned int var_blk, const unsigned int inflow_blk,
                                    const unsigned int bdr_id);

 public:
  AdvectionBoundaryNLFormIntegrator(Geometry geometry, const double time_step,
                                    const std::vector<mfem::ParGridFunction>& u_old,
                                    const std::vector<mfem::ParGridFunction>& aux_old,
                                    const Parameters& params, std::vector<VARS*> auxvars,
                                    const std::vector<Coefficients>& coefficients,
                                    const unsigned int block, const unsigned int bdr_id);

  void init() override;
  /// Theta-scheme: outflow with theta u + (1 - theta) u_old, inflow value at t^{n + theta}
  bool supports_theta() const override { return true; }

  void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el,
                             mfem::ElementTransformation& Tr,
                             const mfem::Array<const mfem::Vector*>& elfun,
                             const mfem::Array<mfem::Vector*>& elvec) override;

  void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                           mfem::ElementTransformation& Tr,
                           const mfem::Array<const mfem::Vector*>& elfun,
                           const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;
  /// Theta-scheme: the coefficients prepared at all the quadrature points of the mesh are
  /// evaluated at t^{n + theta}, as during the assembly (see set_theta_time)
  void prepare_quadrature_points(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                                 const mfem::BlockVector& x,
                                 const typename SlothNLBase::Assembly assembly,
                                 const mfem::Array<int>* bdr_marker) override;
};

#include "Integrators/AdvectionBoundaryNLFormIntegrator.tpp"
