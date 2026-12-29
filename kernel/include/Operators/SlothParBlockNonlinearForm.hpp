/**
 * @file SlothParBlockNonlinearForm.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Block nonlinear form calling the integrators before each assembly
 * @version 0.1
 * @date 2026-11-14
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

#include <memory>
#include <vector>

#include "Integrators/SlothNLFormIntegrator.hpp"
#include "MAToolsProfiling/MATimersAPI.hxx"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief mfem::ParBlockNonlinearForm whose integrators can prepare the values at the integration
 * points of the mesh before each assembly.
 *
 * Before the assembly of the residual (Mult) and of the Jacobian (GetGradient), the integrators
 * whose uses_quadrature_points() is true receive the current values of the unknowns at the local
 * dofs of each block (SlothNLFormIntegrator::prepare_quadrature_points), and the prepared values
 * are released at the end of the assembly (SlothNLFormIntegrator::clear_quadrature_points). The
 * assembly itself is the one of mfem::ParBlockNonlinearForm.
 *
 * Some integrators compute the residual of all the elements during their preparation
 * (SlothNLFormIntegrator::residual_available_on_mesh): they are skipped by the residual of
 * mfem::ParBlockNonlinearForm, with their marker of element attributes, and their residual is added
 * afterwards.
 *
 * GetLocalGradient (not virtual in MFEM, not used in SLOTH) does not prepare the integrators.
 *
 * Without integrator using the integration points, nothing is done before the assembly.
 *
 * @tparam VARS Template parameter defining the variables
 */
template <class VARS>
class SlothParBlockNonlinearForm : public mfem::ParBlockNonlinearForm {
 public:
  explicit SlothParBlockNonlinearForm(mfem::Array<mfem::ParFiniteElementSpace*>& fes);

  void AddDomainIntegrator(SlothNLFormIntegrator<VARS>* nlfi);
  void AddBoundaryIntegrator(SlothNLFormIntegrator<VARS>* nlfi, mfem::Array<int>& bdr_marker);

  void Mult(const mfem::Vector& x, mfem::Vector& y) const override;
  mfem::BlockOperator& GetGradient(const mfem::Vector& x) const override;

 private:
  using Assembly = typename SlothNLFormIntegrator<VARS>::Assembly;
  bool prepare_quadrature_points(const mfem::Vector& x, const Assembly assembly) const;
  void clear_quadrature_points() const;
  bool skip_residuals_on_mesh() const;
  void add_residuals_on_mesh(mfem::Vector& y) const;

  /// Integrator (not owned), boundary attributes (nullptr for a domain integrator) and element
  /// attributes (nullptr for a boundary integrator): all 1, or all 0 to skip the integrator
  struct Entry {
    SlothNLFormIntegrator<VARS>* nlfi;
    const mfem::Array<int>* bdr_marker;
    std::unique_ptr<mfem::Array<int>> elem_marker;
  };
  std::vector<Entry> integrators_;  ///< domain and boundary integrators
  mutable mfem::BlockVector x_true_;   ///< true dofs of each block (view on x)
  mutable mfem::BlockVector x_local_;  ///< local dofs of each block
  mutable mfem::Vector y_local_;       ///< residuals on the mesh of a block: local dofs
  mutable mfem::Vector y_true_;        ///< residuals on the mesh of a block: true dofs
};

#include "Operators/SlothParBlockNonlinearForm.tpp"
