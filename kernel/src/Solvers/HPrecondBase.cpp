/**
 * @file HPrecondBase.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Base class for hypre preconditionners used in linear system  involved in  non linear
 * algorithm
 * @version 0.1
 * @date 2025-09-05
 *
 * @copyright CEA (C) 2025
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
#include "Solvers/HPrecondBase.hpp"

#include <memory>
#include <string>

#include "Options/Options.hpp"
#include "Parameters/Parameters.hpp"
#include "Solvers/SolverBase.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

namespace {
/**
 * @brief BoomerAMG for systems of PDEs whose unknowns are ordered by blocks on each rank
 * (one block per variable, as in the monolithic Jacobians of SLOTH). The options of hypre
 * for systems depend on the size of the operator: they are set each time the operator is set.
 */
class SystemsHypreBoomerAMG : public mfem::HypreBoomerAMG {
 public:
  explicit SystemsHypreBoomerAMG(const int nb_functions) : nb_functions_(nb_functions) {}
  void SetOperator(const mfem::Operator& op) override {
    mfem::HypreBoomerAMG::SetOperator(op);
    MFEM_VERIFY(op.Height() % this->nb_functions_ == 0,
                "HypreBoomerAMG: the local size of the operator ("
                    << op.Height() << ") is not a multiple of systems_dimension ("
                    << this->nb_functions_ << ").");
    this->SetSystemsOptions(this->nb_functions_, true);
  }

 private:
  int nb_functions_;
};
}  // namespace

/**
 * @brief Create preconditioner based of the PreconditionerType and a list of Parameters
 *
 * @param PRECOND
 * @param params
 * @return std::shared_ptr<mfem::Solver>
 */
std::shared_ptr<mfem::HypreILU> PrecondHypreILU::create_solver(const Parameters& params) {
  this->solver_description_ = params.get_param_value<std::string>("description");
  SlothInfo::debug(" Create ", this->get_description());
  int print_level = HYPRE_ILU_DefaultConstant::print_level;
  if (verbose_at_least(Verbosity::Verbose)) {
    print_level = params.get_param_value_or_default<int>("print_level",
                                                         HYPRE_ILU_DefaultConstant::print_level);
  }
  const HYPRE_Int type = static_cast<HYPRE_Int>(
      params.get_param_value_or_default<int>("type", HYPRE_ILU_DefaultConstant::type));
  const HYPRE_Int n_iter_max = static_cast<HYPRE_Int>(
      params.get_param_value_or_default<int>("iter_max", HYPRE_ILU_DefaultConstant::iter_max));
  const double tol =
      params.get_param_value_or_default<double>("tol", HYPRE_ILU_DefaultConstant::tol);
  const int reordering =
      params.get_param_value_or_default<int>("reordering", HYPRE_ILU_DefaultConstant::reorder_type);

  auto pp = std::make_shared<mfem::HypreILU>();
  pp->SetType(type);
  pp->SetMaxIter(n_iter_max);
  pp->SetTol(tol);
  pp->SetLocalReordering(reordering);
  pp->SetPrintLevel(print_level);

  return pp;
}

////////////////////////////////
////////////////////////////////

/**
 * @brief Create preconditioner based of the PreconditionerType and a list of Parameters
 *
 * @param PRECOND
 * @param params
 * @return std::shared_ptr<mfem::Solver>
 */
std::shared_ptr<mfem::HypreSmoother> PrecondHypreSmoother::create_solver(const Parameters& params) {
  this->solver_description_ = params.get_param_value<std::string>("description");
  SlothInfo::debug(" Create ", this->get_description());

  const mfem::HypreSmoother::Type type = static_cast<mfem::HypreSmoother::Type>(
      params.get_param_value_or_default<int>("type", HYPRE_SMOOTHER_DefaultConstant::type));
  const bool positive_diagonal = params.get_param_value_or_default<bool>(
      "positive_diagonal", HYPRE_SMOOTHER_DefaultConstant::positive_diagonal);

  auto pp = std::make_shared<mfem::HypreSmoother>();
  pp->SetType(type);
  pp->SetPositiveDiagonal(positive_diagonal);

  return pp;
}

////////////////////////////////
////////////////////////////////

/**
 * @brief Create preconditioner based of the PreconditionerType and a list of Parameters
 *
 * @param PRECOND
 * @param params
 * @return std::shared_ptr<mfem::Solver>
 */
std::shared_ptr<mfem::HypreBoomerAMG> PrecondHypreBoomerAMG::create_solver(
    const Parameters& params) {
  this->solver_description_ = params.get_param_value<std::string>("description");
  SlothInfo::debug(" Create ", this->get_description());
  int print_level = HYPRE_BOOMER_AMG_DefaultConstant::print_level;
  if (verbose_at_least(Verbosity::Verbose)) {
    print_level = params.get_param_value_or_default<int>(
        "print_level", HYPRE_BOOMER_AMG_DefaultConstant::print_level);
  }
  const HYPRE_Int iter_max = static_cast<HYPRE_Int>(params.get_param_value_or_default<int>(
      "iter_max", HYPRE_BOOMER_AMG_DefaultConstant::iter_max));
  const HYPRE_Real tol = static_cast<HYPRE_Real>(
      params.get_param_value_or_default<double>("tol", HYPRE_BOOMER_AMG_DefaultConstant::tol));
  // systems_dimension > 1: system of PDEs with systems_dimension unknowns per node
  // (e.g. the displacement components of LinearElasticity)
  const int systems_dimension = params.get_param_value_or_default<int>(
      "systems_dimension", HYPRE_BOOMER_AMG_DefaultConstant::systems_dimension);
  std::shared_ptr<mfem::HypreBoomerAMG> pp;
  if (systems_dimension > 1) {
    pp = std::make_shared<SystemsHypreBoomerAMG>(systems_dimension);
  } else {
    pp = std::make_shared<mfem::HypreBoomerAMG>();
  }
  pp->SetMaxIter(iter_max);
  pp->SetPrintLevel(print_level);
  pp->SetTol(tol);

  return pp;
}

////////////////////////////////
////////////////////////////////

/**
 * @brief Create preconditioner based of the PreconditionerType and a list of Parameters
 *
 * @param PRECOND
 * @param params
 * @return std::shared_ptr<mfem::HypreDiagScale>
 */
std::shared_ptr<mfem::HypreDiagScale> PrecondHypreDiagScale::create_solver(
    const Parameters& params) {
  this->solver_description_ = params.get_param_value<std::string>("description");
  SlothInfo::debug(" Create ", this->get_description());

  auto pp = std::make_shared<mfem::HypreDiagScale>();

  return pp;
}
