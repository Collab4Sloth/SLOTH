/**
 * @anchor ProblemBase
 * @file ProblemBase.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Base class for building Problems
 * @version 0.1
 * @date 2025-09-05
 *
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

#pragma once
#include <functional>
#include <limits>
#include <list>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "AMR/AMRBase.hpp"
#include "Coefficients/Coefficients.hpp"
#include "Convergence/PhysicalConvergence.hpp"
#include "Options/ProblemsOptions.hpp"
#include "Parameters/Parameter.hpp"
#include "PostProcessing/postprocessing.hpp"
#include "Variables/Variable.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Concept for VAR types
 *
 * @tparam T
 * @tparam VAR
 */
template <class T, class VAR>
concept PbVar = std::same_as<std::remove_cvref_t<T>, VAR>;

/**
 * @brief Base class for SLOTH problem
 *
 * @tparam VAR
 * @tparam PST
 */
template <class VAR, class PST>
class ProblemBase {
  static_assert(!std::same_as<VAR, PST>,
                "ProblemBase: VAR and PST must not be the same type, "
                "otherwise overload resolution becomes ambiguous between "
                "the constructors with/without PST (PbVar<T,VAR> would "
                "also match PST&).");

 private:
  void check_convergence(const std::vector<std::unique_ptr<mfem::Vector>>& unks);

 protected:
  // Internal state of the time scheme (beyond the variables), saved and restored with them
  virtual void save_time_scheme_state() {}
  virtual void restore_time_scheme_state() {}

  Geometry geometry_ = Geometry::Cartesian;
  std::string name_{"Unnamed problem"};
  std::string name_save_specialized_{"time_specialized.csv"};
  VAR& variables_;
  std::vector<VAR*> auxvariables_;

  std::vector<Coefficients> coefficients_;
  std::vector<Coefficient> vect_vtk_coefficient_;
  /// Coefficients integrated on the domain (time-specialized outputs)
  std::vector<Coefficient> vect_integral_coefficient_;

  std::optional<std::reference_wrapper<PST>> pst_;

  std::string problem_post_processing_directory_;

  std::vector<mfem::Vector> unknown_;
  std::shared_ptr<Convergence> convergence_;
  std::vector<std::tuple<std::string, bool, double>> var_convergence_;

  AMRBase<VAR>* amr_{nullptr};
  bool enable_time_specialized_{true};

  // Variables saved at the beginning of a time-step (see save_state())
  std::vector<typename VAR::VariableState> saved_state_;

 public:
  using VarType = VAR;
  void set_amr(AMRBase<VAR>* amr) { this->amr_ = amr; }

  void initialize_amr(const std::vector<VAR*>& all_vars);
  void save_amr(const std::vector<VAR*>& all_vars);
  void save_coefficients(const int iter, const double current_time);
  void set_vtk_coefficients(const std::vector<Coefficient>& Coeff);
  void set_integral_coefficients(const std::vector<Coefficient>& Coeff);

  // With PST object
  template <PbVar<VAR>... Args>
  ProblemBase(const std::string& name, VAR& variables, const std::vector<Coefficients>& Coeff,
              PST& pst, Args&&... auxvariables);

  template <PbVar<VAR>... Args>
  ProblemBase(const std::string& name, VAR& variables, const std::vector<Coefficients>& Coeff,
              Convergence& convergence, PST& pst, Args&&... auxvariables);

  template <PbVar<VAR>... Args>
  ProblemBase(const std::string& name, VAR& variables, PST& pst, Args&&... auxvariables);

  template <PbVar<VAR>... Args>
  ProblemBase(const std::string& name, VAR& variables, Convergence& convergence, PST& pst,
              Args&&... auxvariables);

  // Without PST object
  template <PbVar<VAR>... Args>
  ProblemBase(const std::string& name, VAR& variables, const std::vector<Coefficients>& Coeff,
              Args&&... auxvariables);

  template <PbVar<VAR>... Args>
  ProblemBase(const std::string& name, VAR& variables, const std::vector<Coefficients>& Coeff,
              Convergence& convergence, Args&&... auxvariables);

  template <PbVar<VAR>... Args>
  ProblemBase(const std::string& name, VAR& variables, Args&&... auxvariables);

  template <PbVar<VAR>... Args>
  ProblemBase(const std::string& name, VAR& variables, Convergence& convergence,
              Args&&... auxvariables);
  //

  bool has_pst() const noexcept { return pst_.has_value(); }

  PST& get_pst() {
    MFEM_VERIFY(pst_.has_value(), "PST not defined for this Problem");
    return pst_->get();
  }

  void disableTimeSpecialized() { this->enable_time_specialized_ = false; }

  //

  virtual ~ProblemBase() = default;

  std::string get_name();
  VAR& get_problem_variables();
  void set_name(const std::string& new_name);

  std::string get_problem_post_processing_directory();
  void set_name_save_specialized(const std::string& new_name);

  std::vector<std::tuple<std::string, bool, double>> get_convergence();

  void setGeometry(Geometry geometry);

  void set_auxvariables(std::vector<VAR*> auxiliary_variables);
  /////////////////////////////////////////////////////

  virtual void initialize([[maybe_unused]] const double& initial_time,
                          [[maybe_unused]] const double time_step) {}

  void execute(const int& iter, double& next_time, const double& current_time,
               const double& current_time_step);

  virtual void do_time_step(double& next_time, const double& current_time, double current_time_step,
                            const int iter, std::vector<std::unique_ptr<mfem::Vector>>& unks,
                            const std::vector<std::vector<std::string>>& unks_info) = 0;

  void update();

  // Rejection of a time-step: state of the Variables saved before the step and restored if the
  // step is rejected
  void save_state();
  void restore_state();
  // Largest number of nonlinear iterations over the last time-step (-1 if not available)
  virtual int get_nonlinear_iterations() const { return -1; }
  // Largest ratio between two successive time-steps allowed by the time scheme (adaptive
  // time-stepping)
  virtual double get_max_time_step_ratio() const { return std::numeric_limits<double>::infinity(); }

  void post_processing(const int& iter, const double& current_time, bool vtk_unified);
  void save_vtk(const int iter, const double& current_time);
  void restart_vtk(const int iter);

  virtual void save_csv(const int iter, const double current_time) {}

  virtual void finalize();
  virtual void set_time_coefficients(double) {}

  void collect_vtk_fields(std::map<std::string, mfem::ParGridFunction*>& all_fields);
  void collect_vtk_coefficients(std::map<std::string, mfem::ParGridFunction*>& all_coefficients,
                                const double current_time);
  auto get_shared_dc() { return this->pst_->get().get_shared_dc(); }

  bool need_to_be_saved(const int iteration, const double time) {
    return this->pst_->get().need_to_be_saved(iteration, time);
  }
};

#include "Problems/ProblemBase.tpp"
