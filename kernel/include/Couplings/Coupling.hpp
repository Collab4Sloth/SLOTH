/**
 * @file Coupling.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Class to define a  Coupling object
 * @version 0.1
 * @date 2025-09-05
 *
 * @anchor couplings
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
#include <limits>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "Couplings/ProblemList.hpp"
#include "Utils/UtilsForDebug.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Trait extracting a single VAR type from a pack of Problem
 *        types, used by Coupling.
 *
 * @tparam Args Problem types to extract the shared VAR type from.
 */
template <class... Args>
struct FirstProblemVarType {
  using type = typename std::tuple_element_t<0, std::tuple<Args...>>::VarType;
};

/**
 * @brief Marker of a coupling whose problems are added one by one (see DynamicCoupling)
 *
 * @tparam VAR Variables type shared by the problems.
 * @tparam PST Post-processing type shared by the problems.
 */
template <class VAR, class PST>
struct DynamicProblems {
  using VarType = VAR;
};

/// @brief True for Coupling<DynamicProblems<VAR, PST>> (DynamicCoupling)
template <class... Args>
struct IsDynamicProblems : std::false_type {};

template <class VAR, class PST>
struct IsDynamicProblems<DynamicProblems<VAR, PST>> : std::true_type {};

/// @brief Storage of the problems of a Coupling: std::tuple (types given at compile time) or
///        ProblemList (DynamicCoupling)
template <class... Args>
struct CouplingStorage {
  using type = std::tuple<Args...>;
};

template <class VAR, class PST>
struct CouplingStorage<DynamicProblems<VAR, PST>> {
  using type = ProblemList<VAR, PST>;
};

template <class... Args>
class Coupling {
 private:
  using VAR = typename FirstProblemVarType<Args...>::type;
  static constexpr bool is_dynamic_ = IsDynamicProblems<Args...>::value;

  std::string name_{"Unnamed Coupling"};
  typename CouplingStorage<Args...>::type problems_;

  std::vector<std::tuple<std::string, std::vector<std::tuple<std::string, bool, double>>>>
      pb_convergence_;
  void check_duplicate_problem_name();

  /// Calls f(problem) for each problem, in the order of the coupling (one call per problem:
  /// several passes over the problems are written as several loops)
  template <class F>
  void for_each_problem(F&& f) {
    if constexpr (Coupling::is_dynamic_) {
      this->problems_.for_each(f);
    } else {
      std::apply([&f](auto&... problem) { (f(problem), ...); }, this->problems_);
    }
  }

  template <class F>
  void for_each_problem(F&& f) const {
    if constexpr (Coupling::is_dynamic_) {
      this->problems_.for_each(f);
    } else {
      std::apply([&f](const auto&... problem) { (f(problem), ...); }, this->problems_);
    }
  }

  /// First problem of the coupling (shared data collection, saving frequency)
  auto& first_problem() {
    if constexpr (Coupling::is_dynamic_) {
      return this->problems_.front();
    } else {
      return std::get<0>(this->problems_);
    }
  }

 public:
  explicit Coupling(const std::string& name, Args... problems);

  /// DynamicCoupling only: coupling without problem, the problems are added with add()
  explicit Coupling(const std::string& name);

  /// DynamicCoupling only: appends a copy of the problem (any type deriving from
  /// ProblemBase<VAR, PST>), in the order of the coupling
  template <class PB>
  void add(const PB& problem);

  std::vector<VAR*> CollectAllVariables();
  using VarType = VAR;

  std::string get_name();
  void set_name(const std::string& new_name);
  void get_tree();
  void initialize(const int& iter, const double& initial_time, const double time_step,
                  bool vtk_unified, std::vector<VAR*> all_vars);
  void restart_vtk(const int& iter);
  void collect_vtk_fields(std::map<std::string, mfem::ParGridFunction*>& all_fields);
  void collect_vtk_coefficients(std::map<std::string, mfem::ParGridFunction*>& all_coefficients,
                                const double current_time);
  auto get_shared_dc() { return this->first_problem().get_shared_dc(); }
  void check_duplicate_post_processing_directory(std::size_t nb_couplings,
                                                 const std::map<std::string, int>& directory_count);
  void get_post_processing_directory_count(std::map<std::string, int>& directory_count);
  void execute(const int& iter, double& next_time, const double& current_time,
               const double& current_time_step);
  void update();
  void save_state();
  void restore_state();
  int get_nonlinear_iterations() const;
  double get_max_time_step_ratio() const;
  void post_processing(const int& iter, const double& current_time, bool vtk_unified);
  void amr_step(std::vector<VAR*> all_vars);
  void finalize();

  std::vector<std::tuple<std::string, std::vector<std::tuple<std::string, bool, double>>>>
  get_convergence();
  bool need_to_be_saved(const int iteration, const double time) {
    return this->first_problem().need_to_be_saved(iteration, time);
  }
  ~Coupling();
};

/**
 * @brief Coupling whose problems are added one by one, of any number and of any types deriving
 *        from ProblemBase<VAR, PST>; each problem is copied, as in Coupling<Args...>:
 * @code
 * DynamicCoupling<VARS, PST> coupling("AC-Heat");
 * coupling.add(ac_problem);
 * coupling.add(heat_problem);
 * @endcode
 */
template <class VAR, class PST>
using DynamicCoupling = Coupling<DynamicProblems<VAR, PST>>;

#include "Couplings/Coupling.tpp"
