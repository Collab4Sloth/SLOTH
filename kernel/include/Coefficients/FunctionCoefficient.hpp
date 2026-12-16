/**
 * @file FunctionCoefficient.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Base class defining analytical expression, first and second derivatives of a Coefficient
 * @version 0.1
 * @date 2025-11-06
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
#include <any>
#include <cmath>
#include <concepts>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "Coefficients/VariationalEval.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Base class defining analytical expression, first and second derivatives of a Coefficient
 *
 */
class FunctionCoefficient {
 protected:
  double time_;
  std::vector<double> coordinates_;  ///< physical point of the current evaluation (if used)
  virtual std::function<
      double(const std::span<const double>& values, const std::span<const double>& exp_values,
             const std::span<const double>& aux_values, const unsigned int dimension)>
  F() = 0;
  virtual std::function<std::vector<double>(
      const std::span<const double>& values, const std::span<const double>& exp_values,
      const std::span<const double>& aux_values, const unsigned int dimension)>
  GradientF() = 0;
  virtual std::function<std::vector<double>(
      const std::span<const double>& values, const std::span<const double>& exp_values,
      const std::span<const double>& aux_values, const unsigned int dimension)>
  HessianF() = 0;

 public:
  FunctionCoefficient();
  virtual ~FunctionCoefficient() = default;

  // Implicit/Explicit without auxiliary variables
  double eval_f(const std::span<const double>& input_vector,
                std::optional<int> dimension = std::nullopt);
  double eval_gradient(const int i, const std::span<const double>& input_vector,
                       std::optional<int> dimension = std::nullopt);
  double eval_hessian(const int i, const int j, const std::span<const double>& input_vector,
                      std::optional<int> dimension = std::nullopt);

  // Semi-implicit without auxiliary variables
  // and Implicit/Explicit with auxiliary variables
  double eval_f(const std::span<const double>& input_vector,
                const std::span<const double>& auxiliary_vector,
                std::optional<int> dimension = std::nullopt);
  double eval_gradient(const int i, const std::span<const double>& input_vector,
                       const std::span<const double>& auxiliary_vector,
                       std::optional<int> dimension = std::nullopt);
  double eval_hessian(const int i, const int j, const std::span<const double>& input_vector,
                      const std::span<const double>& auxiliary_vector,
                      std::optional<int> dimension = std::nullopt);

  // Semi-implicit with auxiliary variables
  double eval_f(const std::span<const double>& input_vector,
                const std::span<const double>& exp_input_vector,
                const std::span<const double>& auxiliary_vector,
                std::optional<int> dimension = std::nullopt);
  double eval_gradient(const int i, const std::span<const double>& input_vector,
                       const std::span<const double>& exp_input_vector,
                       const std::span<const double>& auxiliary_vector,
                       std::optional<int> dimension = std::nullopt);
  double eval_hessian(const int i, const int j, const std::span<const double>& input_vector,
                      const std::span<const double>& exp_input_vector,
                      const std::span<const double>& auxiliary_vector,
                      std::optional<int> dimension = std::nullopt);

  virtual void set_time(double time);
  /// Time step of the current step (used by AverageCoefficient: average in time over the step).
  /// Nothing by default.
  virtual void set_time_step([[maybe_unused]] double dt) {}
  double get_time() const;

  /// True if the expression depends on the spatial coordinates ("coordinates" in the JSON file)
  virtual bool uses_coordinates() const { return false; }
  /// True if the expression is a function of one variable only (W, Fw, H, Log...). In an
  /// integrator with several blocks, it is then evaluated on the variable of its block only.
  virtual bool is_single_variable() const { return false; }
  virtual void set_coordinates(std::span<const double> x);

  /**
   * @brief Evaluation at a set of points with the evaluation structure of the coefficient
   *
   * Same arguments and layout as eval_at_points (Coefficients/EvalAtPoints.hpp), at the time of
   * the coefficient. The loop runs on the host or on the device according to mfem::Device.
   *
   * @return false if the coefficient has no evaluation structure (nothing is computed): it must
   * then be evaluated point by point with eval_f, eval_gradient and eval_hessian.
   */
  virtual bool eval_batch([[maybe_unused]] const int npts,
                          [[maybe_unused]] const mfem::Vector& values,
                          [[maybe_unused]] const mfem::Vector& explicit_values,
                          [[maybe_unused]] const mfem::Vector& auxiliary_values,
                          [[maybe_unused]] const mfem::Vector& coordinates,
                          [[maybe_unused]] mfem::Vector* F, [[maybe_unused]] mfem::Vector* gradient,
                          [[maybe_unused]] mfem::Vector* hessian) const {
    return false;
  }

  /// True if the coefficient has an evaluation structure (eval_batch)
  virtual bool has_batch() const { return false; }
  /// Number of variables of the evaluation structure (derivatives given by eval_batch), valid if
  /// has_batch(): 0 for a function of the auxiliary variables, coordinates or time only
  virtual int batch_nb_variables() const { return 0; }

  //////////////////////////////////////////////////////////////////////////////
  // Variational coefficient: energy density f(u, grad u) ("variational" in the JSON file)
  //////////////////////////////////////////////////////////////////////////////
  /// True for a variational coefficient. It is evaluated by eval_variational_batch only: its
  /// point by point evaluation (eval_f, eval_gradient, eval_hessian) throws an exception.
  virtual bool is_variational() const { return false; }
  /// Dimension of the gradients of a variational coefficient, 0 otherwise
  virtual int variational_dimension() const { return 0; }
  /// Number of variables of a variational coefficient (derivatives given by
  /// eval_variational_batch), 0 otherwise
  virtual int variational_nb_variables() const { return 0; }
  /// True if a variational coefficient reads the gradients of its explicit variables
  virtual bool uses_explicit_gradients() const { return false; }
  /// True if a variational coefficient reads the gradients of its auxiliary variables
  virtual bool uses_auxiliary_gradients() const { return false; }
  /// True for an isotropic coefficient. Variational coefficient: its second derivatives with
  /// respect to the gradients are kappa_i I_d for each variable i, kappa_i independent of the
  /// variables and of the gradients, without cross derivative (f = sum_i kappa_i/2 |grad u_i|^2
  /// + g(u)); kappa_i given by the output d2f_dgrad2_isotropic of eval_variational_batch.
  virtual bool is_isotropic() const { return false; }

  /**
   * @brief Evaluation of a variational coefficient at a set of points
   *
   * Same arguments and layout as eval_variational_at_points (Coefficients/VariationalEval.hpp),
   * at the time of the coefficient. The loop runs on the host or on the device according to
   * mfem::Device.
   *
   * @return false if the coefficient is not variational (nothing is computed).
   */
  virtual bool eval_variational_batch([[maybe_unused]] const int npts,
                                      [[maybe_unused]] const mfem::Vector& values,
                                      [[maybe_unused]] const mfem::Vector& explicit_values,
                                      [[maybe_unused]] const mfem::Vector& auxiliary_values,
                                      [[maybe_unused]] const mfem::Vector& gradients,
                                      [[maybe_unused]] const mfem::Vector& explicit_gradients,
                                      [[maybe_unused]] const mfem::Vector& auxiliary_gradients,
                                      [[maybe_unused]] const mfem::Vector& coordinates,
                                      [[maybe_unused]] const VariationalBatch& outputs) const {
    return false;
  }
};
