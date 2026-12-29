/**
 * @file SlothBaseCoefficient.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Base class definining a coefficient from an analytical formula
 * @version 0.1
 * @date 2025-11-06
 *
 * Copyright CEA (C) 2025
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
#include <iostream>
#include <memory>
#include <optional>
#include <span>
#include <sstream>
#include <string>
#include <vector>

#include "Coefficients/ConstantCoefficient.hpp"
#include "Coefficients/FunctionCoefficient.hpp"
#include "Glossary/Glossary.hpp"
#include "Options/TimeOptions.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Base class defining a coefficient from an analytical formula.
 */
class SlothBaseCoefficient {
 private:
  std::string name_;
  GlossaryQuantity coefficient_quantity_;
  std::shared_ptr<FunctionCoefficient> coefficient_;
  std::vector<int> bdr_index_;
  std::vector<std::string> bdr_names_;

  Scheme scheme_;

 public:
  SlothBaseCoefficient(GlossaryQuantity type, Scheme scheme,
                       std::shared_ptr<FunctionCoefficient> coef);
  SlothBaseCoefficient(GlossaryQuantity type, double coef);

  virtual ~SlothBaseCoefficient() = default;

  // Scalar
  double compute();

  // Implicit/Explicit without auxiliary variables
  double compute(const std::span<const double>& values,
                 std::optional<int> dimension = std::nullopt);

  // Semi-implicit without auxiliary variables
  // and Implicit/Explicit with auxiliary variables
  double compute(const std::span<const double>& values,
                 const std::span<const double>& auxiliary_values,
                 std::optional<int> dimension = std::nullopt);

  // Semi-implicit with auxiliary variables
  double compute(const std::span<const double>& values, const std::span<const double>& exp_values,
                 const std::span<const double>& auxiliary_values,
                 std::optional<int> dimension = std::nullopt);

  // Implicit/Explicit without auxiliary variables
  double compute_gradient(const int i, const std::span<const double>& values,
                          std::optional<int> dimension = std::nullopt);

  // Semi-implicit without auxiliary variables
  // and Implicit/Explicit with auxiliary variables
  double compute_gradient(const int i, const std::span<const double>& values,
                          const std::span<const double>& auxiliary_values,
                          std::optional<int> dimension = std::nullopt);

  // Semi-implicit with auxiliary variables
  double compute_gradient(const int i, const std::span<const double>& values,
                          const std::span<const double>& exp_values,
                          const std::span<const double>& auxiliary_values,
                          std::optional<int> dimension = std::nullopt);

  // Implicit/Explicit without auxiliary variables
  double compute_hessian(const int i, const int j, const std::span<const double>& values,
                         std::optional<int> dimension = std::nullopt);

  // Semi-implicit without auxiliary variables
  // and Implicit/Explicit with auxiliary variables
  double compute_hessian(const int i, const int j, const std::span<const double>& values,
                         const std::span<const double>& auxiliary_values,
                         std::optional<int> dimension = std::nullopt);

  // Semi-implicit with auxiliary variables
  double compute_hessian(const int i, const int j, const std::span<const double>& values,
                         const std::span<const double>& exp_values,
                         const std::span<const double>& auxiliary_values,
                         std::optional<int> dimension = std::nullopt);

  GlossaryType get_type() const;
  const std::string& get_custom_name() const;
  const GlossaryQuantity get_quantity();
  unsigned int get_id() const;
  bool is_implicit() const;
  bool is_explicit() const;
  bool is_semi_implicit() const;
  void set_scheme(Scheme scheme);
  bool is_scalar() const;
  bool is_file() const;

  void set_time(double time);
  double get_time() const;
  void set_time_step(double dt);
  bool uses_coordinates() const;
  bool is_single_variable() const;
  bool same_function(const SlothBaseCoefficient& other) const;
  void set_coordinates(std::span<const double> x);

  // Evaluation at a set of points (see FunctionCoefficient::eval_batch): false if the
  // coefficient has no evaluation structure (constant, file, hand-written...)
  bool eval_batch(const int npts, const mfem::Vector& values, const mfem::Vector& explicit_values,
                  const mfem::Vector& auxiliary_values, const mfem::Vector& coordinates,
                  mfem::Vector* F, mfem::Vector* gradient, mfem::Vector* hessian) const;
  // True if eval_batch is available (evaluation structure)
  bool has_batch() const;
  // Number of variables declared (evaluation structure if has_batch())
  int batch_nb_variables() const;

  // Variational coefficient: energy density f(u, grad u) (see FunctionCoefficient)
  bool is_variational() const;
  int variational_dimension() const;
  int variational_nb_variables() const;
  bool uses_explicit_gradients() const;
  bool uses_auxiliary_gradients() const;
  bool is_isotropic() const;
  bool eval_variational_batch(const int npts, const mfem::Vector& values,
                              const mfem::Vector& explicit_values,
                              const mfem::Vector& auxiliary_values, const mfem::Vector& gradients,
                              const mfem::Vector& explicit_gradients,
                              const mfem::Vector& auxiliary_gradients,
                              const mfem::Vector& coordinates,
                              const VariationalBatch& outputs) const;

  std::string get_name();
  void set_name(const std::string& name);
  void set_bdr_index_coef(std::vector<int> ids);
  std::vector<int> get_bdr_index_coef() const;
  void set_bdr_names_coef(std::vector<std::string> names);
  const std::vector<std::string>& get_bdr_names_coef() const;
};
