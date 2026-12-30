/**
 * @file SlothBaseCoefficient.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Base class definining a coefficient from an analytical formula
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

#include "Coefficients/SlothBaseCoefficient.hpp"

#include <iostream>
#include <memory>
#include <optional>
#include <span>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "Coefficients/ConstantCoefficient.hpp"
#include "Coefficients/FunctionCoefficient.hpp"
#include "Glossary/Glossary.hpp"
#include "Options/TimeOptions.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Constructs a SlothBaseCoefficient with a user-defined coefficient.
 *
 * @param qty Quantity associated with the coefficient.
 * @param scheme Discretization scheme used by the coefficient.
 * @param coef Coefficient implementation (function-based).
 */
SlothBaseCoefficient::SlothBaseCoefficient(GlossaryQuantity qty, Scheme scheme,
                                           std::shared_ptr<FunctionCoefficient> coef)
    : coefficient_quantity_(qty), coefficient_(coef), scheme_(scheme) {}

/**
 * @brief Constructs a SlothBaseCoefficient with a constant value.
 *
 * @param qty Quantity associated with the coefficient.
 * @param coef Constant coefficient value.
 */
SlothBaseCoefficient::SlothBaseCoefficient(GlossaryQuantity qty, double coef)
    : coefficient_quantity_(qty),
      coefficient_(std::make_shared<ConstantCoefficient>(coef)),
      scheme_(Scheme::Constant) {}

/**
 * @brief Computes the value of the Coefficient.
 *
 * @return Value of the coefficient.
 */
double SlothBaseCoefficient::compute() {
  static const std::vector<double> values{};
  return this->coefficient_->eval_f(values);
}

/**
 * @brief Computes the value of the Coefficient.
 *
 * The coefficient is evaluated as a function of the current variable values.
 *
 * @param values Values of the current variables.
 * @param dimension Optional spatial dimension (if applicable).
 *
 * @return Value of the coefficient.
 */
double SlothBaseCoefficient::compute(const std::span<const double>& values,
                                     std::optional<int> dimension) {
  if (dimension.has_value()) {
    return this->coefficient_->eval_f(values, dimension);
  } else {
    return this->coefficient_->eval_f(values);
  }
}

/**
 * @brief Computes the value of the Coefficient.
 *
 * @remark Work for Implicit/Explict coefficients with auxiliary variables and Semi-implicit
 * coefficients without auxiliary variables
 *
 * The coefficient is evaluated as a function of the current variable values
 * and auxiliary (explicit) variables.
 *
 * @param values Values of the current variables.
 * @param auxiliary_values Values of the auxiliary variables.
 * @param dimension Optional spatial dimension (if applicable).
 *
 * @return Value of the coefficient.
 */
double SlothBaseCoefficient::compute(const std::span<const double>& values,
                                     const std::span<const double>& auxiliary_values,
                                     std::optional<int> dimension) {
  if (dimension.has_value()) {
    return this->coefficient_->eval_f(values, auxiliary_values, dimension);
  } else {
    return this->coefficient_->eval_f(values, auxiliary_values);
  }
}

/**
 * @brief Computes the value of the Coefficient.
 *
 * The coefficient is evaluated as a function of the current variable values
 * and auxiliary variables.
 *
 * @param values Values of the current variables.
 * @param exp_values Values of the previous variables.
 * @param auxiliary_values Values of the auxiliary variables.
 * @param dimension Optional spatial dimension (if applicable).
 *
 * @return Value of the coefficient.
 */
double SlothBaseCoefficient::compute(const std::span<const double>& values,
                                     const std::span<const double>& exp_values,
                                     const std::span<const double>& auxiliary_values,
                                     std::optional<int> dimension) {
  if (dimension.has_value()) {
    return this->coefficient_->eval_f(values, exp_values, auxiliary_values, dimension);
  } else {
    return this->coefficient_->eval_f(values, exp_values, auxiliary_values);
  }
}

/**
 * @brief Computes the component id of the gradient.
 *
 * The component is evaluated as a function of the current variable values.
 *
 * @param id  index of the gradient matrix.
 * @param values Values of the current variables.
 * @param dimension Optional spatial dimension (if applicable).
 *
 * @return Value of the gradient component id.
 */
double SlothBaseCoefficient::compute_gradient(const int id, const std::span<const double>& values,
                                              std::optional<int> dimension) {
  if (dimension.has_value()) {
    return this->coefficient_->eval_gradient(id, values, dimension);
  } else {
    return this->coefficient_->eval_gradient(id, values);
  }
}

/**
 * @brief Computes the component id of the gradient.
 *
 * @remark Work for Implicit/Explict coefficients with auxiliary variables and Semi-implicit
 * coefficients without auxiliary variables
 *
 * The component is evaluated as a function of the current variable values
 * and auxiliary (explicit) variables.
 *
 * @param id  index of the gradient matrix.
 * @param values Values of the current variables.
 * @param auxiliary_values Values of the auxiliary variables.
 * @param dimension Optional spatial dimension (if applicable).
 *
 * @return Value of the gradient component id.
 */
double SlothBaseCoefficient::compute_gradient(const int id, const std::span<const double>& values,
                                              const std::span<const double>& auxiliary_values,
                                              std::optional<int> dimension) {
  if (dimension.has_value()) {
    return this->coefficient_->eval_gradient(id, values, auxiliary_values, dimension);
  } else {
    return this->coefficient_->eval_gradient(id, values, auxiliary_values);
  }
}

/**
 * @brief Computes the component id of the gradient.
 *
 * The component is evaluated as a function of the current variable values
 * and auxiliary variables.
 *
 * @param id  index of the gradient matrix.
 * @param values Values of the current variables.
 * @param exp_values Values of the previous variables.
 * @param auxiliary_values Values of the auxiliary variables.
 * @param dimension Optional spatial dimension (if applicable).
 *
 * @return Value of the gradient component id.
 */
double SlothBaseCoefficient::compute_gradient(const int id, const std::span<const double>& values,
                                              const std::span<const double>& exp_values,
                                              const std::span<const double>& auxiliary_values,
                                              std::optional<int> dimension) {
  if (dimension.has_value()) {
    return this->coefficient_->eval_gradient(id, values, exp_values, auxiliary_values, dimension);
  } else {
    return this->coefficient_->eval_gradient(id, values, exp_values, auxiliary_values);
  }
}

/**
 * @brief Computes the (i,j) component of the Hessian matrix.
 *
 * The component is evaluated as a function of the current variable values.
 *
 * @param id Row index of the Hessian matrix.
 * @param jd Column index of the Hessian matrix.
 * @param values Values of the current variables.
 * @param dimension Optional spatial dimension (if applicable).
 *
 * @return Value of the Hessian component (id, jd).
 */
double SlothBaseCoefficient::compute_hessian(const int id, const int jd,
                                             const std::span<const double>& values,
                                             std::optional<int> dimension) {
  if (dimension.has_value()) {
    return this->coefficient_->eval_hessian(id, jd, values, dimension);
  } else {
    return this->coefficient_->eval_hessian(id, jd, values);
  }
}

/**
 * @brief Computes the (i,j) component of the Hessian matrix.
 *
 * @remark Work for Implicit/Explict coefficients with auxiliary variables and Semi-implicit
 * coefficients without auxiliary variables
 *
 * The component is evaluated as a function of the current variable values
 * and auxiliary (explicit) variables.
 *
 * @param id Row index of the Hessian matrix.
 * @param jd Column index of the Hessian matrix.
 * @param values Values of the current variables.
 * @param auxiliary_values Values of the auxiliary variables.
 * @param dimension Optional spatial dimension (if applicable).
 *
 * @return Value of the Hessian component (id, jd).
 */
double SlothBaseCoefficient::compute_hessian(const int id, const int jd,
                                             const std::span<const double>& values,
                                             const std::span<const double>& auxiliary_values,
                                             std::optional<int> dimension) {
  if (dimension.has_value()) {
    return this->coefficient_->eval_hessian(id, jd, values, auxiliary_values, dimension);
  } else {
    return this->coefficient_->eval_hessian(id, jd, values, auxiliary_values);
  }
}

/**
 * @brief Computes the (i,j) component of the Hessian matrix.
 *
 * The component is evaluated as a function of the current variable values
 * and auxiliary variables.
 *
 * @param id Row index of the Hessian matrix.
 * @param jd Column index of the Hessian matrix.
 * @param values Values of the current variables.
 * @param exp_values Values of the previous variables.
 * @param auxiliary_values Values of the auxiliary variables.
 * @param dimension Optional spatial dimension (if applicable).
 *
 * @return Value of the Hessian component (id, jd).
 */
double SlothBaseCoefficient::compute_hessian(const int id, const int jd,
                                             const std::span<const double>& values,
                                             const std::span<const double>& exp_values,
                                             const std::span<const double>& auxiliary_values,
                                             std::optional<int> dimension) {
  if (dimension.has_value()) {
    return this->coefficient_->eval_hessian(id, jd, values, exp_values, auxiliary_values,
                                            dimension);
  } else {
    return this->coefficient_->eval_hessian(id, jd, values, exp_values, auxiliary_values);
  }
}
/**
 * @brief  Return the type of the quantity associated with the coefficient
 *
 * @return the type of the quantity.
 */
GlossaryType SlothBaseCoefficient::get_type() const { return this->coefficient_quantity_.type; }
/**
 * @brief Returns the name of the quantity of a custom coefficient (empty for a built-in quantity).
 *
 * @return the name of the custom quantity.
 */
const std::string& SlothBaseCoefficient::get_custom_name() const {
  return this->coefficient_quantity_.name;
}
/**
 * @brief Returns the quantity associated with the coefficient.
 *
 * @return the quantity.
 */
const GlossaryQuantity SlothBaseCoefficient::get_quantity() { return this->coefficient_quantity_; }

/**
 * @brief Returns the ID of the quantity associated with the coefficient.
 *
 * @return ID of the associated quantity.
 */
unsigned int SlothBaseCoefficient::get_id() const { return this->coefficient_quantity_.id; }

/**
 * @brief Indicates whether the coefficient is discretized with an implicit scheme.
 *
 * @return true if the associated scheme is Scheme::Implicit,
 *         false otherwise.
 */
bool SlothBaseCoefficient::is_implicit() const { return this->scheme_ == Scheme::Implicit; }

/**
 * @brief Indicates whether the coefficient is discretized with an explicit scheme.
 *
 * @return true if the associated scheme is Scheme::Explicit,
 *         false otherwise.
 */
bool SlothBaseCoefficient::is_explicit() const { return this->scheme_ == Scheme::Explicit; }

/**
 * @brief Indicates whether the coefficient is discretized with a semi-implicit scheme.
 *
 * @return true if the associated scheme is Scheme::SemiImplicit,
 *         false otherwise.
 */
bool SlothBaseCoefficient::is_semi_implicit() const {
  return this->scheme_ == Scheme::SemiImplicit;
}

/**
 * @brief Change the scheme of an analytical coefficient.
 *
 * @param scheme New scheme: Scheme::Implicit, Scheme::Explicit or Scheme::SemiImplicit.
 */
void SlothBaseCoefficient::set_scheme(Scheme scheme) {
  const auto analytical = [](const Scheme s) {
    return s == Scheme::Implicit || s == Scheme::Explicit || s == Scheme::SemiImplicit;
  };
  MFEM_VERIFY(analytical(this->scheme_) && analytical(scheme),
              "SlothBaseCoefficient::set_scheme: only for implicit, explicit or semi-implicit "
              "coefficients.");
  this->scheme_ = scheme;
}

/**
 * @brief Indicates whether the coefficient is scalar.
 *
 * @return true if the associated scheme is Scheme::Constant,
 *         false otherwise.
 */
bool SlothBaseCoefficient::is_scalar() const { return this->scheme_ == Scheme::Constant; }

/**
 * @brief Indicates whether the coefficient comes from a file.
 *
 * @return true if the associated type is File,
 *         false otherwise.
 */
bool SlothBaseCoefficient::is_file() const { return this->scheme_ == Scheme::File; }

/**
 * @brief Update the time associated with the coefficient
 *
 * @note this->time_ is the variable used to define time in FunctionCoefficients
 */
void SlothBaseCoefficient::set_time(double time) { this->coefficient_->set_time(time); }

/**
 * @brief Time of the coefficient (0 if it has no underlying function)
 */
double SlothBaseCoefficient::get_time() const {
  return this->coefficient_ != nullptr ? this->coefficient_->get_time() : 0.;
}

/**
 * @brief Time step of the current step (see FunctionCoefficient::set_time_step)
 */
void SlothBaseCoefficient::set_time_step(double dt) {
  if (this->coefficient_ != nullptr) this->coefficient_->set_time_step(dt);
}

/**
 * @brief Indicates whether the coefficient depends on the spatial coordinates
 */
bool SlothBaseCoefficient::uses_coordinates() const {
  return this->coefficient_ != nullptr && this->coefficient_->uses_coordinates();
}

/**
 * @brief True if the coefficient is a function of one variable only (see
 * FunctionCoefficient::is_single_variable)
 */
bool SlothBaseCoefficient::is_single_variable() const {
  return this->coefficient_ != nullptr && this->coefficient_->is_single_variable();
}

/**
 * @brief True if the two coefficients share the same function: a coefficient and its copies, e.g.
 * the same coefficient given to several blocks. They also share its time. Their schemes may be
 * different.
 *
 * @param other Other coefficient
 */
bool SlothBaseCoefficient::same_function(const SlothBaseCoefficient& other) const {
  return this->coefficient_ != nullptr && this->coefficient_ == other.coefficient_;
}

/**
 * @brief Set the physical coordinates of the point where the coefficient is evaluated
 *
 * @param x Physical coordinates
 */
void SlothBaseCoefficient::set_coordinates(std::span<const double> x) {
  this->coefficient_->set_coordinates(x);
}

/**
 * @brief Evaluation at a set of points with the evaluation structure of the coefficient.
 *
 * Same arguments and layout as eval_at_points (Coefficients/EvalAtPoints.hpp). The values are
 * those of the variables of the coefficient: the caller selects them according to the scheme
 * (current or previous values, explicit values for a semi-implicit coefficient).
 *
 * A coefficient from a file is evaluated at the physical points given in coordinates (see
 * FileCoefficient::eval_batch).
 *
 * @return false if the coefficient has no evaluation structure (constant, hand-written
 * FunctionCoefficient...): nothing is computed.
 */
bool SlothBaseCoefficient::eval_batch(const int npts, const mfem::Vector& values,
                                      const mfem::Vector& explicit_values,
                                      const mfem::Vector& auxiliary_values,
                                      const mfem::Vector& coordinates, mfem::Vector* F,
                                      mfem::Vector* gradient, mfem::Vector* hessian) const {
  if (this->coefficient_ == nullptr || this->is_scalar()) {
    return false;
  }
  return this->coefficient_->eval_batch(npts, values, explicit_values, auxiliary_values,
                                        coordinates, F, gradient, hessian);
}

/**
 * @brief The coefficient has an evaluation structure (eval_batch): not a constant nor a
 * coefficient from a file.
 */
bool SlothBaseCoefficient::has_batch() const {
  return this->coefficient_ != nullptr && !this->is_scalar() && !this->is_file() &&
         this->coefficient_->has_batch();
}

/**
 * @brief Number of variables declared by the coefficient (derivatives given by eval_batch when
 * has_batch()): 0 for a function of the auxiliary variables, coordinates or time only. A
 * coefficient without evaluation structure may declare it too (values given by
 * MfemFromSlothCoefficient).
 *
 * @return 0 for a constant coefficient or a coefficient from a file.
 */
int SlothBaseCoefficient::batch_nb_variables() const {
  if (this->coefficient_ == nullptr || this->is_scalar() || this->is_file()) {
    return 0;
  }
  return this->coefficient_->batch_nb_variables();
}

/**
 * @brief True if the coefficient is variational: energy density f(u, grad u), evaluated by
 * eval_variational_batch only (see FunctionCoefficient::is_variational).
 */
bool SlothBaseCoefficient::is_variational() const {
  return this->coefficient_ != nullptr && this->coefficient_->is_variational();
}

/**
 * @brief Dimension of the gradients of a variational coefficient, 0 otherwise
 */
int SlothBaseCoefficient::variational_dimension() const {
  return this->coefficient_ != nullptr ? this->coefficient_->variational_dimension() : 0;
}

/**
 * @brief Number of variables of a variational coefficient, 0 otherwise
 */
int SlothBaseCoefficient::variational_nb_variables() const {
  return this->coefficient_ != nullptr ? this->coefficient_->variational_nb_variables() : 0;
}

/**
 * @brief True if a variational coefficient reads the gradients of its explicit variables
 */
bool SlothBaseCoefficient::uses_explicit_gradients() const {
  return this->coefficient_ != nullptr && this->coefficient_->uses_explicit_gradients();
}

/**
 * @brief True if a variational coefficient reads the gradients of its auxiliary variables
 */
bool SlothBaseCoefficient::uses_auxiliary_gradients() const {
  return this->coefficient_ != nullptr && this->coefficient_->uses_auxiliary_gradients();
}

/**
 * @brief True for an isotropic coefficient (see FunctionCoefficient::is_isotropic)
 */
bool SlothBaseCoefficient::is_isotropic() const {
  return this->coefficient_ != nullptr && !this->is_scalar() && this->coefficient_->is_isotropic();
}

/**
 * @brief Evaluation of a variational coefficient at a set of points.
 *
 * Same arguments and layout as eval_variational_at_points (Coefficients/VariationalEval.hpp).
 * The values and gradients are those of the variables of the coefficient: the caller selects
 * them according to the scheme.
 *
 * @return false if the coefficient is not variational: nothing is computed.
 */
bool SlothBaseCoefficient::eval_variational_batch(
    const int npts, const mfem::Vector& values, const mfem::Vector& explicit_values,
    const mfem::Vector& auxiliary_values, const mfem::Vector& gradients,
    const mfem::Vector& explicit_gradients, const mfem::Vector& auxiliary_gradients,
    const mfem::Vector& coordinates, const VariationalBatch& outputs) const {
  if (this->coefficient_ == nullptr || this->is_scalar()) {
    return false;
  }
  return this->coefficient_->eval_variational_batch(npts, values, explicit_values, auxiliary_values,
                                                    gradients, explicit_gradients,
                                                    auxiliary_gradients, coordinates, outputs);
}

/**
 * @brief Set the boundary index for a coefficient.
 *
 * @param ids Vector of boundary ids where the coefficient should apply.
 */
void SlothBaseCoefficient::set_bdr_index_coef(std::vector<int> ids) { this->bdr_index_ = ids; }

/**
 * @brief Get the boundary index for a coefficient.
 *
 * @return Vector of boundary ids where the coefficient is applied.
 */
std::vector<int> SlothBaseCoefficient::get_bdr_index_coef() const { return this->bdr_index_; }

/**
 * @brief Set the names of the boundaries where the coefficient applies.
 *
 * The names are those of the Boundary objects of the BoundaryConditions of the variable. They are
 * converted into boundary indices, added to the ones given by set_bdr_index_coef(), when the
 * operator is initialized (BoundaryConditions::resolve_coefficient_boundaries()).
 *
 * @param names Names of the boundaries.
 */
void SlothBaseCoefficient::set_bdr_names_coef(std::vector<std::string> names) {
  this->bdr_names_ = std::move(names);
}

/**
 * @brief Get the names of the boundaries where the coefficient applies.
 *
 * @return Names given by set_bdr_names_coef().
 */
const std::vector<std::string>& SlothBaseCoefficient::get_bdr_names_coef() const {
  return this->bdr_names_;
}

/**
 * @brief Get the name of the coefficient
 *
 * @return std::string
 */
std::string SlothBaseCoefficient::get_name() { return this->name_; }

/**
 * @brief Set the name of the coefficient
 *
 * @param name Name of the coefficient.
 */
void SlothBaseCoefficient::set_name(const std::string& name) { this->name_ = name; }
