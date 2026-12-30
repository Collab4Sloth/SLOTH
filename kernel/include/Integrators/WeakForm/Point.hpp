/**
 * @file Point.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Integration point and column block seen by an integrand: values of its fields and
 * coefficients designated by the names of the integrand
 * @version 0.1
 * @date 2026-12-13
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

#include "Integrators/WeakForm/WeakForm.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

namespace weak_form {

namespace detail {
/// Coefficients of an integrand without enum Coef
enum class NoCoef {};

/// enum Coef of the integrand, NoCoef if it has none
template <class Integrand>
struct CoefOf {
  using type = NoCoef;
};
template <class Integrand>
  requires requires { typename Integrand::Coef; }
struct CoefOf<Integrand> {
  using type = typename Integrand::Coef;
};
/// Auxiliary variables of an integrand without enum Aux
enum class NoAux {};

/// enum Aux of the integrand, NoAux if it has none
template <class Integrand>
struct AuxOf {
  using type = NoAux;
};
template <class Integrand>
  requires requires { typename Integrand::Aux; }
struct AuxOf<Integrand> {
  using type = typename Integrand::Aux;
};
}  // namespace detail

/**
 * @brief Values of a coefficient at the points (see CoefficientAtPoints): value F[q], derivatives
 * with respect to the blocks dF[q nb + b] and d2F[(q nb + i) nb + j]. Pointers on arrays owned by
 * the integrator. The point q is numbered in the element, or in the mesh for residual_on_mesh.
 *
 * Uniform coefficient: the arrays hold the values of one point, read for all the points.
 *
 * @remark No default values: the type must be trivial to be stored in an mfem::Array, whose data
 * are read on the device. Initialise with {}: null pointers, zero, false.
 */
struct CoefficientView {
  const double* F;
  const double* dF;
  const double* d2F;
  int nb;            ///< number of blocks
  int var_blk;       ///< block of the variable of the coefficient (of_variable)
  bool is_explicit;  ///< explicit coefficient: no derivative in the Jacobian
  /// Variational coefficient F(u, grad u) (or_variational), Jacobian only:
  /// dF/d(grad u_b) [(q grad_nb + b) dim + d], nullptr otherwise
  const double* dF_dgrad;
  int grad_nb;   ///< variables of the variational coefficient: the blocks [0, grad_nb)
  int dim;       ///< dimension of its gradients
  bool uniform;  ///< same values at all the points: only those of one point are stored
};

/**
 * @brief Derivatives of a variational free energy f(u, grad u) at the points of an element (see
 * VariationalAtPoints): pointers on arrays owned by the integrator, layout of VariationalBatch.
 * Variables of f: the blocks [first_block, first_block + nb).
 */
struct EnergyView {
  const double* df_dvar = nullptr;         ///< df/du_b: [q nb + b]
  const double* df_dgrad = nullptr;        ///< df/d(grad u_b): [q ng + b dim + k]
  const double* d2f_dvar2 = nullptr;       ///< [(q nb + b) nb + j]
  const double* d2f_dvar_dgrad = nullptr;  ///< [(q nb + b) ng + j dim + k]
  const double* d2f_dgrad2 = nullptr;      ///< [(q ng + b dim + k) ng + j dim + l]
  const double* kappa = nullptr;           ///< isotropic energy: kappa_b, [q nb + b]
  int nb = 0;                              ///< number of variables of f
  int dim = 0;                             ///< dimension of the gradients
  int first_block = 0;                     ///< block of the first variable of f
  bool isotropic = false;                  ///< sum kappa_b/2 |grad u_b|^2 + g(u)
  bool with_second_derivatives = false;    ///< second derivatives computed (not explicit)
};

/**
 * @brief Data of the points of an element seen by one replica of the equations of an integrand: the
 * same for all the points of the element (filled once per element by PointIntegrator); the index
 * of the point is given to Point.
 */
struct PointData {
  int dim = 0;                        ///< space dimension
  const double* values = nullptr;     ///< values of the interpolated fields: [s]
  const double* gradients = nullptr;  ///< physical gradients: [s dim + d] (uses_gradients)
  /// Interpolated field and block of each member of the fields of the integrand:
  /// [field_offsets[f] + m] (one member for a field which is not All)
  const int* field_slots = nullptr;
  const int* field_blocks = nullptr;
  const int* field_offsets = nullptr;  ///< first member of each field: [f], nb_fields + 1 values
  int nb_fields = 0;                   ///< number of fields of the integrand
  const CoefficientView* coefficients = nullptr;  ///< coefficient of each Coef of the integrand
  int nb_coefficients = 0;                        ///< number of coefficients of the integrand
  const EnergyView* energy = nullptr;             ///< variational free energy of the integrand
  /// Advection velocity of the replica: [q dim + d], nullptr if it is not advected
  const double* velocity = nullptr;
  /// Unit outward normal on a boundary element: [q dim + d], nullptr in the domain
  const double* normals = nullptr;
  /// Auxiliary variables of the integrator at the points, current and at the beginning of the
  /// step: [q nb_aux_fields + k]
  const double* aux_values = nullptr;
  const double* aux_old_values = nullptr;
  /// Physical gradients of the auxiliary variables (current values): [(q nb_aux_fields + k) dim
  /// + d], nullptr if the physics does not use gradients
  const double* aux_gradients = nullptr;
  int nb_aux_fields = 0;  ///< number of auxiliary variables of the integrator
  /// Index k of each member of the Aux of the integrand: [aux_offsets[a] + m] (one member for an
  /// Aux which is not a family)
  const int* aux_indices = nullptr;
  const int* aux_offsets = nullptr;  ///< first member of each Aux: [a], nb_aux + 1 values
  int nb_aux = 0;                    ///< number of Aux of the integrand
  double theta = 1.;                 ///< weight of the theta-scheme
  double dt = 0.;                    ///< physical time step
  double time_step = 0.;             ///< time step of the unknown k (see Point)
  int replica = 0;                   ///< replica of the equations (member of the row family)
};

template <class Integrand>
class Point;

/**
 * @brief Column block of a derivative, seen by the integrand Integrand: either the block of one
 * of its fields, or a block on which one of its coefficients depends.
 */
template <class Integrand>
class Column {
 public:
  using Field = typename Integrand::Field;

  /**
   * @param block Column block
   * @param field_blocks Block of each member of the fields of the integrand for its replica:
   * field_blocks[field_offsets[f] + m]
   * @param field_offsets First member of each field of the integrand
   * @param nb_fields Number of fields of the integrand
   */
  MFEM_HOST_DEVICE Column(const int block, const int* field_blocks, const int* field_offsets,
                          const int nb_fields)
      : block_(block),
        field_blocks_(field_blocks),
        field_offsets_(field_offsets),
        nb_fields_(nb_fields) {}

  /// The column is the block of the field f
  MFEM_HOST_DEVICE bool is(const Field f) const {
    MFEM_ASSERT_KERNEL(static_cast<int>(f) < this->nb_fields_,
                       "Column::is: field not given to the integrand");
    return this->field_blocks_[this->field_offsets_[static_cast<int>(f)]] == this->block_;
  }

  /// Member of the field f (All) whose block is the column, -1 if none
  MFEM_HOST_DEVICE int member(const Field f) const {
    MFEM_ASSERT_KERNEL(static_cast<int>(f) < this->nb_fields_,
                       "Column::member: field not given to the integrand");
    const int first = this->field_offsets_[static_cast<int>(f)];
    const int size = this->field_offsets_[static_cast<int>(f) + 1] - first;
    const int m = this->block_ - this->field_blocks_[first];
    return (m >= 0 && m < size) ? m : -1;
  }

 private:
  friend class Point<Integrand>;
  int block_;
  const int* field_blocks_;
  const int* field_offsets_;
  int nb_fields_;
};

/**
 * @brief Integration point seen by the integrand Integrand, for one replica of its equations:
 * values and physical gradients of its fields, values and derivatives of its coefficients,
 * theta-scheme and time step. A view on the data of the element (PointData) at the point q of the
 * integration rule (not a node of the finite element).
 */
template <class Integrand>
class Point {
 public:
  using Field = typename Integrand::Field;
  using Coef = typename detail::CoefOf<Integrand>::type;
  using AuxVar = typename detail::AuxOf<Integrand>::type;

  /**
   * @param data Data of the points of the element for the replica of the equations
   * @param q Index of the point in the integration rule
   */
  MFEM_HOST_DEVICE Point(const PointData& data, const int q) : d_(data), q_(q) {}

  /// Value of the field f
  MFEM_HOST_DEVICE double value(const Field f) const { return this->d_.values[this->slot(f)]; }
  /// Physical gradient of the field f
  MFEM_HOST_DEVICE Vector3 grad(const Field f) const { return this->slot_gradient(this->slot(f)); }
  /// Value of the member m of the field f (All)
  MFEM_HOST_DEVICE double value(const Field f, const int m) const {
    return this->d_.values[this->slot(f, m)];
  }
  /// Physical gradient of the member m of the field f (All)
  MFEM_HOST_DEVICE Vector3 grad(const Field f, const int m) const {
    return this->slot_gradient(this->slot(f, m));
  }

  /// Coefficient c at the point
  MFEM_HOST_DEVICE double coef(const Coef c) const {
    const CoefficientView& v = this->view(c);
    return v.F[this->index(v)];
  }
  /// dF/du at the point with respect to the block of the column, zero for an explicit coefficient
  MFEM_HOST_DEVICE double du(const Coef c, const Column<Integrand>& col) const {
    const CoefficientView& v = this->view(c);
    return v.is_explicit ? 0. : v.dF[this->index(v) * v.nb + col.block_];
  }
  /// The coefficient c depends on the gradient of the block of the column: variational
  /// coefficient whose derivatives are computed (Jacobian, not explicit)
  MFEM_HOST_DEVICE bool has_dgrad(const Coef c, const Column<Integrand>& col) const {
    const CoefficientView& v = this->view(c);
    return v.dF_dgrad != nullptr && !v.is_explicit && col.block_ < v.grad_nb;
  }
  /// dF/d(grad u) at the point with respect to the block of the column (see has_dgrad)
  MFEM_HOST_DEVICE Vector3 dgrad(const Coef c, const Column<Integrand>& col) const {
    const CoefficientView& v = this->view(c);
    MFEM_ASSERT_KERNEL(this->has_dgrad(c, col), "Point::dgrad: no derivative");
    Vector3 g;
    const double* d = v.dF_dgrad + (this->index(v) * v.grad_nb + col.block_) * v.dim;
    for (int k = 0; k < v.dim; ++k) g[k] = d[k];
    return g;
  }
  /// The column is the block of the variable of the coefficient c (of_variable)
  MFEM_HOST_DEVICE bool is_variable(const Coef c, const Column<Integrand>& col) const {
    return col.block_ == this->view(c).var_blk;
  }
  /// F'(u): derivative with respect to the variable of the coefficient, at the values selected
  /// by the scheme, also for an explicit coefficient (derivative of an energy)
  MFEM_HOST_DEVICE double prime(const Coef c) const {
    const CoefficientView& v = this->view(c);
    return v.dF[this->index(v) * v.nb + v.var_blk];
  }
  /// d2F/du2 with respect to the variable of the coefficient
  MFEM_HOST_DEVICE double second(const Coef c) const {
    const CoefficientView& v = this->view(c);
    return v.d2F[(this->index(v) * v.nb + v.var_blk) * v.nb + v.var_blk];
  }
  /// d2F/du du_col with respect to the variable of the coefficient and the block of the column
  MFEM_HOST_DEVICE double second(const Coef c, const Column<Integrand>& col) const {
    const CoefficientView& v = this->view(c);
    return v.d2F[(this->index(v) * v.nb + v.var_blk) * v.nb + col.block_];
  }

  // Variational free energy f of the integrand (Equations::energy); the variable of f of a field is
  // the block of the field

  /// Isotropic energy f = sum kappa_b/2 |grad u_b|^2 + g(u)
  MFEM_HOST_DEVICE bool energy_is_isotropic() const { return this->energy().isotropic; }
  /// Second derivatives of f computed (energy which is not explicit)
  MFEM_HOST_DEVICE bool energy_has_second_derivatives() const {
    return this->energy().with_second_derivatives;
  }
  /// The column is a variable of f
  MFEM_HOST_DEVICE bool is_energy_variable(const Column<Integrand>& col) const {
    const int j = col.block_ - this->energy().first_block;
    return j >= 0 && j < this->energy().nb;
  }
  /**
   * @brief R += a (df/du_f psi + df/d(grad u_f) . grad(psi)), f the variable of the field
   *
   * @param f Field
   * @param a Factor
   * @param R Weak form, incremented
   */
  MFEM_HOST_DEVICE void add_energy_residual(const Field f, const double a, WeakForm& R) const {
    const EnergyView& e = this->energy();
    const int b = this->variable(f);
    const int ng = e.nb * e.dim;
    R.psi += a * e.df_dvar[this->q_ * e.nb + b];
    for (int k = 0; k < e.dim; ++k) R.grad_psi[k] += a * e.df_dgrad[this->q_ * ng + b * e.dim + k];
  }
  /**
   * @brief dR += a (second derivatives of f with respect to the variable of the field and to the
   * variable of the column); the column must be a variable of f
   *
   * @param f Field
   * @param col Column block
   * @param a Factor
   * @param dR Derivative of the weak form, incremented
   */
  MFEM_HOST_DEVICE void add_energy_jacobian(const Field f, const Column<Integrand>& col,
                                            const double a, WeakFormDerivative& dR) const {
    const EnergyView& e = this->energy();
    const int b = this->variable(f);
    const int j = col.block_ - e.first_block;
    const int nb = e.nb;
    const int ng = nb * e.dim;
    dR.psi.du += a * e.d2f_dvar2[(this->q_ * nb + b) * nb + j];
    for (int k = 0; k < e.dim; ++k) {
      dR.psi.grad_du[k] += a * e.d2f_dvar_dgrad[(this->q_ * nb + b) * ng + j * e.dim + k];
      dR.grad_psi.du[k] += a * e.d2f_dvar_dgrad[(this->q_ * nb + j) * ng + b * e.dim + k];
      for (int l = 0; l < e.dim; ++l) {
        dR.grad_psi.grad_du(k, l) +=
            a * e.d2f_dgrad2[(this->q_ * ng + b * e.dim + k) * ng + j * e.dim + l];
      }
    }
  }
  /// Isotropic energy: kappa of the variable of the field
  MFEM_HOST_DEVICE double kappa(const Field f) const {
    return this->energy().kappa[this->q_ * this->energy().nb + this->variable(f)];
  }
  /// Isotropic energy: dg/du of the variable of the field
  MFEM_HOST_DEVICE double dg(const Field f) const {
    return this->energy().df_dvar[this->q_ * this->energy().nb + this->variable(f)];
  }
  /// Isotropic energy: d2g/du du_col with respect to the variables of the field and of the column
  MFEM_HOST_DEVICE double d2g(const Field f, const Column<Integrand>& col) const {
    const EnergyView& e = this->energy();
    return e.d2f_dvar2[(this->q_ * e.nb + this->variable(f)) * e.nb + col.block_ - e.first_block];
  }

  /// The replica has an advection velocity (Equations::velocity)
  MFEM_HOST_DEVICE bool advected() const { return this->d_.velocity != nullptr; }
  /// Advection velocity at the point (value only, not derived)
  MFEM_HOST_DEVICE Vector3 velocity() const {
    MFEM_ASSERT_KERNEL(this->d_.velocity != nullptr,
                       "Point::velocity: the replica is not advected");
    Vector3 v;
    for (int k = 0; k < this->d_.dim; ++k) v[k] = this->d_.velocity[this->q_ * this->d_.dim + k];
    return v;
  }
  /// Unit outward normal at a point of a boundary element
  MFEM_HOST_DEVICE Vector3 normal() const {
    MFEM_ASSERT_KERNEL(this->d_.normals != nullptr, "Point::normal: not a boundary element");
    Vector3 n;
    for (int k = 0; k < this->d_.dim; ++k) n[k] = this->d_.normals[this->q_ * this->d_.dim + k];
    return n;
  }

  /// Auxiliary variable a at the point (current values)
  MFEM_HOST_DEVICE double aux(const AuxVar a) const {
    return this->d_.aux_values[this->q_ * this->d_.nb_aux_fields + this->aux_index(a)];
  }
  /// Auxiliary variable a at the point, at the beginning of the step
  MFEM_HOST_DEVICE double aux_old(const AuxVar a) const {
    return this->d_.aux_old_values[this->q_ * this->d_.nb_aux_fields + this->aux_index(a)];
  }
  /// Physical gradient of the auxiliary variable a (current values)
  MFEM_HOST_DEVICE Vector3 grad_aux(const AuxVar a) const {
    return this->aux_gradient(this->aux_index(a));
  }
  /// Number of members of the family of auxiliary variables a (AuxDecl::each)
  MFEM_HOST_DEVICE int aux_size(const AuxVar a) const {
    MFEM_ASSERT_KERNEL(static_cast<int>(a) < this->d_.nb_aux,
                       "Point: auxiliary variable not given");
    return this->d_.aux_offsets[static_cast<int>(a) + 1] -
           this->d_.aux_offsets[static_cast<int>(a)];
  }
  /// Member m of the family of auxiliary variables a (current values)
  MFEM_HOST_DEVICE double aux(const AuxVar a, const int m) const {
    return this->d_.aux_values[this->q_ * this->d_.nb_aux_fields + this->aux_index(a, m)];
  }
  /// Member m of the family of auxiliary variables a, at the beginning of the step
  MFEM_HOST_DEVICE double aux_old(const AuxVar a, const int m) const {
    return this->d_.aux_old_values[this->q_ * this->d_.nb_aux_fields + this->aux_index(a, m)];
  }
  /// Physical gradient of the member m of the family of auxiliary variables a
  MFEM_HOST_DEVICE Vector3 grad_aux(const AuxVar a, const int m) const {
    return this->aux_gradient(this->aux_index(a, m));
  }

  /// Weight of the theta-scheme
  MFEM_HOST_DEVICE double theta() const { return this->d_.theta; }
  /// Physical time step
  MFEM_HOST_DEVICE double dt() const { return this->d_.dt; }
  /// Time step of the integrators of the time derivative, whose unknown is k = du/dt: the values
  /// at the end of the step are u_old + time_step k (time_step differs from dt for the stages of
  /// SDIRK and BDF2), d/dk = time_step d/du for the coefficients at_end_of_step
  MFEM_HOST_DEVICE double time_step() const { return this->d_.time_step; }
  /// Replica of the equations (member of the row family)
  MFEM_HOST_DEVICE int replica() const { return this->d_.replica; }
  /// Space dimension
  MFEM_HOST_DEVICE int dim() const { return this->d_.dim; }

 private:
  const PointData& d_;
  int q_;

  MFEM_HOST_DEVICE int slot(const Field f) const {
    MFEM_ASSERT_KERNEL(static_cast<int>(f) < this->d_.nb_fields,
                       "Point: field not given to the integrand");
    return this->d_.field_slots[this->d_.field_offsets[static_cast<int>(f)]];
  }
  /// Slot of the member m of the field f
  MFEM_HOST_DEVICE int slot(const Field f, const int m) const {
    MFEM_ASSERT_KERNEL(static_cast<int>(f) < this->d_.nb_fields,
                       "Point: field not given to the integrand");
    const int first = this->d_.field_offsets[static_cast<int>(f)];
    MFEM_ASSERT_KERNEL(m >= 0 && first + m < this->d_.field_offsets[static_cast<int>(f) + 1],
                       "Point: member not in the field");
    return this->d_.field_slots[first + m];
  }
  MFEM_HOST_DEVICE Vector3 slot_gradient(const int s) const {
    Vector3 g;
    MFEM_ASSERT_KERNEL(this->d_.gradients != nullptr, "Point::grad: gradients not computed");
    for (int k = 0; k < this->d_.dim; ++k) g[k] = this->d_.gradients[s * this->d_.dim + k];
    return g;
  }
  MFEM_HOST_DEVICE const EnergyView& energy() const {
    MFEM_ASSERT_KERNEL(this->d_.energy != nullptr,
                       "Point: no variational energy given to the integrand");
    return *this->d_.energy;
  }
  /// Variable of the energy of the field f
  MFEM_HOST_DEVICE int variable(const Field f) const {
    MFEM_ASSERT_KERNEL(static_cast<int>(f) < this->d_.nb_fields,
                       "Point: field not given to the integrand");
    return this->d_.field_blocks[this->d_.field_offsets[static_cast<int>(f)]] -
           this->energy().first_block;
  }
  MFEM_HOST_DEVICE int aux_index(const AuxVar a) const {
    MFEM_ASSERT_KERNEL(static_cast<int>(a) < this->d_.nb_aux,
                       "Point: auxiliary variable not given");
    return this->d_.aux_indices[this->d_.aux_offsets[static_cast<int>(a)]];
  }
  MFEM_HOST_DEVICE int aux_index(const AuxVar a, const int m) const {
    MFEM_ASSERT_KERNEL(m >= 0 && m < this->aux_size(a),
                       "Point: member not in the auxiliary family");
    return this->d_.aux_indices[this->d_.aux_offsets[static_cast<int>(a)] + m];
  }
  MFEM_HOST_DEVICE Vector3 aux_gradient(const int k) const {
    Vector3 g;
    MFEM_ASSERT_KERNEL(this->d_.aux_gradients != nullptr,
                       "Point::grad_aux: gradients not computed");
    const double* grad =
        this->d_.aux_gradients + (this->q_ * this->d_.nb_aux_fields + k) * this->d_.dim;
    for (int c = 0; c < this->d_.dim; ++c) g[c] = grad[c];
    return g;
  }
  /// Index of the values of a coefficient at the point: 0 if it is uniform
  MFEM_HOST_DEVICE int index(const CoefficientView& v) const { return v.uniform ? 0 : this->q_; }
  MFEM_HOST_DEVICE const CoefficientView& view(const Coef c) const {
    MFEM_ASSERT_KERNEL(static_cast<int>(c) < this->d_.nb_coefficients,
                       "Point: coefficient not given to the integrand");
    return this->d_.coefficients[static_cast<int>(c)];
  }
};

}  // namespace weak_form
