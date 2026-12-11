/**
 * @file SlothNLFormIntegrator.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Class prodiving common methods to all NLFormIntegrators
 * @version 0.1
 * @date 2025-09-05
 *
 * @copyright CEA (C) 2025
 *
 * @anchor SlothNLFormIntegrator
 *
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

#include <algorithm>
#include <cstddef>
#include <list>
#include <optional>
#include <span>
#include <string>
#include <typeinfo>
#include <utility>
#include <vector>

#include "Coefficients/Coefficient.hpp"
#include "Coefficients/Coefficients.hpp"
#include "MAToolsProfiling/MATimersAPI.hxx"
#include "Options/ProblemsOptions.hpp"
#include "Parameters/Parameters.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Class prodiving common methods to all NLFormIntegrators
 *
 */
template <class VARS>
class SlothNLFormIntegrator : public mfem::BlockNonlinearFormIntegrator {
 private:
  std::vector<double> u_end_;  ///< see values_at_end_of_step
  /// Values given to a coefficient: all the blocks {u, u_old}, or block var_blk only for a
  /// coefficient of one variable
  std::pair<std::span<const double>, std::span<const double>> coefficient_inputs(
      const Coefficient& coef, const std::span<const double>& values, const int var_blk) const;

  void manage_auxiliary_variables(std::vector<VARS*> auxvars);

  std::vector<mfem::ParGridFunction> vect_aux_gf_;
  std::vector<mfem::Vector> vect_aux_old_gf_;
  std::vector<std::vector<std::string>> vect_aux_infos_;

  mfem::Vector grad_dofs_;  ///< work vector of element_gradient()

  // Work data of prepare_element_values() / values_at_ip()
  const mfem::IntegrationRule* ipv_ir_ = nullptr;  ///< rule of the cached table (nullptr: none)
  int ipv_element_ = -1;                           ///< element of the cached table
  int ipv_nb_ = 0;                                 ///< number of blocks of the cached table
  std::size_t ipv_naux_ = 0;                       ///< number of auxiliary fields of the table
  std::vector<double> ipv_u_table_;                ///< {u, u_old} at each point (nip x 2 nb)
  std::vector<double> ipv_aux_table_;              ///< auxiliary fields at each point (nip x naux)
  std::vector<double> ipv_u_;                      ///< {u, u_old} at one point (no table)
  std::vector<double> ipv_aux_;                    ///< auxiliary fields at one point (no table)
  std::vector<mfem::Vector> ipv_uold_dofs_;        ///< element dofs of u_old (one per block)
  std::vector<mfem::Vector> ipv_aux_dofs_;         ///< element dofs of the auxiliary fields
  std::vector<char> ipv_aux_dot_;                  ///< aux k evaluated from its element dofs
  mfem::Vector ipv_shape_;                         ///< shape functions at one point

  // Work data of eval_coefficient_at_points()
  std::vector<double> cap_u_;    ///< {u, u_old} at each point of the element (nip x 2 nb)
  std::vector<double> cap_aux_;  ///< auxiliary fields at each point of the element (nip x naux)
  std::vector<double> cap_u_end_of_step_;  ///< {u_old + dt k, u_old} at each point (nip x 2 nb)
  mfem::DenseMatrix cap_points_;           ///< physical coordinates of the points (dim x nip)

 protected:
  bool isAxisymmetric() const noexcept;

  //////////////////////////////////////////////////////////////////////////////
  // Evaluation of {u, u_old} and of the auxiliary fields at integration points
  //////////////////////////////////////////////////////////////////////////////
  /// Values returned by values_at_ip()
  struct IpValues {
    std::span<const double> u;    ///< [u_0..u_{n-1}, u_old_0..u_old_{n-1}]
    std::span<const double> aux;  ///< auxiliary fields
  };

  static bool same_finite_element(const mfem::FiniteElement& a, const mfem::FiniteElement& b);
  static bool same_finite_elements(const mfem::Array<const mfem::FiniteElement*>& el);

  void prepare_element_values(const mfem::Array<const mfem::FiniteElement*>& el,
                              mfem::ElementTransformation& Tr,
                              const mfem::Array<const mfem::Vector*>& elfun,
                              const std::vector<mfem::ParGridFunction>& aux_gf,
                              const mfem::IntegrationRule& ir);

  IpValues values_at_ip(const mfem::IntegrationRule& ir, const int i, const mfem::Vector& Psi,
                        const mfem::Array<const mfem::Vector*>& elfun,
                        const std::vector<mfem::ParGridFunction>& aux_gf,
                        mfem::ElementTransformation& Tr);

  void element_gradient(const mfem::ParGridFunction& gf, const mfem::ElementTransformation& Tr,
                        const mfem::DenseMatrix& gradPsi, mfem::Vector& grad);
  Geometry geometry_ = Geometry::Cartesian;
  double time_step_;
  /// Physical time step of the current step. time_step_ is the time step given to
  /// ImplicitSolve (u = u_old + time_step_ k): it differs from the physical time step for
  /// SDIRK stages (gamma dt) and BDF2 (beta dt). Equal to time_step_ if not set.
  double physical_time_step_{-1.};
  /// History of the multistep scheme of the current step, set by TransientOperator (BDF2 with a
  /// previous step): u^{n+1} - a u^n + b u^{n-1} = beta dt_n f(u^{n+1}), beta dt_n being
  /// time_step_. Empty for a one-step scheme and for a backward Euler step of BDF2.
  struct MultistepHistory {
    std::vector<mfem::ParGridFunction> u_n;    ///< u^n of each block
    std::vector<mfem::ParGridFunction> u_nm1;  ///< u^{n-1} of each block
    double a = 1.;                             ///< coefficient of u^n
    double b = 0.;                             ///< coefficient of u^{n-1}
  };
  std::optional<MultistepHistory> multistep_history_;
  /// Weight of the theta-scheme: the terms of the integrator treated by the scheme are evaluated
  /// with theta u + (1 - theta) u_old (1: implicit Euler, 1/2: Crank-Nicolson). Given by the
  /// parameter "<integrator name>.theta" of the operator (see OperatorBase::set_nlfi_ptr).
  double theta_{1.};

  std::string integrator_name_ = "";

  // Current integration point (used by file-based coefficients)
  mfem::ElementTransformation* current_tr_ = nullptr;  ///< Transformation of the current element
  mfem::Vector x_ip_;        ///< Physical coordinates of the current integration point
  bool x_ip_valid_ = false;  ///< True if x_ip_ matches the current integration point

  void set_int_point(mfem::ElementTransformation& Tr, const mfem::IntegrationPoint& ip);
  std::span<const double> get_physical_point();

  virtual void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el,
                                     mfem::ElementTransformation& Tr,
                                     const mfem::Array<const mfem::Vector*>& elfun,
                                     const mfem::Array<mfem::Vector*>& elvect) = 0;

  virtual void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                   mfem::ElementTransformation& Tr,
                                   const mfem::Array<const mfem::Vector*>& elfun,
                                   const mfem::Array2D<mfem::DenseMatrix*>& elmat) = 0;
  virtual void get_coefficients() = 0;

  std::vector<mfem::ParGridFunction> u_old_;
  std::vector<mfem::ParGridFunction> aux_gf_;
  std::vector<mfem::ParGridFunction> aux_old_gf_;
  std::vector<std::vector<std::string>> aux_infos_;

  std::vector<VARS*> auxvariables_;
  Parameters params_;
  std::vector<Coefficients> coefficients_;
  unsigned int nb_blk_;
  unsigned int nb_vaux_;

  std::vector<mfem::ParGridFunction> get_aux_gf();
  std::vector<std::vector<std::string>> get_aux_infos();

  void check_coefficient_types(std::list<GlossaryType> expected_type);
  std::optional<Coefficient> get_coefficient(const int blk, GlossaryType type, unsigned int id,
                                             std::optional<int> bdr_id = std::nullopt);
  std::optional<Coefficient> get_coefficient(const int blk, const std::string& custom_name,
                                             unsigned int id,
                                             std::optional<int> bdr_id = std::nullopt);
  void check_custom_coefficient_names(const std::list<std::string>& expected_names);

  // Evaluation of a coefficient and of its derivatives at the current integration point.
  // The coefficient is passed by reference (no copy at each integration point) and may be
  // modified (coordinates set before evaluation).
  // var_blk: block of the variable of a coefficient of one variable (W, H...: see
  // FunctionCoefficient::is_single_variable); such a coefficient is evaluated on u[var_blk]
  // only, and its derivatives with respect to the other blocks are zero. Ignored for the
  // other coefficients, which receive all the blocks.
  double eval_coefficient(Coefficient& coef, const std::span<const double>& values,
                          const std::span<const double>& aux_values, const int var_blk = 0);
  double eval_gradient_coefficient(Coefficient& coef, const int blk,
                                   const std::span<const double>& values,
                                   const std::span<const double>& aux_values,
                                   const int var_blk = 0);
  double eval_gradient_energy_coefficient(Coefficient& coef, const int blk,
                                          const std::span<const double>& values,
                                          const std::span<const double>& aux_values,
                                          const int var_blk = 0);
  double eval_hessian_coefficient(Coefficient& coef, const int iblk, const int jblk,
                                  const std::span<const double>& values,
                                  const std::span<const double>& aux_values, const int var_blk = 0);

  //////////////////////////////////////////////////////////////////////////////
  // Evaluation of a coefficient at all the integration points of an element
  //////////////////////////////////////////////////////////////////////////////
  /// Outputs of eval_coefficient_at_points (combined with |)
  enum CoefficientOutput : unsigned int {
    CoefValue = 1u,             ///< value of the coefficient
    CoefFirstDerivative = 2u,   ///< first derivatives with respect to the blocks
    CoefSecondDerivative = 4u,  ///< second derivatives with respect to the blocks
  };

  /// Values of a coefficient at the integration points of an element, filled by
  /// eval_coefficient_at_points. The derivatives are given with respect to the blocks of the
  /// integrator, with the same rules as the point by point evaluation (eval_coefficient,
  /// eval_gradient_coefficient, eval_gradient_energy_coefficient, eval_hessian_coefficient).
  struct CoefficientAtPoints {
    int nb = 0;                ///< number of blocks
    bool is_explicit = false;  ///< explicit coefficient: no derivative in the Jacobian
    bool by_batch = false;     ///< evaluated by batch (eval_batch), not point by point
    std::vector<double> F;     ///< value at point q: F[q]
    std::vector<double> dF;    ///< dF/du_b at point q: dF[q nb + b]
    std::vector<double> d2F;   ///< d2F/du_i du_j at point q: d2F[(q nb + i) nb + j]

    // Inputs and outputs of the evaluation by batch (FunctionCoefficient::eval_batch)
    mfem::Vector values, explicit_values, auxiliary_values, coordinates;
    mfem::Vector batch_F, batch_gradient, batch_hessian;

    /// Value at point q (as eval_coefficient)
    double value(const int q) const { return F[static_cast<std::size_t>(q)]; }
    /// dF/du_b at point q, zero for an explicit coefficient (as eval_gradient_coefficient)
    double derivative(const int q, const int b) const {
      return is_explicit ? 0. : dF[static_cast<std::size_t>(q * nb + b)];
    }
    /// dF/du_b at point q, at the values selected by the scheme, also for an explicit
    /// coefficient (as eval_gradient_energy_coefficient)
    double energy_derivative(const int q, const int b) const {
      return dF[static_cast<std::size_t>(q * nb + b)];
    }
    /// d2F/du_i du_j at point q, zero for an explicit coefficient (as eval_hessian_coefficient)
    double second_derivative(const int q, const int i, const int j) const {
      return d2F[static_cast<std::size_t>((q * nb + i) * nb + j)];
    }
  };

  /// Values of the variables given to the coefficients by eval_coefficient_at_points
  enum class ValuesAt {
    Unknowns,   ///< {u, u_old}: values of the unknowns of the integrator
    EndOfStep,  ///< {u_old + dt k, u_old}: integrators of the time derivative, whose unknown is
                ///< k = du/dt (see values_at_end_of_step)
    Current     ///< {u, u}: energies of the system, explicit and semi-implicit coefficients
                ///< evaluated with the current values
  };

  void eval_coefficient_at_points(Coefficient& coef, const int var_blk, const unsigned int outputs,
                                  const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                                  const mfem::IntegrationRule& ir,
                                  const mfem::Array<const mfem::Vector*>& elfun,
                                  const std::vector<mfem::ParGridFunction>& aux_gf,
                                  CoefficientAtPoints& out,
                                  const ValuesAt values_at = ValuesAt::Unknowns);

  void auxiliary_fields_at_points(const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                                  const mfem::IntegrationRule& ir,
                                  const std::vector<mfem::ParGridFunction>& aux_gf,
                                  mfem::Vector& values, mfem::Vector* gradients);

  /// Variational free energy f(u, grad u) at the integration points of an element (see
  /// variational_at_points): derivatives with the layout of VariationalBatch (values of one
  /// point contiguous), inputs and work data
  struct VariationalAtPoints {
    int nb = 0;                            ///< number of variables of f: the first nb blocks
    int dim = 0;                           ///< dimension of the gradients
    bool isotropic = false;                ///< kappa in place of the derivatives w.r.t. gradients
    bool with_second_derivatives = false;  ///< second derivatives computed (energy not explicit)
    mfem::Vector df_dvar, df_dgrad, d2f_dvar2, d2f_dvar_dgrad, d2f_dgrad2;
    mfem::Vector kappa;  ///< isotropic energy: kappa_b at point q, kappa[q nb + b]
    // Inputs of the energy
    std::vector<mfem::Vector> dofs_u, dofs_u_old;
    mfem::Vector values, explicit_values, auxiliary_values;
    mfem::Vector gradients, explicit_gradients, auxiliary_gradients, coordinates;
    mfem::DenseMatrix points;
    // Work data of add_variational_vector and add_variational_grad
    mfem::Vector flux, row, column;
    mfem::DenseMatrix block_hessian, gradPsi_hessian;
  };
  void variational_at_points(const Coefficient& f, const int nb_variables, const bool isotropic,
                             const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                             const mfem::IntegrationRule& ir,
                             const mfem::Array<const mfem::Vector*>& elfun,
                             const std::vector<mfem::ParGridFunction>& aux_gf, const bool jacobian,
                             VariationalAtPoints& v);
  void add_variational_vector(VariationalAtPoints& v, const int q, const int b, const double a,
                              const mfem::Vector& Psi, const mfem::DenseMatrix& gradPsi,
                              mfem::Vector& elvect);
  void add_variational_grad(VariationalAtPoints& v, const int q, const int b, const int j,
                            const double a, const mfem::Vector& Psi,
                            const mfem::DenseMatrix& gradPsi, mfem::DenseMatrix& mat);

  /// Values {u, u_old} and auxiliary fields at the integration points of an element
  struct ElementValues {
    std::span<const double> u_uold;  ///< [u_0..u_{nb-1}, u_old_0..u_old_{nb-1}] at each point
    std::span<const double> aux;     ///< auxiliary fields at each point
    std::size_t nb = 0;              ///< number of blocks
    std::size_t naux = 0;            ///< number of auxiliary fields

    /// [u_0..u_{nb-1}, u_old_0..u_old_{nb-1}] at point q
    std::span<const double> u_uold_at(const std::size_t q) const {
      return u_uold.subspan(q * 2 * nb, 2 * nb);
    }
    /// Auxiliary fields at point q
    std::span<const double> aux_at(const std::size_t q) const {
      return aux.subspan(q * naux, naux);
    }
  };

  /// Integration rule of the element: the one of the assembly, used to prepare the coefficients
  /// on the local mesh (default: order 2 p + order of the transformation)
  virtual const mfem::IntegrationRule& integration_rule(const mfem::FiniteElement& fe,
                                                        mfem::ElementTransformation& Tr) const;
  void prepare_on_mesh(Coefficient& coef, const int var_blk, const unsigned int residual_outputs,
                       const unsigned int jacobian_outputs,
                       const std::vector<mfem::ParGridFunction>& aux_gf,
                       const ValuesAt values_at = ValuesAt::Unknowns);
  bool values_prepared_on_mesh(const int elem, const mfem::IntegrationRule& ir) const;
  std::optional<ElementValues> prepared_values(const int elem, const mfem::IntegrationRule& ir,
                                               const std::vector<mfem::ParGridFunction>& aux_gf,
                                               const ValuesAt values_at = ValuesAt::Unknowns) const;
  bool read_prepared_coefficient(const Coefficient& coef, const int var_blk,
                                 const unsigned int outputs,
                                 const std::vector<mfem::ParGridFunction>& aux_gf,
                                 const ValuesAt values_at, const int elem,
                                 const mfem::IntegrationRule& ir, CoefficientAtPoints& out) const;

 private:
  // Steps of eval_coefficient_at_points

  ElementValues values_at_points(const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                                 const mfem::IntegrationRule& ir,
                                 const mfem::Array<const mfem::Vector*>& elfun,
                                 const std::vector<mfem::ParGridFunction>& aux_gf,
                                 const ValuesAt values_at);
  bool eval_by_batch(const Coefficient& coef, const int var_blk, const unsigned int outputs,
                     const int npts, const ElementValues& values,
                     const std::span<const double>& coordinates, CoefficientAtPoints& out);
  void eval_point_by_point(Coefficient& coef, const int var_blk, const unsigned int outputs,
                           mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
                           const ElementValues& values, CoefficientAtPoints& out);
  void eval_file_at_points(const Coefficient& coef, mfem::ElementTransformation& Tr,
                           const mfem::IntegrationRule& ir, CoefficientAtPoints& out);

  // Evaluation at all the quadrature points of the local mesh (see prepare_quadrature_points)
  /// Coefficient declared with prepare_on_mesh and its values at the points of the local mesh.
  /// Vectors on the host or on the device (mfem::Vector), point by point: value F[q], derivatives
  /// with respect to the blocks dF[q nb + b], d2F[(q nb + i) nb + j] (see CoefficientAtPoints).
  struct MeshCoefficient {
    const Coefficient* coef = nullptr;
    int var_blk = 0;
    unsigned int residual_outputs = 0;
    unsigned int jacobian_outputs = 0;
    const std::vector<mfem::ParGridFunction>* aux_gf = nullptr;
    ValuesAt values_at = ValuesAt::Unknowns;
    unsigned int prepared_outputs = 0;     ///< outputs available (0: not prepared)
    int nb = 0;                            ///< number of blocks
    bool is_explicit = false;              ///< explicit coefficient
    mfem::Vector values, explicit_values;  ///< variables given to the coefficient at the points
    mfem::Vector F;                        ///< value at the points
    mfem::Vector gradient, hessian;        ///< derivatives with respect to its variables
    mfem::Vector dF, d2F;                  ///< derivatives with respect to the blocks
  };
  /// {u, u_old} and auxiliary fields at all the points of the local mesh (layout of ElementValues),
  /// on the host or on the device (mfem::Vector)
  struct MeshValues {
    const std::vector<mfem::ParGridFunction>* aux_gf = nullptr;
    ValuesAt values_at = ValuesAt::Unknowns;
    std::size_t nb = 0;  ///< number of blocks
    bool used = false;   ///< used by a coefficient for the current assembly (prepared)
    mfem::Vector u_uold;
    mfem::Vector aux;
  };
  std::vector<MeshCoefficient> mesh_coefficients_;
  bool mesh_prepared_ = false;  ///< values prepared for the current assembly
  /// A declared coefficient is evaluated during the assembly with the values at the points of
  /// the element (no evaluation structure): see values_prepared_on_mesh
  bool mesh_needs_element_values_ = false;
  std::vector<MeshValues> mesh_values_;
  std::vector<const mfem::IntegrationRule*> mesh_rules_;  ///< rule of each element (nullptr: none)
  std::vector<std::size_t> mesh_offsets_;  ///< first point of each element (size: elements + 1)
  mfem::Vector mesh_coordinates_;          ///< physical coordinates of the points (dim per point)
  mfem::Array<int> mesh_vdofs_;            ///< work data of prepare_quadrature_points
  std::vector<mfem::Vector> mesh_elfun_;   ///< element dofs of each block
  // Work data of values_by_interpolation
  mfem::Vector mesh_e_vec_;                ///< dofs element by element (E-vector)
  std::vector<mfem::Vector> mesh_q_u_;     ///< u of each block at the points
  std::vector<mfem::Vector> mesh_q_uold_;  ///< u_old of each block at the points (once)
  const mfem::IntegrationRule* mesh_q_uold_ir_ = nullptr;  ///< rule of mesh_q_uold_
  std::vector<mfem::Vector> mesh_q_aux_;                   ///< auxiliary fields at the points
  void values_by_element(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                         const mfem::BlockVector& x, const mfem::Array<int>* bdr_marker,
                         const bool coordinates);
  bool values_by_interpolation(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                               const mfem::BlockVector& x, const bool coordinates);
  void eval_on_mesh(MeshCoefficient& m, const unsigned int outputs, const MeshValues& values);
  std::span<const double> element_coordinates(mfem::ElementTransformation& Tr,
                                              const mfem::IntegrationRule& ir);

 protected:
  // Integrators of the time derivative: their unknown is k = du/dt, and u at the end of the
  // step is u_old + dt k (u_old: values given to the integrator, dt: time_step_; see
  // TransientOperator::ImplicitSolve). Returns {u_old + dt k, u_old} from {k, u_old}, so that
  // an implicit coefficient is evaluated at the end of the step.
  std::span<const double> values_at_end_of_step(const std::span<const double>& values);

 private:
  // Energies of the system (see system_energies)
  std::optional<Coefficient> system_free_energy_;      ///< FreeEnergy of block 0
  std::optional<Coefficient> system_gradient_energy_;  ///< GradientEnergy of block 0, if given
  CoefficientAtPoints se_free_energy_;                 ///< free energy at the points
  CoefficientAtPoints ci_values_;       ///< coefficient at the points (see coefficient_integrals)
  std::vector<mfem::Vector> se_dofs_;   ///< element dofs of the blocks
  std::vector<mfem::Vector> afp_dofs_;  ///< see auxiliary_fields_at_points
  mfem::Vector afp_grad_;               ///< see auxiliary_fields_at_points
  mfem::Vector se_values_, se_gradients_, se_aux_values_, se_aux_gradients_, se_coordinates_;
  mfem::Vector se_zero_gradients_, se_zero_aux_gradients_, se_F_, se_F0_;
  mfem::DenseMatrix se_points_;  ///< physical coordinates of the points (dim x nip)

  void classic_system_energies(const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                               const mfem::IntegrationRule& ir,
                               const mfem::Array<const mfem::Vector*>& elfun, double& density,
                               double& interface);
  void variational_system_energies(const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                                   const mfem::IntegrationRule& ir, double& density,
                                   double& interface);

 public:
  /// Energies of the system on an element (see system_energies)
  struct SystemEnergies {
    double density = 0.;    ///< integral of the free energy density
    double interface = 0.;  ///< twice the integral of the gradient terms
  };
  bool prepare_system_energies();
  bool has_interface_energy() const;
  SystemEnergies system_energies(const mfem::Array<const mfem::FiniteElement*>& el,
                                 mfem::ElementTransformation& Tr,
                                 const mfem::Array<const mfem::Vector*>& elfun);
  /// Integrals of coefficients on an element, at the integration points of the assembly
  std::vector<double> coefficient_integrals(std::vector<Coefficient>& coefficients,
                                            const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun);
  /// Coefficient at the integration points of an element for given element dofs (e.g. those of
  /// a previous state), with the values {u, u}: the tables of the assembly are not used
  void eval_coefficient_with_dofs(Coefficient& coef, const int var_blk, const unsigned int outputs,
                                  const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                                  const mfem::IntegrationRule& ir,
                                  const mfem::Array<const mfem::Vector*>& elfun,
                                  const std::vector<mfem::ParGridFunction>& aux_gf,
                                  CoefficientAtPoints& out);

  /// Physical time step of the current step (see physical_time_step_)
  void set_physical_time_step(const double dt);
  double get_physical_time_step() const;
  /// History of the multistep scheme of the current step (see multistep_history_)
  void set_multistep_history(std::vector<mfem::ParGridFunction> u_n,
                             std::vector<mfem::ParGridFunction> u_nm1, const double a,
                             const double b);

  //////////////////////////////////////////////////////////////////////////////
  // Coefficients evaluated at all the quadrature points of the local mesh, before the assembly
  //////////////////////////////////////////////////////////////////////////////
  /// Assembly for which the coefficients are prepared
  enum class Assembly {
    Residual,  ///< Mult: outputs of the residual
    Jacobian   ///< GetGradient: outputs of the Jacobian
  };
  /// True if values are prepared at the quadrature points of the local mesh before each assembly:
  /// by default, if coefficients are declared with prepare_on_mesh
  virtual bool uses_quadrature_points() const { return !this->mesh_coefficients_.empty(); }
  virtual void prepare_quadrature_points(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                                         const mfem::BlockVector& x, const Assembly assembly,
                                         const mfem::Array<int>* bdr_marker);
  virtual void clear_quadrature_points();

  /// True if the integrator implements the theta-scheme (see theta_). An integrator which does
  /// not implement it can only be used with theta = 1.
  virtual bool supports_theta() const { return false; }
  void set_theta(const double theta);
  double get_theta() const { return this->theta_; }

  virtual std::vector<std::pair<int, int>> time_derivative_map() const { return {}; }
  virtual void init() = 0;
  SlothNLFormIntegrator(Geometry geometry, const double time_step,
                        const std::vector<mfem::ParGridFunction> u_old,
                        const std::vector<mfem::ParGridFunction> aux_old, const Parameters& params,
                        std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients);
  virtual ~SlothNLFormIntegrator() = default;
};

#include "Integrators/SlothNLFormIntegrator.tpp"
