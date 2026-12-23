/**
 * @file SlothNLFormIntegrator.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Class providing common methods to all NLFormIntegrators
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
#include <initializer_list>
#include <list>
#include <optional>
#include <span>
#include <string>
#include <typeinfo>
#include <utility>
#include <vector>

#include "Coefficients/Coefficient.hpp"
#include "Coefficients/CoefficientAtPoints.hpp"
#include "Coefficients/Coefficients.hpp"
#include "Coefficients/VariationalAtPoints.hpp"
#include "Integrators/WeakForm/WeakForm.hpp"
#include "MAToolsProfiling/MATimersAPI.hxx"
#include "Options/ProblemsOptions.hpp"
#include "Parameters/Parameters.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Class providing common methods to all NLFormIntegrators
 *
 * In the comments, a "point" is always an integration point of the rule of the element (nip points
 * per element), never a node of the finite element: the values at the nodes are called dofs.
 *
 */
template <class VARS>
class SlothNLFormIntegrator : public mfem::BlockNonlinearFormIntegrator {
 public:
  //////////////////////////////////////////////////////////////////////////////
  // Construction
  //////////////////////////////////////////////////////////////////////////////
  SlothNLFormIntegrator(Geometry geometry, const double time_step,
                        const std::vector<mfem::ParGridFunction> u_old,
                        const std::vector<mfem::ParGridFunction> aux_old, const Parameters& params,
                        std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients);
  virtual ~SlothNLFormIntegrator() = default;

  virtual void init() = 0;

  //////////////////////////////////////////////////////////////////////////////
  // Time scheme
  //////////////////////////////////////////////////////////////////////////////
  void set_physical_time_step(const double dt);
  double get_physical_time_step() const;

  void set_multistep_history(std::vector<mfem::ParGridFunction> u_n,
                             std::vector<mfem::ParGridFunction> u_nm1, const double a,
                             const double b);

  /// True if the integrator implements the theta-scheme (see theta_). An integrator which does
  /// not implement it can only be used with theta = 1.
  virtual bool supports_theta() const { return false; }
  void set_theta(const double theta);
  double get_theta() const { return this->theta_; }

  /// Pairs (row, variable) such that the row holds d(variable)/dt, for the explicit schemes
  virtual std::vector<std::pair<int, int>> time_derivative_map() const { return {}; }

  //////////////////////////////////////////////////////////////////////////////
  // Coefficients evaluated at all the integration points of the local mesh, before the assembly
  //////////////////////////////////////////////////////////////////////////////
  /// Assembly for which the coefficients are prepared
  enum class Assembly {
    Residual,  ///< Mult: outputs of the residual
    Jacobian   ///< GetGradient: outputs of the Jacobian
  };

  /// True if values are prepared at the integration points of the local mesh before each assembly:
  /// by default, if coefficients are declared with prepare_on_mesh
  virtual bool uses_quadrature_points() const { return !this->mesh_coefficients_.empty(); }

  virtual void prepare_quadrature_points(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                                         const mfem::BlockVector& x, const Assembly assembly,
                                         const mfem::Array<int>* bdr_marker);

  virtual void clear_quadrature_points();

  //////////////////////////////////////////////////////////////////////////////
  // Coefficient evaluated for given element dofs
  //////////////////////////////////////////////////////////////////////////////
  void eval_coefficient_with_dofs(Coefficient& coef, const int var_blk, const unsigned int outputs,
                                  const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                                  const mfem::IntegrationRule& ir,
                                  const mfem::Array<const mfem::Vector*>& elfun,
                                  const std::vector<mfem::ParGridFunction>& aux_gf,
                                  ::CoefficientAtPoints& out);

 protected:
  //////////////////////////////////////////////////////////////////////////////
  // Problem: unknowns, auxiliary variables, coefficients, parameters
  //////////////////////////////////////////////////////////////////////////////
  std::string integrator_name_ = "";
  Geometry geometry_ = Geometry::Cartesian;
  Parameters params_;

  // Unknowns
  unsigned int nb_blk_;
  std::vector<mfem::ParGridFunction> u_old_;

  // Auxiliary variables
  std::vector<VARS*> auxvariables_;
  unsigned int nb_vaux_;
  std::vector<mfem::ParGridFunction> aux_gf_;
  std::vector<mfem::ParGridFunction> aux_old_gf_;
  std::vector<std::vector<std::string>> aux_infos_;

  // Coefficients of each block
  std::vector<Coefficients> coefficients_;

  void check_coefficient_types(std::list<GlossaryType> expected_type);

  std::optional<Coefficient> get_coefficient(const int blk, GlossaryType type, unsigned int id,
                                             std::optional<int> bdr_id = std::nullopt);

  std::optional<Coefficient> get_coefficient(const int blk, const std::string& custom_name,
                                             unsigned int id,
                                             std::optional<int> bdr_id = std::nullopt);

  bool isAxisymmetric() const noexcept;

  //////////////////////////////////////////////////////////////////////////////
  // Time scheme
  //////////////////////////////////////////////////////////////////////////////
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

  //////////////////////////////////////////////////////////////////////////////
  // Assembly of an element
  //////////////////////////////////////////////////////////////////////////////
  virtual void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el,
                                     mfem::ElementTransformation& Tr,
                                     const mfem::Array<const mfem::Vector*>& elfun,
                                     const mfem::Array<mfem::Vector*>& elvect) = 0;

  virtual void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                   mfem::ElementTransformation& Tr,
                                   const mfem::Array<const mfem::Vector*>& elfun,
                                   const mfem::Array2D<mfem::DenseMatrix*>& elmat) = 0;

  virtual void get_coefficients() = 0;

  /// Gradients at the points (physical gradients of the shape functions, interpolated gradients,
  /// terms in grad(psi)); false for terms of values only (boundary integrators): only R.psi and
  /// dR.psi.du are then used
  bool point_gradients_ = true;

  //////////////////////////////////////////////////////////////////////////////
  // Shape functions of the blocks and contribution of an integration point
  // (see WeakForm.hpp: WeakForm, WeakFormDerivative, and weak_form::PointIntegrator)
  //////////////////////////////////////////////////////////////////////////////
  // Shape functions: the blocks with the same finite element share them
  void prepare_block_shapes(const mfem::Array<const mfem::FiniteElement*>& el, const int dim);

  void calc_block_shapes(const mfem::Array<const mfem::FiniteElement*>& el,
                         mfem::ElementTransformation& Tr, const mfem::IntegrationPoint& ip);

  const mfem::Vector& block_shape(const int b) const;
  const mfem::DenseMatrix& block_dshape(const int b) const;

  // Weight of the point, and its contribution to an element matrix
  double point_weight(mfem::ElementTransformation& Tr, const mfem::IntegrationPoint& ip);

  void add_point_jacobian(const WeakFormDerivative& dR, const double w, const mfem::Vector& shape,
                          const mfem::DenseMatrix& dshape, const mfem::Vector& shape_col,
                          const mfem::DenseMatrix& dshape_col, mfem::DenseMatrix& elmat);

  //////////////////////////////////////////////////////////////////////////////
  // Values {u, u_old} and auxiliary variables at the integration points of an element
  //////////////////////////////////////////////////////////////////////////////
  /// Values returned by values_at_ip()
  struct IpValues {
    std::span<const double> u;    ///< [u_0..u_{n-1}, u_old_0..u_old_{n-1}]
    std::span<const double> aux;  ///< auxiliary variables
  };

  /// Values {u, u_old} and auxiliary variables at the integration points of an element
  struct ElementValues {
    std::span<const double> u_uold;  ///< [u_0..u_{nb-1}, u_old_0..u_old_{nb-1}] at each point
    std::span<const double> aux;     ///< auxiliary variables at each point
    std::size_t nb = 0;              ///< number of blocks
    std::size_t naux = 0;            ///< number of auxiliary variables

    /// [u_0..u_{nb-1}, u_old_0..u_old_{nb-1}] at point q
    std::span<const double> u_uold_at(const std::size_t q) const {
      return u_uold.subspan(q * 2 * nb, 2 * nb);
    }
    /// Auxiliary variables at point q
    std::span<const double> aux_at(const std::size_t q) const {
      return aux.subspan(q * naux, naux);
    }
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

  void auxiliary_fields_at_points(const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                                  const mfem::IntegrationRule& ir,
                                  const std::vector<mfem::ParGridFunction>& aux_gf,
                                  mfem::Vector& values, mfem::Vector* gradients);

  //////////////////////////////////////////////////////////////////////////////
  // Coefficient at all the integration points of an element
  //////////////////////////////////////////////////////////////////////////////
  /// Outputs of eval_coefficient_at_points (combined with |)
  enum CoefficientOutput : unsigned int {
    CoefValue = 1u,             ///< value of the coefficient
    CoefFirstDerivative = 2u,   ///< first derivatives with respect to the blocks
    CoefSecondDerivative = 4u,  ///< second derivatives with respect to the blocks
  };

  /// Values of a coefficient at the integration points of an element (see
  /// Coefficients/CoefficientAtPoints.hpp)
  using CoefficientAtPoints = ::CoefficientAtPoints;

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

  //////////////////////////////////////////////////////////////////////////////
  // Variational free energy or coefficient at all the integration points of an element
  //////////////////////////////////////////////////////////////////////////////
  /// Variational free energy at the integration points of an element (see
  /// Coefficients/VariationalAtPoints.hpp)
  using VariationalAtPoints = ::VariationalAtPoints;

  void variational_at_points(const Coefficient& f, const int nb_variables, const bool isotropic,
                             const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                             const mfem::IntegrationRule& ir,
                             const mfem::Array<const mfem::Vector*>& elfun,
                             const std::vector<mfem::ParGridFunction>& aux_gf, const bool jacobian,
                             VariationalAtPoints& v);

  void variational_coefficient_at_points(const Coefficient& f, const mfem::FiniteElement& fe,
                                         mfem::ElementTransformation& Tr,
                                         const mfem::IntegrationRule& ir,
                                         const mfem::Array<const mfem::Vector*>& elfun,
                                         const std::vector<mfem::ParGridFunction>& aux_gf,
                                         const ValuesAt values_at, const bool derivatives,
                                         VariationalAtPoints& v);

  void variational_inputs(const Coefficient& f, const int nb, const std::string& what,
                          const mfem::FiniteElement& fe, mfem::ElementTransformation& Tr,
                          const mfem::IntegrationRule& ir,
                          const mfem::Array<const mfem::Vector*>& elfun,
                          const std::vector<mfem::ParGridFunction>& aux_gf,
                          const ValuesAt values_at, VariationalAtPoints& v);

  //////////////////////////////////////////////////////////////////////////////
  // Preparation of the coefficients on the local mesh
  //////////////////////////////////////////////////////////////////////////////
  virtual const mfem::IntegrationRule& integration_rule(const mfem::FiniteElement& fe,
                                                        mfem::ElementTransformation& Tr) const;

  void prepare_on_mesh(Coefficient& coef, const int var_blk, const unsigned int residual_outputs,
                       const unsigned int jacobian_outputs,
                       const std::vector<mfem::ParGridFunction>& aux_gf,
                       const ValuesAt values_at = ValuesAt::Unknowns);

  bool values_prepared_on_mesh(const int elem, const mfem::IntegrationRule& ir) const;

  bool read_prepared_coefficient(const Coefficient& coef, const int var_blk,
                                 const unsigned int outputs,
                                 const std::vector<mfem::ParGridFunction>& aux_gf,
                                 const ValuesAt values_at, const int elem,
                                 const mfem::IntegrationRule& ir, CoefficientAtPoints& out) const;

  //////////////////////////////////////////////////////////////////////////////
  // Coefficient at the current integration point
  //////////////////////////////////////////////////////////////////////////////
  // Current integration point (used by file-based coefficients)
  mfem::ElementTransformation* current_tr_ = nullptr;  ///< Transformation of the current element
  mfem::Vector x_ip_;        ///< Physical coordinates of the current integration point
  bool x_ip_valid_ = false;  ///< True if x_ip_ matches the current integration point

  void set_int_point(mfem::ElementTransformation& Tr, const mfem::IntegrationPoint& ip);
  std::span<const double> get_physical_point();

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

  // Integrators of the time derivative: their unknown is k = du/dt, and u at the end of the
  // step is u_old + dt k (u_old: values given to the integrator, dt: time_step_; see
  // TransientOperator::ImplicitSolve). Returns {u_old + dt k, u_old} from {k, u_old}, so that
  // an implicit coefficient is evaluated at the end of the step.
  std::span<const double> values_at_end_of_step(const std::span<const double>& values);

 private:
  //////////////////////////////////////////////////////////////////////////////
  // Auxiliary variables
  //////////////////////////////////////////////////////////////////////////////
  void manage_auxiliary_variables(std::vector<VARS*> auxvars);

  //////////////////////////////////////////////////////////////////////////////
  // Values at the integration points of an element: table of prepare_element_values()
  // and values_at_ip()
  //////////////////////////////////////////////////////////////////////////////
  // Table: rule, element and sizes for which it is valid
  const mfem::IntegrationRule* ipv_ir_ = nullptr;  ///< rule of the cached table (nullptr: none)
  int ipv_element_ = -1;                           ///< element of the cached table
  int ipv_nb_ = 0;                                 ///< number of blocks of the cached table
  std::size_t ipv_naux_ = 0;                       ///< number of auxiliary variables of the table
  /// Auxiliary variables of the table (current or beginning of the step), valid for them only
  const std::vector<mfem::ParGridFunction>* ipv_aux_gf_ = nullptr;

  // Table: values
  std::vector<double> ipv_u_table_;    ///< {u, u_old} at each point (nip x 2 nb)
  std::vector<double> ipv_aux_table_;  ///< auxiliary variables at each point (nip x naux)

  // Values at one point (no table)
  std::vector<double> ipv_u_;    ///< {u, u_old} at one point (no table)
  std::vector<double> ipv_aux_;  ///< auxiliary variables at one point (no table)
  mfem::Vector ipv_shape_;       ///< shape functions at one point

  // Element dofs
  std::vector<mfem::Vector> ipv_uold_dofs_;  ///< element dofs of u_old (one per block)
  std::vector<mfem::Vector> ipv_aux_dofs_;   ///< element dofs of the auxiliary variables
  std::vector<char> ipv_aux_dot_;            ///< aux k evaluated from its element dofs

  // Work data of auxiliary_fields_at_points()
  std::vector<mfem::Vector> afp_dofs_;  ///< see auxiliary_fields_at_points
  mfem::Vector afp_grad_;               ///< see auxiliary_fields_at_points

  //////////////////////////////////////////////////////////////////////////////
  // Coefficient at the integration points of an element: eval_coefficient_at_points()
  //////////////////////////////////////////////////////////////////////////////
  // Values at the integration points of the element
  std::vector<double> cap_u_;    ///< {u, u_old} (nip x 2 nb)
  std::vector<double> cap_aux_;  ///< auxiliary variables (nip x naux)
  /// {u_old + dt k, u_old} (ValuesAt::EndOfStep) or {u, u} (ValuesAt::Current) (nip x 2 nb)
  std::vector<double> cap_u_converted_;
  mfem::DenseMatrix cap_coordinates_;  ///< physical coordinates (dim x nip)

  // Steps of the evaluation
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

  std::span<const double> element_coordinates(mfem::ElementTransformation& Tr,
                                              const mfem::IntegrationRule& ir);

  //////////////////////////////////////////////////////////////////////////////
  // Coefficients on the local mesh: prepare_quadrature_points()
  //////////////////////////////////////////////////////////////////////////////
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

  /// {u, u_old} and auxiliary variables at all the points of the local mesh (layout of
  /// ElementValues), on the host or on the device (mfem::Vector)
  struct MeshValues {
    const std::vector<mfem::ParGridFunction>* aux_gf = nullptr;
    ValuesAt values_at = ValuesAt::Unknowns;
    std::size_t nb = 0;  ///< number of blocks
    bool used = false;   ///< used by a coefficient for the current assembly (prepared)
    mfem::Vector u_uold;
    mfem::Vector aux;
  };

  // Declared coefficients
  std::vector<MeshCoefficient> mesh_coefficients_;
  bool mesh_prepared_ = false;  ///< values prepared for the current assembly
  /// A declared coefficient is evaluated during the assembly with the values at the points of
  /// the element (no evaluation structure): see values_prepared_on_mesh
  bool mesh_needs_element_values_ = false;

  // Values at the integration points, element by element
  std::vector<MeshValues> mesh_values_;
  std::vector<const mfem::IntegrationRule*> mesh_rules_;  ///< rule of each element (nullptr: none)
  std::vector<std::size_t> mesh_offsets_;  ///< first point of each element (size: elements + 1)
  mfem::Vector mesh_coordinates_;          ///< physical coordinates of the points (dim per point)

  // Element dofs
  mfem::Array<int> mesh_vdofs_;           ///< work data of prepare_quadrature_points
  std::vector<mfem::Vector> mesh_elfun_;  ///< element dofs of each block

  // Work data of values_by_interpolation
  mfem::Vector mesh_e_vec_;                ///< dofs element by element (E-vector)
  std::vector<mfem::Vector> mesh_q_u_;     ///< u of each block at the points
  std::vector<mfem::Vector> mesh_q_uold_;  ///< u_old of each block at the points (once)
  const mfem::IntegrationRule* mesh_q_uold_ir_ = nullptr;  ///< rule of mesh_q_uold_
  std::vector<mfem::Vector> mesh_q_aux_;                   ///< auxiliary variables at the points

  // Steps of the preparation
  void values_by_element(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                         const mfem::BlockVector& x, const mfem::Array<int>* bdr_marker,
                         const bool coordinates);

  bool values_by_interpolation(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                               const mfem::BlockVector& x, const bool coordinates);

  void eval_on_mesh(MeshCoefficient& m, const unsigned int outputs, const MeshValues& values);

  //////////////////////////////////////////////////////////////////////////////
  // Shape functions of the blocks and contribution of an integration point
  //////////////////////////////////////////////////////////////////////////////
  // Shape functions of each distinct finite element of the blocks (see prepare_block_shapes:
  // block of reference pt_group_[b]; group 0 in pt_shape_, pt_dshape_)
  mfem::Vector pt_shape_;
  mfem::DenseMatrix pt_dshape_;
  std::vector<int> pt_group_;
  std::vector<mfem::Vector> pt_shapes_;
  std::vector<mfem::DenseMatrix> pt_dshapes_;

  // Work data of add_point_jacobian()
  mfem::Vector pt_row_;       ///< ds[psi_j] for each column dof j
  mfem::DenseMatrix pt_col_;  ///< df[psi_j] for each column dof j (nd_col x dim)

  //////////////////////////////////////////////////////////////////////////////
  // Coefficient at the current integration point
  //////////////////////////////////////////////////////////////////////////////
  std::vector<double> u_end_;  ///< see values_at_end_of_step

  std::pair<std::span<const double>, std::span<const double>> coefficient_inputs(
      const Coefficient& coef, const std::span<const double>& values, const int var_blk) const;
};

#include "Integrators/SlothNLFormIntegrator.tpp"
