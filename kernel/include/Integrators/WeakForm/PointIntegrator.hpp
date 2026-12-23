/**
 * @file PointIntegrator.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Integrator of a physics described by the weak form of its equations at the quadrature
 * points: one element loop for all the equations of its system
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

#include <array>
#include <cstddef>
#include <list>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

#include "Coefficients/Coefficients.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Integrators/VelocityField.hpp"
#include "Integrators/WeakForm/Composition.hpp"
#include "Integrators/WeakForm/Point.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

namespace weak_form {

/**
 * @brief Integrator of the physics Physics (see Composition.hpp): the equations of its system are
 * assembled in one pass over the quadrature points of each element.
 *
 * At each point, the fields of all the equations (unknowns at their instant) are interpolated
 * once; for each equation and each replica, Integrand::residual gives the weak form added to its
 * row, and Integrand::jacobian is called for each column block, the block (row, column) being
 * added if it returns true. The coefficients are declared at init() with prepare_on_mesh.
 */
template <class VARS, PhysicsSystem Physics>
class PointIntegrator : public SlothNLFormIntegrator<VARS> {
 public:
  PointIntegrator(Geometry geometry, const double time_step,
                  const std::vector<mfem::ParGridFunction>& u_old,
                  const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
                  std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients);
  /// Boundary integrator (Physics::on_boundary) of the block on the boundary bdr_id
  PointIntegrator(Geometry geometry, const double time_step,
                  const std::vector<mfem::ParGridFunction>& u_old,
                  const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
                  std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients,
                  const unsigned int block, const unsigned int bdr_id)
    requires(on_boundary<Physics>());

  /// Resolves the composition of the system (fields, coefficients) and declares the
  /// coefficients evaluated at all the quadrature points of the local mesh
  void init() override;
  bool supports_theta() const override;
  /// Pairs (row, variable) such that the row holds d(variable)/dt, for the split systems solved
  /// with an explicit scheme (Physics::time_derivative_map, none by default)
  std::vector<std::pair<int, int>> time_derivative_map() const override;
  /// Coefficients prepared at all the quadrature points of the mesh evaluated at the time of
  /// the theta-scheme, as during the assembly (see Coefficient::at_theta_time)
  void prepare_quadrature_points(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                                 const mfem::BlockVector& x,
                                 const typename SlothNLFormIntegrator<VARS>::Assembly assembly,
                                 const mfem::Array<int>* bdr_marker) override;

  void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el,
                             mfem::ElementTransformation& Tr,
                             const mfem::Array<const mfem::Vector*>& elfun,
                             const mfem::Array<mfem::Vector*>& elvect) override;
  void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                           mfem::ElementTransformation& Tr,
                           const mfem::Array<const mfem::Vector*>& elfun,
                           const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;

 protected:
  /// Coefficients resolved from the composition at init()
  void get_coefficients() override {}

 private:
  using Base = SlothNLFormIntegrator<VARS>;
  static_assert(!on_boundary<Physics>() || !uses_gradients<Physics>(),
                "PointIntegrator: a boundary physics must declare uses_gradients = false");
  using SystemType = decltype(make_system<Physics>(std::declval<const Blocks&>(),
                                                   std::declval<const Parameters&>()));
  using EquationsTuple = decltype(std::declval<SystemType>().equations);
  static constexpr std::size_t kNbEquations = std::tuple_size_v<EquationsTuple>;

  /// Interpolated field: block and instant of its values
  struct Slot {
    int block = 0;
    Instant instant = Instant::Current;
  };

  /// Composition of one Equations<Integrand> resolved at init(), for all its replicas
  /// Coefficient at the previous state on an element (BDF2): value and first derivatives
  struct StateValues {
    int nb = 0;
    std::vector<double> F;   ///< [q]
    std::vector<double> dF;  ///< [q nb + b]
  };

  struct ResolvedEquations {
    Family rows;
    int nb_fields = 0;
    int nb_coefficients = 0;
    int nb_members = 0;              ///< members of all the fields (1 for a field not All)
    std::vector<int> field_offsets;  ///< first member of the field f: [f], nb_fields + 1 values
    std::vector<int> field_slots;    ///< slot of the member k of replica r: [r nb_members + k]
    std::vector<int> field_blocks;   ///< block of the member k of replica r: [r nb_members + k]
    /// SLOTH coefficient c of replica r: [r nb_coefficients + c] (address kept after init())
    std::vector<::Coefficient> coefficients;
    std::vector<int> var_blk;  ///< variable of the coefficient: [r nb_coefficients + c]
    std::vector<typename Base::ValuesAt> values_at;  ///< values of the coefficient c: [c]
    std::vector<unsigned int> residual_outputs;      ///< outputs of the coefficient c: [c]
    std::vector<unsigned int> jacobian_outputs;      ///< outputs of the coefficient c: [c]
    std::vector<bool> theta_time;                    ///< time of the theta-scheme: [c]
    std::vector<bool> previous_auxiliaries;  ///< auxiliary fields at the beginning of the step: [c]
    std::vector<bool> previous_state;        ///< at the previous state (at_previous_state): [c]
    /// BDF2: coefficient at the previous state on each element, [r nc + c][element] (empty for
    /// the other coefficients and with implicit Euler)
    std::vector<std::vector<StateValues>> previous_state_values;
    std::vector<CoefficientAtPoints> at_points;  ///< values on the element: [r nc + c]
    std::vector<CoefficientView> views;          ///< views on at_points: [r nc + c]
    /// Variational coefficients (or_variational) on the element: [r nc + c]
    std::vector<VariationalAtPoints> variational;
    // Lumped mass term (Equations::lumped): factors m_a of replica r on the element, [r]
    bool lumped = false;
    mutable std::vector<mfem::Vector> lumped_mass;
    std::vector<PointData> point_data;  ///< data of the points of replica r: [r]
    // Variational free energy of the equations (Equations::energy), evaluated once per element
    std::optional<::Coefficient> energy;
    Family energy_variables;
    bool energy_isotropic = false;  ///< isotropic and not explicit: kappa, dg, d2g
    VariationalAtPoints energy_at_points;
    EnergyView energy_view;
    // Advection velocity of the equations (Equations::velocity): one VelocityField per replica,
    // inactive if the replica is not advected (address of its coefficients kept after init())
    std::vector<VelocityField> velocity;
    std::vector<std::vector<double>> velocity_values;  ///< replica r: [r][q dim + d]
    /// Index of each member of the Aux of the integrand (Equations::aux): [aux_offsets[a] + m]
    std::vector<int> aux_indices;
    std::vector<int> aux_offsets;  ///< first member of the Aux a: [a], nb_aux + 1 values
  };

  /// BDF2: work data of previous_state_at_points
  std::vector<mfem::Vector> state_dofs_;  ///< element dofs of a state of each block
  mfem::Array<const mfem::Vector*> state_ptr_;
  mfem::Array<int> state_vdofs_;
  CoefficientAtPoints state_at_points_;
  /// Element dofs of each block of the state (state_dofs_, state_ptr_)
  void state_dofs(const std::vector<mfem::ParGridFunction>& state, const int elem);
  /// BDF2: coefficients at the previous state on the element, at its first assembly in the step
  void previous_state_at_points(const mfem::Array<const mfem::FiniteElement*>& el,
                                mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir);

  /// Block (row, column) of the Jacobian which may receive a contribution, whatever the values:
  /// [row nb + column] (see structural_coupling)
  std::vector<char> coupled_;
  void structural_coupling();

  std::optional<SystemType> system_;
  int boundary_block_ = -1;    ///< block of a boundary integrator
  std::optional<int> bdr_id_;  ///< boundary of a boundary integrator: its coefficients
  std::array<ResolvedEquations, kNbEquations> resolved_;

  std::vector<Slot> slots_;                    ///< fields interpolated at the points
  std::vector<mfem::Vector> slot_dofs_;        ///< element dofs of the mixed or old slots
  std::vector<const mfem::Vector*> slot_ptr_;  ///< element dofs of each slot
  mfem::Vector uold_dofs_;                     ///< work vector: element dofs of u_old
  mfem::Vector values_;                        ///< values of the slots at the point
  mfem::Vector gradients_;                     ///< physical gradients of the slots at the point
  /// A coefficient is evaluated with the values of the fields at the points of the element
  bool needs_element_values_ = false;
  bool jacobian_needs_element_values_ = false;  ///< same, for the assembly of the Jacobian
  std::vector<double> saved_times_;  ///< times of the coefficients shifted by set_theta_time
  int velocity_dim_ = 0;             ///< number of components of the velocities
  CoefficientAtPoints velocity_coefficient_;  ///< work: velocity component or prefactor
  mfem::Vector grad_aux_;                     ///< work: gradient of the auxiliary field
  std::vector<double> normals_;               ///< unit normals of a boundary element: [q dim + d]
  mfem::Array<int> bdr_vdofs_;                ///< work: dofs of u_old on a boundary element
  bool needs_aux_ = false;       ///< an equation reads auxiliary variables (Equations::aux)
  /// An equation with a Jacobian (has_jacobian) reads auxiliary variables
  bool jacobian_needs_aux_ = false;
  mfem::Vector aux_values_;      ///< auxiliary variables at the points: [q naux + k]
  mfem::Vector aux_old_values_;  ///< at the beginning of the step: [q naux + k]
  mfem::Vector aux_gradients_;   ///< gradients (uses_gradients): [(q naux + k) dim + d]
  /// Types of the coefficients required in the data of each block (not optional)
  std::list<GlossaryType> expected_types_;

  template <class Integrand>
  void resolve(const Equations<Integrand>& equations, ResolvedEquations& resolved);
  int slot_of(const int block, const Instant instant);
  void expect_type(const GlossaryType type);
  typename Base::ValuesAt coefficient_values_at(const CoefficientValues values) const;
  /// Auxiliary fields given to the coefficient c of the equations (with_previous_auxiliaries)
  const std::vector<mfem::ParGridFunction>& coefficient_aux(const ResolvedEquations& resolved,
                                                            const std::size_t c) const {
    return resolved.previous_auxiliaries[c] ? this->aux_old_gf_ : this->aux_gf_;
  }
  void resolve_velocity(const VelocityDecl& decl, ResolvedEquations& resolved);
  template <class F>
  void for_each_velocity_coefficient(VelocityField& velocity, F&& f);
  void velocity_at_points(const mfem::Array<const mfem::FiniteElement*>& el,
                          mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
                          const mfem::Array<const mfem::Vector*>& elfun);

  /// Integration rule of the element, shared by all the blocks: the one of the highest order
  const mfem::IntegrationRule& shared_integration_rule(
      const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr) const;
  void prepare_element(const mfem::Array<const mfem::FiniteElement*>& el,
                       mfem::ElementTransformation& Tr,
                       const mfem::Array<const mfem::Vector*>& elfun,
                       const mfem::IntegrationRule& ir, const bool jacobian);
  template <class Integrand>
  void add_lumped_mass(const Point<Integrand>& p, const ResolvedEquations& resolved, const int r,
                       const double w);
  void start_lumped_masses(const mfem::Array<const mfem::FiniteElement*>& el);
  void variational_coefficient_view(ResolvedEquations& resolved, const std::size_t i,
                                    const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::IntegrationRule& ir,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const unsigned int outputs);
  const mfem::Vector& slot_dofs(const int s, mfem::ElementTransformation& Tr,
                                const mfem::Array<const mfem::Vector*>& elfun);
  void interpolate_slots(const int dim);
  void set_theta_time();
  void restore_time();

  /// Calls f(equations, resolved) for each Equations of the system
  template <class F>
  void for_each_equations(F&& f);
  template <class F, std::size_t... I>
  void for_each_equations(F&& f, std::index_sequence<I...>);
};

/// Coefficient of type type and identifier id of the block, nullptr if not given
inline const ::Coefficient* find_coefficient(const std::vector<Coefficients>& coefficients,
                                             const int block, const GlossaryType type,
                                             const unsigned int id = 0);

/**
 * @brief Integrator of the first variant of a physics whose applies(coefficients) is true, else
 * of the last variant (default, without applies). Chosen once, at the construction.
 */
template <class VARS, PhysicsSystem First, PhysicsSystem... Others>
SlothNLFormIntegrator<VARS>* make_integrator(Geometry geometry, const double time_step,
                                             const std::vector<mfem::ParGridFunction>& u_old,
                                             const std::vector<mfem::ParGridFunction>& aux_old,
                                             const Parameters& params, std::vector<VARS*> auxvars,
                                             const std::vector<Coefficients>& coefficients);

}  // namespace weak_form

#include "Integrators/WeakForm/PointIntegrator.tpp"
