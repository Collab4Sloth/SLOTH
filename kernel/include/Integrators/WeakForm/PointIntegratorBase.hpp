/**
 * @file PointIntegratorBase.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Part of the integrator of a physics (PointIntegrator) which does not depend on the
 * physics: data of the equations, coefficients and data at the points of an element
 * @version 0.1
 * @date 2026-12-23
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

#include <cstddef>
#include <list>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "Coefficients/Coefficients.hpp"
#include "Integrators/SlothNLFormIntegrator.hpp"
#include "Integrators/WeakForm/Composition.hpp"
#include "Integrators/WeakForm/MeshResidual.hpp"
#include "Integrators/WeakForm/Point.hpp"
#include "Integrators/WeakForm/ResidualKernel.hpp"
#include "Integrators/WeakForm/VelocityField.hpp"
#include "Integrators/WeakForm/WeakForm.hpp"
#include "Parameters/Parameters.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

namespace weak_form {

/**
 * @brief Part of PointIntegrator<VARS, Physics> which does not depend on the physics, compiled
 * once for all the physics: the data of the equations of the system, set up at init() (fields,
 * coefficients, auxiliary variables, velocity, energy) and the data of the points of an element,
 * read by the integrands through Point. PointIntegrator adds the system of the physics and the
 * loops which call its integrands.
 *
 * @remark Use of MFEM. The same code is to be used on CPU and on GPU, for all the cases of SLOTH
 * (1D to 3D, domain and boundary, triangles to hexahedra), without slowing down the CPU. SLOTH
 * therefore uses the parts of MFEM which fit this purpose (meshes, spaces, memory, block forms,
 * QuadratureInterpolator, small kernels of mfem::kernels) and writes the others itself. The reason
 * is given with each class or function: ReferenceShapes (instead of GetDofToQuad), ElementGeometry
 * (instead of ElementTransformation and GeometricFactors), add_point_residual and
 * add_point_jacobian (instead of the products of Vector and DenseMatrix).
 */
template <class VARS>
class PointIntegratorBase : public SlothNLFormIntegrator<VARS> {
 protected:
  using Base = SlothNLFormIntegrator<VARS>;

 public:
  void prepare_quadrature_points(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                                 const mfem::BlockVector& x,
                                 const typename SlothNLFormIntegrator<VARS>::Assembly assembly,
                                 const mfem::Array<int>* bdr_marker) override;

  /// Also true without coefficient to prepare, if the residual is computed on the mesh
  bool uses_quadrature_points() const override {
    return Base::uses_quadrature_points() || this->residual_on_mesh_;
  }

  void clear_quadrature_points() override;

  /// True between the preparation of a residual and clear_quadrature_points if the residual of all
  /// the elements is computed: AssembleElementVector copies it
  bool residual_available_on_mesh() const { return this->mesh_residual_.available(); }

 protected:
  //////////////////////////////////////////////////////////////////////////////
  // Construction
  //////////////////////////////////////////////////////////////////////////////
  /**
   * @param name Name of the physics (messages, theta)
   * @param nb_equations Number of Equations of its system
   * @param with_gradients Gradients of the fields and of the test functions (uses_gradients)
   * @param on_boundary Boundary integrator
   */
  PointIntegratorBase(Geometry geometry, const double time_step,
                      const std::vector<mfem::ParGridFunction>& u_old,
                      const std::vector<mfem::ParGridFunction>& aux_old, const Parameters& params,
                      std::vector<VARS*> auxvars, const std::vector<Coefficients>& coefficients,
                      const std::string& name, const std::size_t nb_equations,
                      const bool with_gradients, const bool on_boundary);

  /// Coefficients found from the composition at init()
  void get_coefficients() override {}

  //////////////////////////////////////////////////////////////////////////////
  // Types
  //////////////////////////////////////////////////////////////////////////////
  /// Interpolated field: block and instant of its values. Interpolated once per point, even if
  /// several equations read it (see slot_of)
  struct Slot {
    int block = 0;
    Instant instant = Instant::Current;
  };

  /// Coefficient at the previous state on an element (BDF2): value and first derivatives
  struct StateValues {
    int nb = 0;
    std::vector<double> F;   ///< [q]
    std::vector<double> dF;  ///< [q nb + b]
  };

  /// Data of one Equations<Integrand> read by residual_on_mesh, on the host or on the device
  struct EquationsOnMesh {
    mfem::Array<int> rows;               ///< block of the row of the replica r: [r]
    mfem::Array<int> field_offsets;      ///< same values as in EquationsData
    mfem::Array<int> field_slots;        ///< same values as in EquationsData
    mfem::Array<int> field_blocks;       ///< same values as in EquationsData
    mfem::Array<CoefficientView> views;  ///< values at the points of the mesh: [r nc + c]
    /// Constant coefficients: value, then derivatives with respect to the nb blocks (zero):
    /// [(r nc + c) (1 + nb)]
    mfem::Vector constants;
  };

  /// Data of one Equations<Integrand>, set up at init(), for all its replicas
  struct EquationsData {
    Family rows;

    // Fields
    int nb_fields = 0;
    int nb_members = 0;              ///< members of all the fields (1 for a field not All)
    std::vector<int> field_offsets;  ///< first member of the field f: [f], nb_fields + 1 values
    std::vector<int> field_slots;    ///< slot of the member k of replica r: [r nb_members + k]
    std::vector<int> field_blocks;   ///< block of the member k of replica r: [r nb_members + k]

    // Coefficients
    int nb_coefficients = 0;
    /// SLOTH coefficient c of replica r: [r nb_coefficients + c] (address kept after init())
    std::vector<::Coefficient> coefficients;
    std::vector<int> var_blk;  ///< variable of the coefficient: [r nb_coefficients + c]
    std::vector<typename Base::ValuesAt> values_at;  ///< values of the coefficient c: [c]
    std::vector<unsigned int> residual_outputs;      ///< outputs of the coefficient c: [c]
    std::vector<unsigned int> jacobian_outputs;      ///< outputs of the coefficient c: [c]
    std::vector<bool> theta_time;                    ///< time of the theta-scheme: [c]
    std::vector<bool> previous_auxiliaries;  ///< auxiliary variables of the previous step: [c]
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

    EquationsOnMesh eq_on_mesh;  ///< residual on the mesh, set up at init() if it is used
  };

  //////////////////////////////////////////////////////////////////////////////
  // Integrator
  //////////////////////////////////////////////////////////////////////////////
  const bool on_boundary_;  ///< boundary integrator (Physics::on_boundary)
  /// Gradients of the fields and of the test functions (Physics::uses_gradients); otherwise only
  /// R.psi and dR.psi.du are used
  const bool point_gradients_;
  int boundary_block_ = -1;    ///< block of a boundary integrator
  std::optional<int> bdr_id_;  ///< boundary of a boundary integrator: its coefficients

  //////////////////////////////////////////////////////////////////////////////
  // Equations of the system: set up once, at init()
  //////////////////////////////////////////////////////////////////////////////
  std::vector<EquationsData> equations_data_;  ///< one per Equations of the system

  void setup_equations(const EquationsDecl& equations, EquationsData& data);
  void init_coefficients();

  //////////////////////////////////////////////////////////////////////////////
  // Residual of all the elements, computed before the assembly (see residual_on_mesh)
  //////////////////////////////////////////////////////////////////////////////
  /// The equations and their coefficients can be computed on the mesh: chosen at init()
  bool residual_on_mesh_ = false;
  MeshResidual mesh_residual_;  ///< arrays of the mesh and residual of each element

  bool prepare_residual_on_mesh(const mfem::Array<mfem::FiniteElementSpace*>& fes,
                                const mfem::BlockVector& x);
  ResidualKernelData residual_kernel_data(const ResidualKernelData& mesh,
                                          const EquationsData& data) const;

  //////////////////////////////////////////////////////////////////////////////
  // Assembly of an element, called by PointIntegrator
  //////////////////////////////////////////////////////////////////////////////
  // Data of the element
  const mfem::IntegrationRule& shared_integration_rule(
      const mfem::Array<const mfem::FiniteElement*>& el, mfem::ElementTransformation& Tr) const;

  void prepare_element(const mfem::Array<const mfem::FiniteElement*>& el,
                       mfem::ElementTransformation& Tr,
                       const mfem::Array<const mfem::Vector*>& elfun,
                       const mfem::IntegrationRule& ir, const bool jacobian);

  // Shape functions and fields at the current point
  void prepare_block_shapes(const mfem::Array<const mfem::FiniteElement*>& el,
                            const mfem::IntegrationRule& ir, const int dim);

  void calc_block_shapes(const int q);

  const mfem::Vector& block_shape(const int b) const;
  const mfem::DenseMatrix& block_dshape(const int b) const;

  void interpolate_fields(const int dim);

  // Contributions to the element vectors and matrices
  void start_lumped_masses(const mfem::Array<const mfem::FiniteElement*>& el);
  void add_lumped_residual(const mfem::Array<mfem::Vector*>& elvect) const;

  void complete_element_matrices(const mfem::Array<const mfem::FiniteElement*>& el,
                                 const mfem::Array2D<mfem::DenseMatrix*>& elmats) const;

 private:
  //////////////////////////////////////////////////////////////////////////////
  // Residual of all the elements
  //////////////////////////////////////////////////////////////////////////////
  // Rule and mesh for which mesh_residual_ is set up
  const mfem::IntegrationRule* mesh_residual_ir_ = nullptr;
  long mesh_residual_sequence_ = -1;  // NOLINT [type of FiniteElementSpace::GetSequence]

  bool supports_residual_on_mesh() const;
  void setup_residual_on_mesh();
  bool set_coefficients_on_mesh(EquationsData& data, const mfem::IntegrationRule& ir, const int ne);

  //////////////////////////////////////////////////////////////////////////////
  // Steps of setup_equations() and init_coefficients()
  //////////////////////////////////////////////////////////////////////////////
  /// Types of the coefficients required in the data of each block (not optional)
  std::list<GlossaryType> expected_types_;

  void setup_fields(const EquationsDecl& equations, EquationsData& data);
  void setup_lumped(const EquationsDecl& equations, EquationsData& data);
  void setup_coefficients(const EquationsDecl& equations, EquationsData& data);
  void setup_velocity(const VelocityDecl& decl, EquationsData& data);
  void setup_auxiliaries(const EquationsDecl& equations, EquationsData& data);
  void setup_energy(const EnergyDecl& decl, EquationsData& data);

  void setup_coefficient_use(const Coefficient& decl, const bool has_jacobian, EquationsData& data);
  ::Coefficient sloth_coefficient(const Coefficient& decl, const int r, const int row);
  typename Base::ValuesAt coefficient_values_at(const CoefficientValues values) const;
  void expect_type(const GlossaryType type);
  int slot_of(const int block, const Instant instant);

  /// Block (row, column) of the Jacobian which may receive a contribution, whatever the values:
  /// [row nb + column] (see structural_coupling)
  std::vector<char> coupled_;
  void structural_coupling();

  //////////////////////////////////////////////////////////////////////////////
  // Steps of prepare_element()
  //////////////////////////////////////////////////////////////////////////////
  void prepare_coefficients(const mfem::Array<const mfem::FiniteElement*>& el,
                            mfem::ElementTransformation& Tr,
                            const mfem::Array<const mfem::Vector*>& elfun,
                            const mfem::IntegrationRule& ir, const bool jacobian);

  void prepare_auxiliaries(const mfem::Array<const mfem::FiniteElement*>& el,
                           mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
                           const bool jacobian);

  void prepare_energies(const mfem::Array<const mfem::FiniteElement*>& el,
                        mfem::ElementTransformation& Tr,
                        const mfem::Array<const mfem::Vector*>& elfun,
                        const mfem::IntegrationRule& ir, const bool jacobian);

  void prepare_fields(mfem::ElementTransformation& Tr,
                      const mfem::Array<const mfem::Vector*>& elfun);

  void prepare_point_data(const int dim, const bool jacobian);

  //////////////////////////////////////////////////////////////////////////////
  // Coefficients on the element
  //////////////////////////////////////////////////////////////////////////////
  /// A coefficient is evaluated with the values of the fields at the points of the element
  bool needs_element_values_ = false;
  bool jacobian_needs_element_values_ = false;  ///< same, for the assembly of the Jacobian

  /// Auxiliary variables given to the coefficient c of the equations (with_previous_auxiliaries)
  const std::vector<mfem::ParGridFunction>& coefficient_aux(const EquationsData& data,
                                                            const std::size_t c) const {
    return data.previous_auxiliaries[c] ? this->aux_old_gf_ : this->aux_gf_;
  }

  void variational_coefficient_view(EquationsData& data, const std::size_t i,
                                    const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::IntegrationRule& ir,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const unsigned int outputs);

  // Time of the theta-scheme
  /// Coefficients shifted by set_theta_time (one for each function) and their time before
  std::vector<std::pair<::Coefficient*, double>> shifted_times_;
  void set_theta_time();
  void restore_time();

  // BDF2: previous state
  std::vector<mfem::Vector> state_dofs_;  ///< element dofs of a state of each block
  mfem::Array<const mfem::Vector*> state_ptr_;
  mfem::Array<int> state_vdofs_;
  CoefficientAtPoints state_at_points_;

  void state_dofs(const std::vector<mfem::ParGridFunction>& state, const int elem);

  void prepare_previous_state(const mfem::Array<const mfem::FiniteElement*>& el,
                              mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir);

  //////////////////////////////////////////////////////////////////////////////
  // Fields: one slot per block and instant
  //////////////////////////////////////////////////////////////////////////////
  std::vector<Slot> slots_;                    ///< fields interpolated at the points
  std::vector<mfem::Vector> slot_dofs_;        ///< element dofs of the mixed or old slots
  std::vector<const mfem::Vector*> slot_ptr_;  ///< element dofs of each slot

  mfem::Vector values_;     ///< values of the slots at the point
  mfem::Vector gradients_;  ///< physical gradients of the slots at the point

  mfem::Vector uold_dofs_;      ///< work vector: element dofs of u_old
  mfem::Array<int> bdr_vdofs_;  ///< work: dofs of u_old on a boundary element

  const mfem::Vector& slot_dofs(const int s, mfem::ElementTransformation& Tr,
                                const mfem::Array<const mfem::Vector*>& elfun);

  //////////////////////////////////////////////////////////////////////////////
  // Auxiliary variables
  //////////////////////////////////////////////////////////////////////////////
  bool needs_aux_ = false;  ///< an equation reads auxiliary variables (Equations::aux)
  /// An equation with a Jacobian (has_jacobian) reads auxiliary variables
  bool jacobian_needs_aux_ = false;

  mfem::Vector aux_values_;      ///< auxiliary variables at the points: [q naux + k]
  mfem::Vector aux_old_values_;  ///< at the beginning of the step: [q naux + k]
  mfem::Vector aux_gradients_;   ///< gradients (uses_gradients): [(q naux + k) dim + d]

  //////////////////////////////////////////////////////////////////////////////
  // Advection velocity
  //////////////////////////////////////////////////////////////////////////////
  int velocity_dim_ = 0;                      ///< number of components of the velocities
  CoefficientAtPoints velocity_coefficient_;  ///< work: velocity component or prefactor
  mfem::Vector grad_aux_;                     ///< work: gradient of the auxiliary variable
  std::vector<double> normals_;               ///< unit normals of a boundary element: [q dim + d]

  template <class F>
  void for_each_velocity_coefficient(VelocityField& velocity, F&& f);

  void prepare_velocity(const mfem::Array<const mfem::FiniteElement*>& el,
                        mfem::ElementTransformation& Tr, const mfem::IntegrationRule& ir,
                        const mfem::Array<const mfem::Vector*>& elfun);

  //////////////////////////////////////////////////////////////////////////////
  // Shape functions of the blocks
  //////////////////////////////////////////////////////////////////////////////
  // Shape functions of each distinct finite element of the blocks: block of reference pt_group_[b],
  // group 0 in pt_shape_ and pt_dshape_
  std::vector<int> pt_group_;
  std::vector<const ReferenceShapes*> pt_reference_;  ///< on the reference element: [b]
  mfem::Vector pt_shape_;
  mfem::DenseMatrix pt_dshape_;
  std::vector<mfem::Vector> pt_shapes_;
  std::vector<mfem::DenseMatrix> pt_dshapes_;
};

const ::Coefficient* find_coefficient(const std::vector<Coefficients>& coefficients,
                                      const int block, const GlossaryType type,
                                      const unsigned int id = 0);

}  // namespace weak_form

#include "Integrators/WeakForm/PointIntegratorBaseElement.tpp"
#include "Integrators/WeakForm/PointIntegratorBaseMesh.tpp"
#include "Integrators/WeakForm/PointIntegratorBaseSetup.tpp"
