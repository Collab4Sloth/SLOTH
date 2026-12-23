/**
 * @file Composition.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Composition of the systems of a physics: blocks, families, fields, coefficients and
 * equations given to PointIntegrator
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

#include <algorithm>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "Glossary/Glossary.hpp"
#include "Options/ProblemsOptions.hpp"
#include "Parameters/Parameters.hpp"
#include "Utils/UtilsForData.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

namespace weak_form {

//////////////////////////////////////////////////////////////////////////////
// Blocks and families
//////////////////////////////////////////////////////////////////////////////

/// Contiguous blocks [begin, end) of an integrator; one block is a family of size 1
struct Family {
  int begin = 0;
  int end = 0;

  /// Number of blocks of the family
  int size() const { return end - begin; }
  /// Block of the member r of the family
  int block(const int r) const { return begin + r; }
};

/// Blocks known at the construction of an integrator, split into families by Physics::system()
class Blocks {
 public:
  /**
   * @param nb Number of blocks of the integrator
   * @param boundary_block Block of a boundary integrator (Physics::on_boundary), -1 otherwise
   * @param dim Dimension of the mesh
   * @param geometry Geometry of the problem
   */
  explicit Blocks(const int nb, const int boundary_block = -1, const int dim = 0,
                  const Geometry geometry = Geometry::Cartesian)
      : nb_(nb), boundary_block_(boundary_block), dim_(dim), geometry_(geometry) {}

  /// Number of blocks of the integrator
  int nb() const { return nb_; }
  /// Dimension of the mesh
  int dim() const { return dim_; }
  /// Geometry of the problem
  Geometry geometry() const { return geometry_; }
  /// Blocks [begin, end)
  Family range(const int begin, const int end) const {
    MFEM_VERIFY(0 <= begin && begin <= end && end <= nb_,
                "Blocks::range: [begin, end) must be included in the blocks of the integrator");
    return Family{begin, end};
  }
  /// All the blocks
  Family all() const { return Family{0, nb_}; }
  /// Block of a boundary integrator, given at its construction
  Family boundary() const {
    MFEM_VERIFY(0 <= boundary_block_ && boundary_block_ < nb_,
                "Blocks::boundary: block of the boundary integrator not given");
    return Family{boundary_block_, boundary_block_ + 1};
  }

 private:
  int nb_;
  int boundary_block_;
  int dim_;
  Geometry geometry_;
};

//////////////////////////////////////////////////////////////////////////////
// Fields interpolated at the points
//////////////////////////////////////////////////////////////////////////////

/// Values of a field at the points
enum class Instant {
  Current,  ///< current iterate u
  Theta,    ///< theta u + (1 - theta) u_old (theta-scheme), mixed once per element
  Old       ///< values at the beginning of the step u_old
};

/// Field of an integrand: a family of blocks and the instant of its values. Replica r of the
/// equations sees the member r of the family, or all its members (All).
struct FieldDecl {
  Family family;
  Instant instant = Instant::Current;
  bool all = false;  ///< every replica sees all the members (Point::value(f, m), Column::member)
};

/// Values of the current iterate u
inline FieldDecl Current(const Family f) { return FieldDecl{f, Instant::Current}; }
/// theta u + (1 - theta) u_old; the coefficients are not affected
inline FieldDecl Theta(const Family f) { return FieldDecl{f, Instant::Theta}; }
/// Values at the beginning of the step u_old
inline FieldDecl Old(const Family f) { return FieldDecl{f, Instant::Old}; }
/// All the members of the family f for every replica, at the instant
inline FieldDecl All(const Family f, const Instant instant = Instant::Current) {
  return FieldDecl{f, instant, true};
}

//////////////////////////////////////////////////////////////////////////////
// Coefficients
//////////////////////////////////////////////////////////////////////////////

/// Values of the variables given to a coefficient (translated into ValuesAt)
enum class CoefficientValues {
  Unknowns,   ///< {u, u_old}
  EndOfStep,  ///< {u_old + dt k, u_old}: integrators of the time derivative
  Current     ///< {u, u}: energies, explicit and semi-implicit coefficients
};

/// Use of a coefficient in its integrand: outputs prepared for the residual and for the Jacobian
enum class CoefficientUse {
  Factor,       ///< factor of the integrand: value (residual), value and first derivatives
                ///< (Jacobian)
  Energy,       ///< energy derived by the integrand: first derivatives (residual), first and second
                ///< derivatives (Jacobian)
  ValueOnly,    ///< value only, not derived (residual and Jacobian)
  ResidualOnly  ///< value in the residual, not evaluated for the Jacobian
};

/**
 * @brief Coefficient of an equation, looked up in the coefficients of its row block. Replica r of
 * the equations uses the coefficient of its row block; a coefficient of one variable is evaluated
 * on the member r of the family given by of_variable.
 */
class Coefficient {
 public:
  explicit Coefficient(const GlossaryType type, const unsigned int id = 0) : type_(type), id_(id) {}

  /// Coefficient of one variable (var_blk): the member r of the family f for the replica r
  Coefficient of_variable(const Family f) const {
    Coefficient c = *this;
    c.variable_ = f;
    return c;
  }
  /// Evaluated at {u_old + dt k, u_old} (integrators of the time derivative)
  Coefficient at_end_of_step() const {
    Coefficient c = *this;
    c.values_ = CoefficientValues::EndOfStep;
    return c;
  }
  /// Evaluated at {u, u}
  Coefficient at_current_values() const {
    Coefficient c = *this;
    c.values_ = CoefficientValues::Current;
    return c;
  }
  /// Energy derived by the integrand (Point::prime, Point::second)
  Coefficient as_energy() const {
    Coefficient c = *this;
    c.use_ = CoefficientUse::Energy;
    return c;
  }
  /// Value only, not derived in the Jacobian
  Coefficient value_only() const {
    Coefficient c = *this;
    c.use_ = CoefficientUse::ValueOnly;
    return c;
  }
  /// Value in the residual only: not evaluated for the Jacobian, which must not read it
  Coefficient residual_only() const {
    Coefficient c = *this;
    c.use_ = CoefficientUse::ResidualOnly;
    return c;
  }
  /// Looked up in the coefficients of the member r of the family f for the replica r, instead of
  /// the row block; a family of size 1 is shared by all the replicas
  Coefficient from_block(const Family f) const {
    Coefficient c = *this;
    c.block_ = f;
    return c;
  }
  /// Evaluated at the time t - (1 - theta) dt of the theta-scheme, t being the time of the step
  Coefficient at_theta_time() const {
    Coefficient c = *this;
    c.theta_time_ = true;
    return c;
  }
  /// Evaluated with the auxiliary variables at the beginning of the step instead of the current
  /// ones (e.g. the change of a quantity due to the auxiliary variables over the step)
  Coefficient with_previous_auxiliaries() const {
    Coefficient c = *this;
    c.previous_auxiliaries_ = true;
    return c;
  }
  /// Evaluated at the state of the beginning of the step: u_old with implicit Euler, a F(u^n) -
  /// b F(u^{n-1}) with BDF2 (history of the step, see SlothNLFormIntegrator::multistep_history_).
  /// Read by the residual only: no derivative in the Jacobian
  Coefficient at_previous_state() const {
    Coefficient c = *this;
    c.previous_state_ = true;
    return c;
  }
  /// Optional coefficient: the constant value if it is not given
  Coefficient or_constant(const double value) const {
    Coefficient c = *this;
    c.constant_ = value;
    return c;
  }
  /// May be a variational coefficient F(u, grad u) of the first blocks: value and first
  /// derivatives with respect to u and grad u (Point::coef, Point::du, Point::dgrad)
  Coefficient or_variational() const {
    Coefficient c = *this;
    c.variational_ = true;
    return c;
  }

  GlossaryType type() const { return type_; }
  unsigned int id() const { return id_; }
  const std::optional<Family>& variable() const { return variable_; }
  /// Block of its data (from_block), the row block if not given
  const std::optional<Family>& block() const { return block_; }
  CoefficientValues values() const { return values_; }
  CoefficientUse use() const { return use_; }
  bool theta_time() const { return theta_time_; }
  /// Auxiliary variables at the beginning of the step (with_previous_auxiliaries)
  bool previous_auxiliaries() const { return previous_auxiliaries_; }
  /// At the state of the beginning of the step (at_previous_state)
  bool previous_state() const { return previous_state_; }
  /// Value if the coefficient is not given (or_constant, Constant)
  const std::optional<double>& constant() const { return constant_; }
  /// Looked up in the coefficients of the row block (not a Constant)
  bool looked_up() const { return looked_up_; }
  /// Name of a custom quantity (Custom), empty for a quantity of the glossary
  const std::string& custom_name() const { return custom_name_; }
  /// A variational coefficient is accepted (or_variational)
  bool accepts_variational() const { return variational_; }

 private:
  GlossaryType type_;
  unsigned int id_;
  std::optional<Family> variable_;
  std::optional<Family> block_;
  CoefficientValues values_ = CoefficientValues::Unknowns;
  CoefficientUse use_ = CoefficientUse::Factor;
  bool theta_time_ = false;
  bool previous_auxiliaries_ = false;
  bool previous_state_ = false;
  std::optional<double> constant_;
  bool looked_up_ = true;
  bool variational_ = false;
  std::string custom_name_;

  friend Coefficient Constant(double value);
  friend Coefficient Custom(const std::string& name, unsigned int id);
};

/// Coefficient of a custom quantity (CustomQuantity), looked up by its name in the coefficients
/// of the row block
inline Coefficient Custom(const std::string& name, const unsigned int id = 0) {
  Coefficient c(GlossaryType::Custom, id);
  c.custom_name_ = name;
  return c;
}

/// Constant coefficient of the integrand, not looked up in the coefficients of the integrator
inline Coefficient Constant(const double value) {
  Coefficient c(GlossaryType::System);
  c.constant_ = value;
  c.looked_up_ = false;
  return c;
}

/**
 * @brief Variational free energy f(u, grad u) of the variables of a family (the first blocks of
 * the integrator), looked up in the coefficients of the first block of the family and evaluated
 * at the points by SlothNLFormIntegrator::variational_at_points (see Point::add_energy_residual).
 */
struct EnergyDecl {
  GlossaryType type;
  Family variables;
  unsigned int id = 0;
};

/// Variational free energy of the variables of the family f
inline EnergyDecl Variational(const GlossaryType type, const Family f) {
  return EnergyDecl{type, f, 0};
}

//////////////////////////////////////////////////////////////////////////////
// Advection velocity
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Imposed advection velocity of the equations (see VelocityField), value only: Velocity
 * components, or VelocityPrefactor and the parameter "velocity_gradient", looked up in the
 * coefficients of the row block of each replica, or of the member r of the family given by of().
 * Domain coefficients, also for a boundary integrator. A replica without velocity is not
 * advected (Point::advected); at least one replica of the equations must be.
 */
class VelocityDecl {
 public:
  /// Velocity of the member r of the family f for the replica r
  VelocityDecl of(const Family f) const {
    VelocityDecl v = *this;
    v.block_ = f;
    return v;
  }
  /// Block of the velocity coefficients, the row block if not given
  const std::optional<Family>& block() const { return block_; }

 private:
  std::optional<Family> block_;
};

/// Advection velocity of the row block of each replica
inline VelocityDecl Velocity() { return VelocityDecl{}; }

//////////////////////////////////////////////////////////////////////////////
// Auxiliary variables
//////////////////////////////////////////////////////////////////////////////

/**
 * @brief Auxiliary variable of an integrand (enum Aux of the integrand), designated by its entry
 * of the glossary: values at the points, current and at the beginning of the step (Point::aux,
 * Point::aux_old). Its index among the auxiliary variables of the integrator is resolved once,
 * at init(), by resolve_aux.
 */
class AuxDecl {
 public:
  explicit AuxDecl(const GlossaryType type) : type_(type) {}
  /// Auxiliary variable of the qualifier (phase, constituent), its first additional information
  AuxDecl of(const std::string& qualifier) const {
    AuxDecl a = *this;
    a.qualifier_ = qualifier;
    return a;
  }
  /// Family of auxiliary variables: one member per qualifier (Point::aux(a, k)), sorted by
  /// qualifier in upper case (see resolve_aux_family)
  AuxDecl each() const {
    AuxDecl a = *this;
    a.each_ = true;
    return a;
  }
  /// Glossary entry, none for a variable designated by its symbol (AuxWithSymbol)
  const std::optional<GlossaryType>& type() const { return type_; }
  const std::string& symbol() const { return symbol_; }
  const std::optional<std::string>& qualifier() const { return qualifier_; }
  bool is_family() const { return each_; }

 private:
  AuxDecl() = default;
  std::optional<GlossaryType> type_;
  std::string symbol_;
  std::optional<std::string> qualifier_;
  bool each_ = false;
  friend AuxDecl AuxWithSymbol(const std::string& symbol);
};

/// Auxiliary variable of the glossary entry type
inline AuxDecl Aux(const GlossaryType type) { return AuxDecl(type); }

/// Auxiliary variable designated by its symbol (last additional information), for the variables
/// without glossary entry: "dgm", "nucleus", "dmu"
inline AuxDecl AuxWithSymbol(const std::string& symbol) {
  AuxDecl a;
  a.symbol_ = symbol;
  return a;
}

/**
 * @brief Junction between the glossary and the auxiliary variables, which carry only strings
 * for now (symbol = last additional information, qualifier = first one of two): index of the
 * auxiliary variable designated by decl, error if it is missing. The only place to change when
 * the auxiliary variables carry their glossary entry.
 */
inline std::string aux_symbol(const AuxDecl& decl, const std::string& integrator_name) {
  if (!decl.type().has_value()) return toUpperCase(decl.symbol());
  switch (*decl.type()) {
    case GlossaryType::PhaseField:
      return "PHI";
    case GlossaryType::Temperature:
      return "T";
    case GlossaryType::ChemicalPotential:
      return "MU";
    default:
      MFEM_ABORT("Error in " + integrator_name +
                 ": no symbol known for this auxiliary variable (see weak_form::resolve_aux).");
  }
  return "";
}

inline int resolve_aux(const AuxDecl& decl, const std::vector<std::vector<std::string>>& aux_infos,
                       const std::string& integrator_name) {
  const std::string symbol = aux_symbol(decl, integrator_name);
  const std::optional<std::string>& qualifier = decl.qualifier();
  for (std::size_t i = 0; i < aux_infos.size(); ++i) {
    const std::vector<std::string>& info = aux_infos[i];
    if (info.empty() || toUpperCase(info.back()) != symbol) continue;
    if (!qualifier.has_value() || (info.size() == 2 && info[0] == *qualifier)) {
      return static_cast<int>(i);
    }
  }
  const std::string of = qualifier.has_value() ? " of \"" + *qualifier + "\"" : "";
  MFEM_ABORT("Error in " + integrator_name + ": the auxiliary variable with the symbol \"" +
             symbol + "\"" + of + " is missing.");
  return -1;
}

/**
 * @brief Family of auxiliary variables (AuxDecl::each): the variables of the symbol of decl with
 * at least two additional information, the qualifier being the one before the symbol. Pairs
 * (qualifier in upper case, index) sorted by qualifier; error if there is none.
 */
inline std::vector<std::pair<std::string, int>> resolve_aux_family(
    const AuxDecl& decl, const std::vector<std::vector<std::string>>& aux_infos,
    const std::string& integrator_name) {
  const std::string symbol = aux_symbol(decl, integrator_name);
  std::vector<std::pair<std::string, int>> members;
  for (std::size_t i = 0; i < aux_infos.size(); ++i) {
    const std::vector<std::string>& info = aux_infos[i];
    if (info.size() < 2 || toUpperCase(info.back()) != symbol) continue;
    members.emplace_back(toUpperCase(info[info.size() - 2]), static_cast<int>(i));
  }
  MFEM_VERIFY(!members.empty(), "Error in " + integrator_name +
                                    ": the auxiliary variables [qualifier, \"" + symbol +
                                    "\"] are missing.");
  std::ranges::sort(members);
  return members;
}

//////////////////////////////////////////////////////////////////////////////
// Equations and systems
//////////////////////////////////////////////////////////////////////////////

/// Integrand at a quadrature point: names its fields (enum Field) and, optionally, its coefficients
/// (enum Coef); see Point.hpp. An integrand which does not depend on the unknowns declares
///   static constexpr bool has_jacobian = false;
/// and defines no jacobian(): nothing is evaluated for it during the assembly of the Jacobian.
template <class Integrand>
concept PointIntegrand = requires { typename Integrand::Field; };

/**
 * @brief Equations of the integrand Integrand, one replica per block of rows. Fields and
 * coefficients are listed in the order of the enums Field and Coef of the integrand, as the
 * coefficients of Coefficients follow the order of the variables. Each family of fields has the
 * size of rows.
 */
template <PointIntegrand Integrand>
struct Equations {
  using IntegrandType = Integrand;
  Family rows;
  std::vector<FieldDecl> fields;
  std::vector<Coefficient> coefficients = {};
  std::optional<EnergyDecl> energy = std::nullopt;      ///< variational free energy (integrand)
  std::optional<VelocityDecl> velocity = std::nullopt;  ///< advection velocity (Point::velocity)
  std::vector<AuxDecl> aux = {};  ///< auxiliary variables, in the order of the enum Aux
  /// Lumped mass term (row sum): one field, the family of the rows; R_a = m_a u_a with
  /// m_a = integral of c psi_a, c = dR.psi.du given by Integrand::jacobian on the column of the
  /// field.
  /// The integrand must be linear in its field, its factor must read only values of coefficients
  /// (the residual does not evaluate their derivatives); the parts in grad(psi) are ignored.
  bool lumped = false;
};

/// Equations of all the rows of an integrator, assembled in one pass over the points
template <class... Eqs>
struct System {
  std::tuple<Eqs...> equations;
  explicit System(Eqs... eqs) : equations(std::move(eqs)...) {}
};

/**
 * @brief Physics: a struct with
 *   static constexpr const char* name;         name of the integrator (messages, theta)
 *   static auto system(const Blocks& blocks);  System of its equations, or
 *   static auto system(const Blocks& blocks, const Parameters& params);  with the parameters
 *                                                 of the integrator (see make_system)
 * and optionally
 *   static constexpr bool supports_theta = true;  parameter "<name>.theta" of the operator
 *   static constexpr bool on_boundary = true;     boundary integrator of one block (constructor
 *                                                 with the block and the boundary)
 *   static constexpr bool uses_gradients = false; no gradient of the fields nor of the test
 *                                                 functions (required on a boundary)
 *   static bool applies(const std::vector<Coefficients>&);  variant selection (make_integrator)
 *   static void check(const std::vector<Coefficients>&);    consistency of the data at init()
 */
template <class Physics>
concept SystemOfBlocks = requires(const Blocks& blocks) { Physics::system(blocks); };

template <class Physics>
concept SystemOfBlocksAndParameters =
    requires(const Blocks& blocks, const Parameters& params) { Physics::system(blocks, params); };

template <class Physics>
concept PhysicsSystem = requires { Physics::name; } &&
                        (SystemOfBlocks<Physics> || SystemOfBlocksAndParameters<Physics>);

/// System of the physics on the blocks, given the parameters if its system() takes them
template <PhysicsSystem Physics>
auto make_system(const Blocks& blocks, const Parameters& params) {
  if constexpr (SystemOfBlocksAndParameters<Physics>) {
    return Physics::system(blocks, params);
  } else {
    return Physics::system(blocks);
  }
}

/// Contribution of the integrand to the Jacobian (Integrand::has_jacobian, true by default)
template <class Integrand>
constexpr bool has_jacobian() {
  if constexpr (requires { Integrand::has_jacobian; }) {
    return Integrand::has_jacobian;
  } else {
    return true;
  }
}

/// Boundary integrator (Physics::on_boundary, false by default)
template <class Physics>
constexpr bool on_boundary() {
  if constexpr (requires { Physics::on_boundary; }) {
    return Physics::on_boundary;
  } else {
    return false;
  }
}

/// Gradients of the fields and of the test functions (Physics::uses_gradients, true by default)
template <class Physics>
constexpr bool uses_gradients() {
  if constexpr (requires { Physics::uses_gradients; }) {
    return Physics::uses_gradients;
  } else {
    return true;
  }
}

}  // namespace weak_form
