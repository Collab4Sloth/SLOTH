/**
 * @file test_QuadraturePoints.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests of the coefficients evaluated at all the integration points of the local mesh
 *        (SlothNLFormIntegrator::prepare_on_mesh, prepare_quadrature_points)
 * @version 0.1
 * @date 2026-11-15
 *
 * Copyright CEA (C) 2026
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
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "Integrators/Physics/ListPhysics.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"
#include "sloth_unit.hpp"

// Coefficients generated at configure time from Integrators/MobilityCoefficients.json
#include "CoupledEnergy.hpp"
#include "FirstAuxiliary.hpp"
#include "MobilityCross.hpp"
#include "MobilityPhi.hpp"
#include "MobilityX.hpp"
#include "SemiImplicitEnergy.hpp"
#include "TimeSource.hpp"

namespace {
using VARS2D = Sloth2D::VARS;
using Base = SlothNLFormIntegrator<VARS2D>;

const Parameters kNoParameters{std::vector<Parameter>{}};

double phi0_old(const mfem::Vector& p) {
  return 0.5 + 0.2 * std::sin(3. * p[0]) * std::cos(2. * p[1]);
}
double phi1_old(const mfem::Vector& p) {
  return 0.4 + 0.15 * std::cos(2. * p[0]) * std::sin(3. * p[1]);
}
double phi0_now(const mfem::Vector& p) { return 0.3 + 0.2 * p[0] * p[1]; }
double phi1_now(const mfem::Vector& p) { return 0.6 - 0.25 * p[0] + 0.1 * p[1]; }

/// Relative tolerance of the comparisons with the evaluation element by element: the values at
/// the points interpolated on the whole mesh (mfem::QuadratureInterpolator) differ from those of
/// the assembly by rounding errors only
constexpr double kRoundOff = 1.e-12;

/// @brief Same values up to the rounding errors: max |a - b| <= kRoundOff max |b|
bool same_up_to_rounding(const std::vector<double>& a, const std::vector<double>& b) {
  REQUIRE(a.size() == b.size());
  double difference = 0., scale = 0.;
  for (std::size_t i = 0; i < a.size(); ++i) {
    difference = std::max(difference, std::abs(a[i] - b[i]));
    scale = std::max(scale, std::abs(b[i]));
  }
  CAPTURE(difference, scale);
  return difference <= kRoundOff * scale;
}

/// @brief Same vectors of true dofs up to the rounding errors (all ranks)
bool same_up_to_rounding(const mfem::Vector& a, const mfem::Vector& b) {
  REQUIRE(a.Size() == b.Size());
  double local[2] = {0., 0.}, global[2] = {0., 0.};
  a.HostRead();
  b.HostRead();
  for (int i = 0; i < a.Size(); ++i) {
    local[0] = std::max(local[0], std::abs(a(i) - b(i)));
    local[1] = std::max(local[1], std::abs(b(i)));
  }
  MPI_Allreduce(local, global, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  CAPTURE(global[0], global[1]);
  return global[0] <= kRoundOff * global[1];
}

/// @brief Integrator declaring no coefficient on the local mesh (Fourier), giving access to the
/// evaluation on the local mesh of the coefficients declared by the test
class MeshProbe : public physics::FourierIntegrator<VARS2D> {
  // Base of all the integrators (hides the private alias of PointIntegrator)
  using Base = SlothNLFormIntegrator<VARS2D>;

 public:
  explicit MeshProbe(const std::vector<mfem::ParGridFunction>& u_old)
      : physics::FourierIntegrator<VARS2D>(
            Geometry::Cartesian, 0.1, u_old, {}, kNoParameters, {},
            std::vector<Coefficients>(u_old.size(),
                                      Coefficients(Coefficient(Glossary::Conductivity, 1.)))) {}
  /// Coefficients declared by the test only (not the residual on the mesh)
  bool uses_quadrature_points() const override { return Base::uses_quadrature_points(); }

  using Base::CoefficientAtPoints;
  using Base::ValuesAt;
  static constexpr unsigned int kValue = Base::CoefValue;
  static constexpr unsigned int kFirst = Base::CoefFirstDerivative;
  static constexpr unsigned int kSecond = Base::CoefSecondDerivative;

  using Base::nb_mesh_coefficients;

  void declare(Coefficient& coef, const int var_blk, const unsigned int outputs,
               const std::vector<mfem::ParGridFunction>& aux, const ValuesAt values_at) {
    this->prepare_on_mesh(coef, var_blk, outputs, outputs, aux, values_at);
  }

  /**
   * @brief Values of coef on element e: read in the prepared values (prepared = true), or
   * evaluated element by element as during the assembly (prepared = false)
   * @return false if prepared values are requested but not available
   */
  bool at_element(Coefficient& coef, const int var_blk, const unsigned int outputs,
                  const std::vector<mfem::ParGridFunction>& aux, const ValuesAt values_at,
                  mfem::ParFiniteElementSpace& fes, const std::vector<mfem::ParGridFunction>& u,
                  const int e, const bool prepared, CoefficientAtPoints& out) {
    const int nb = static_cast<int>(u.size());
    std::vector<mfem::Vector> dofs(u.size());
    mfem::Array<const mfem::Vector*> elfun(nb);
    mfem::Array<const mfem::FiniteElement*> el(nb);
    for (int b = 0; b < nb; ++b) {
      u[static_cast<std::size_t>(b)].GetElementDofValues(e, dofs[static_cast<std::size_t>(b)]);
      elfun[b] = &dofs[static_cast<std::size_t>(b)];
      el[b] = fes.GetFE(e);
    }
    const mfem::FiniteElement& fe = *fes.GetFE(e);
    mfem::ElementTransformation& Tr = *fes.GetElementTransformation(e);
    const mfem::IntegrationRule& ir = this->integration_rule(fe, Tr);
    if (prepared) {
      return this->read_prepared_coefficient(coef, var_blk, outputs, aux, values_at, e, ir, out);
    }
    // As during the assembly: element tables, then the coefficient
    this->prepare_element_values(el, Tr, elfun, aux, ir);
    this->eval_coefficient_at_points(coef, var_blk, outputs, fe, Tr, ir, elfun, aux, out,
                                     values_at);
    return true;
  }
};

/// @brief One coefficient to prepare: name, coefficient, block, auxiliary variable, prepared
struct MeshCase {
  std::string name;
  Coefficient coef;
  int var_blk;
  bool uses_aux;
  bool prepared;  ///< false: not prepared (evaluated element by element during the assembly)
};

Coefficients phase_field_coefficients(Coefficient mobility) {
  const double lambda = 0.15, omega = 120.;
  return Coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(omega)),
                      Coefficient(Glossary::Capillary, lambda), mobility,
                      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(lambda)));
}
}  // namespace

// Values prepared on the local mesh = values evaluated element by element (up to the rounding
// errors of the interpolation on the whole mesh), for the residual and the Jacobian outputs, the
// values of the unknowns and at the end of the step
TEST_CASE_METHOD(sloth_unit::UnitSquare,
                 "prepare_quadrature_points: same values as the evaluation element by element",
                 "[Integrators][coefficients]") {
  std::vector<mfem::ParGridFunction> u_old{project(phi0_old), project(phi1_old)};
  std::vector<mfem::ParGridFunction> u{project(phi0_now), project(phi1_now)};
  const std::vector<mfem::ParGridFunction> aux{project(phi1_old)};
  const std::vector<mfem::ParGridFunction> no_aux;

  // Local dofs of the two blocks
  mfem::Array<int> offsets(3);
  offsets[0] = 0;
  offsets[1] = fes->GetVSize();
  offsets[2] = 2 * fes->GetVSize();
  mfem::BlockVector x(offsets);
  x.GetBlock(0) = u[0];
  x.GetBlock(1) = u[1];
  mfem::Array<mfem::FiniteElementSpace*> spaces(2);
  spaces[0] = spaces[1] = fes.get();

  const std::vector<MeshCase> cases{
      {"W, implicit, block 0", Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(3.)), 0, false,
       true},
      {"W, implicit, block 1", Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(3.)), 1, false,
       true},
      {"H, explicit", Coefficient(Glossary::FreeEnergy, Scheme::Explicit, H()), 0, false, true},
      {"MobilityCross, implicit",
       Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross()), 0, false, true},
      {"MobilityCross, explicit",
       Coefficient(Glossary::Mobility, Scheme::Explicit, MobilityCross()), 0, false, true},
      {"SemiImplicitEnergy, semi-implicit",
       Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit, SemiImplicitEnergy()), 0, false,
       true},
      {"MobilityX, coordinates", Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityX()), 1,
       false, true},
      {"FirstAuxiliary, auxiliary variable",
       Coefficient(Glossary::Mobility, Scheme::Implicit, FirstAuxiliary()), 0, true, true},
      {"constant", Coefficient(Glossary::Mobility, 3.5), 0, false, false},
  };

  using Assembly = Base::Assembly;
  const unsigned int all = MeshProbe::kValue | MeshProbe::kFirst | MeshProbe::kSecond;
  for (const bool at_end_of_step : {false, true}) {
    const auto values_at =
        at_end_of_step ? MeshProbe::ValuesAt::EndOfStep : MeshProbe::ValuesAt::Unknowns;
    for (const MeshCase& c : cases) {
      INFO(c.name << (at_end_of_step ? " (end of step)" : ""));
      MeshProbe probe(u_old);
      probe.init();
      REQUIRE(!probe.uses_quadrature_points());
      Coefficient coef = c.coef;
      const std::vector<mfem::ParGridFunction>& a = c.uses_aux ? aux : no_aux;
      probe.declare(coef, c.var_blk, all, a, values_at);
      CHECK(probe.uses_quadrature_points() == c.prepared);

      const int ne = fes->GetNE();
      std::vector<MeshProbe::CoefficientAtPoints> on_mesh(static_cast<std::size_t>(ne));
      probe.prepare_quadrature_points(spaces, x, Assembly::Jacobian, nullptr);
      for (int e = 0; e < ne; ++e) {
        CAPTURE(e);
        auto& out = on_mesh[static_cast<std::size_t>(e)];
        REQUIRE(probe.at_element(coef, c.var_blk, all, a, values_at, *fes, u, e, true, out) ==
                c.prepared);
        // Other block: not read, except if the coefficient does not depend on var_blk
        MeshProbe::CoefficientAtPoints other;
        const bool any_block = c.prepared && !coef.is_single_variable();
        CHECK(probe.at_element(coef, 1 - c.var_blk, all, a, values_at, *fes, u, e, true, other) ==
              any_block);
      }

      // After the assembly: nothing is read, the coefficient is evaluated element by element
      probe.clear_quadrature_points();
      MeshProbe::CoefficientAtPoints cleared;
      CHECK(!probe.at_element(coef, c.var_blk, all, a, values_at, *fes, u, 0, true, cleared));
      if (!c.prepared) continue;
      for (int e = 0; e < ne; ++e) {
        CAPTURE(e);
        const auto& prepared = on_mesh[static_cast<std::size_t>(e)];
        MeshProbe::CoefficientAtPoints by_element;
        REQUIRE(
            probe.at_element(coef, c.var_blk, all, a, values_at, *fes, u, e, false, by_element));
        CHECK(prepared.nb == by_element.nb);
        CHECK(prepared.is_explicit == by_element.is_explicit);
        CHECK(same_up_to_rounding(prepared.F, by_element.F));
        CHECK(same_up_to_rounding(prepared.dF, by_element.dF));
        CHECK(same_up_to_rounding(prepared.d2F, by_element.d2F));
      }
    }
  }
}

// Residual outputs only: the outputs of the Jacobian are not read
TEST_CASE_METHOD(sloth_unit::UnitSquare,
                 "prepare_quadrature_points: outputs of the residual and of the Jacobian",
                 "[Integrators][coefficients]") {
  std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
  std::vector<mfem::ParGridFunction> u{project(phi0_now)};
  const std::vector<mfem::ParGridFunction> no_aux;
  mfem::Array<int> offsets(2);
  offsets[0] = 0;
  offsets[1] = fes->GetVSize();
  mfem::BlockVector x(offsets);
  x.GetBlock(0) = u[0];
  mfem::Array<mfem::FiniteElementSpace*> spaces(1);
  spaces[0] = fes.get();

  MeshProbe probe(u_old);
  probe.init();
  Coefficient coef(Glossary::FreeEnergy, Scheme::Implicit, W(3.));
  const auto unknowns = MeshProbe::ValuesAt::Unknowns;
  const unsigned int first = MeshProbe::kFirst;
  const unsigned int second = MeshProbe::kSecond;
  probe.declare(coef, 0, first, no_aux, unknowns);  // same outputs for both assemblies

  MeshProbe::CoefficientAtPoints out;
  probe.prepare_quadrature_points(spaces, x, Base::Assembly::Residual, nullptr);
  CHECK(probe.at_element(coef, 0, first, no_aux, unknowns, *fes, u, 0, true, out));
  CHECK(!probe.at_element(coef, 0, first | second, no_aux, unknowns, *fes, u, 0, true, out));
}

// -----------------------------------------------------------------------------
// Integrators assembled by SlothParBlockNonlinearForm (coefficients prepared on the local mesh):
// same residual and Jacobian as with mfem::ParBlockNonlinearForm (evaluation element by element)
// -----------------------------------------------------------------------------
namespace {
/// @brief One integrator to assemble: name, number of blocks, how to build it
struct AssemblyCase {
  std::string name;
  int nb_blocks;
  std::function<SlothNLFormIntegrator<VARS2D>*(const std::vector<mfem::ParGridFunction>&)> make;
};

/// @brief Builds an integrator with its coefficients (one Coefficients per block)
template <template <class> class INTEGRATOR>
std::function<SlothNLFormIntegrator<VARS2D>*(const std::vector<mfem::ParGridFunction>&)> maker(
    std::vector<Coefficients> coefficients) {
  return [coefficients](const std::vector<mfem::ParGridFunction>& u_old) {
    SlothNLFormIntegrator<VARS2D>* integrator = new INTEGRATOR<VARS2D>(
        Geometry::Cartesian, 0.1, u_old, {}, kNoParameters, {}, coefficients);
    integrator->init();
    return integrator;
  };
}

/**
 * @brief Assembles the integrators built by make with mfem::ParBlockNonlinearForm (evaluation
 * element by element: the hook is not called) and with SlothParBlockNonlinearForm (coefficients
 * prepared on the local mesh), and checks that the residuals and the products J v are the same up
 * to the rounding errors.
 *
 * @param bdr Boundary index (attribute - 1) of a boundary integrator, -1 for a domain integrator
 */
template <class VARS>
void check_same_assembly_of(mfem::Array<mfem::ParFiniteElementSpace*>& spaces,
                            const std::function<SlothNLFormIntegrator<VARS>*()>& make,
                            const int bdr = -1) {
  mfem::Array<int> marker(spaces[0]->GetMesh()->bdr_attributes.Max());  // must outlive the forms
  marker = 0;
  mfem::ParBlockNonlinearForm reference(spaces);
  SlothParBlockNonlinearForm<VARS> form(spaces);
  if (bdr < 0) {
    reference.AddDomainIntegrator(make());
    form.AddDomainIntegrator(make());
  } else {
    marker[bdr] = 1;
    reference.AddBoundaryIntegrator(make(), marker);
    form.AddBoundaryIntegrator(make(), marker);
  }

  // Values in [0.2, 0.8]
  int size = 0;
  for (int b = 0; b < spaces.Size(); ++b) size += spaces[b]->GetTrueVSize();
  mfem::Vector x(size), v(size);
  x.Randomize(5);
  x *= 0.6;
  x += 0.2;
  v.Randomize(7);

  mfem::Vector y_reference(size), y(size);
  reference.Mult(x, y_reference);
  form.Mult(x, y);
  CHECK(same_up_to_rounding(y, y_reference));

  mfem::Vector jv_reference(size), jv(size);
  reference.GetGradient(x).Mult(v, jv_reference);
  form.GetGradient(x).Mult(v, jv);
  CHECK(same_up_to_rounding(jv, jv_reference));
}

/// @brief check_same_assembly_of for the 2D integrators
void check_same_assembly(mfem::Array<mfem::ParFiniteElementSpace*>& spaces,
                         const std::function<SlothNLFormIntegrator<VARS2D>*()>& make,
                         const int bdr = -1) {
  check_same_assembly_of<VARS2D>(spaces, make, bdr);
}

std::vector<AssemblyCase> assembly_cases() {
  const Coefficient mobility_phi(Glossary::Mobility, Scheme::Implicit, MobilityPhi());
  const Coefficient mobility_cross(Glossary::Mobility, Scheme::Implicit, MobilityCross());
  const Coefficients coupled(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, CoupledEnergy()),
                             Coefficient(Glossary::Capillary, 0.15), mobility_cross,
                             Coefficient(Glossary::GradEnergy, Scheme::Implicit,
                                         GradientEnergy(0.15)));
  const auto h_mobility = [](const double p) {
    return phase_field_coefficients(Coefficient(Glossary::Mobility, Scheme::Implicit, H(p)));
  };
  const auto diffusivity = [](const Coefficient& d) { return Coefficients(d); };
  return {
      {"AllenCahn, 1 phase, M constant", 1,
       maker<physics::AllenCahnIntegrator>(
           {phase_field_coefficients(Coefficient(Glossary::Mobility, 1.))})},
      {"AllenCahn, 1 phase, M(phi)", 1,
       maker<physics::AllenCahnIntegrator>({phase_field_coefficients(mobility_phi)})},
      {"AllenCahn, 2 phases, M(phi0, phi1), coupled energy", 2,
       maker<physics::AllenCahnIntegrator>({coupled, coupled})},
      {"AllenCahn, 2 phases, W(phi_b) and M = H(phi_b)", 2,
       maker<physics::AllenCahnIntegrator>({h_mobility(2.), h_mobility(2.)})},
      {"Fick, D constant", 1,
       maker<physics::FickIntegrator>({diffusivity(Coefficient(Glossary::Diffusivity, 2.))})},
      {"Fick, D(u)", 1,
       maker<physics::FickIntegrator>(
           {diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityPhi()))})},
      {"Fick, 2 blocks, D = H(u_b) per block", 2,
       maker<physics::FickIntegrator>(
           {diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, H(2.))),
            diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, H(2.)))})},
      {"Fick, 2 blocks, D(u_0, u_1) explicit", 2,
       maker<physics::FickIntegrator>(
           {diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Explicit, MobilityCross())),
            diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityCross()))})},
      {"Fourier, lambda(T)", 1,
       maker<physics::FourierIntegrator>(
           {Coefficients(Coefficient(Glossary::Conductivity, Scheme::Implicit, H(3.)))})},
      // Time-derivative integrators: the unknown is k = du/dt, implicit coefficients evaluated
      // at the end of the step u = u_old + dt k
      {"TimeDerivative, A = B = 1", 1, maker<physics::TimeDerivativeIntegrator>({Coefficients()})},
      {"TimeDerivative, 2 blocks, implicit A(u_b) and B(u_b)", 2,
       maker<physics::TimeDerivativeIntegrator>(
           {Coefficients(Coefficient(Glossary::ExplicitTime_A, Scheme::Implicit, H(2.)),
                         Coefficient(Glossary::ExplicitTime_B, Scheme::Implicit, W(5.))),
            Coefficients(Coefficient(Glossary::ExplicitTime_A, Scheme::Implicit, H(3.)),
                         Coefficient(Glossary::ExplicitTime_B, 2.))})},
      {"TimeDerivative, 2 blocks, A(u_0, u_1) implicit", 2,
       maker<physics::TimeDerivativeIntegrator>(
           {Coefficients(
                Coefficient(Glossary::ExplicitTime_A, Scheme::Implicit, MobilityCross())),
            Coefficients(
                Coefficient(Glossary::ExplicitTime_A, Scheme::Explicit, MobilityCross()))})},
      {"HeatTimeDerivative, explicit Cp(T)", 1,
       maker<physics::HeatTimeIntegrator>(
           {Coefficients(Coefficient(Glossary::Concentration, 2.),
                         Coefficient(Glossary::Cp, Scheme::Explicit, W(5.)))})},
      {"HeatTimeDerivative, implicit rho(T) and Cp(T)", 1,
       maker<physics::HeatTimeIntegrator>(
           {Coefficients(Coefficient(Glossary::Concentration, Scheme::Implicit, H(2.)),
                         Coefficient(Glossary::Cp, Scheme::Implicit, W(5.)))})},
      {"SplitTimeDerivative, A = 1", 2,
       maker<physics::SplitTimeDerivativeIntegrator>({Coefficients(), Coefficients()})},
      {"CahnHilliard, W(phi), M constant", 2,
       maker<physics::CahnHilliardIntegrator>(
           {phase_field_coefficients(Coefficient(Glossary::Mobility, 1.)),
            phase_field_coefficients(Coefficient(Glossary::Mobility, 1.))})},
      {"CahnHilliard, mobility M(phi)", 2,
       maker<physics::CahnHilliardIntegrator>(
           {phase_field_coefficients(Coefficient(Glossary::Mobility, 1.)),
            phase_field_coefficients(mobility_phi)})},
      {"CahnHilliard, degenerate mobility H(phi)", 2,
       maker<physics::CahnHilliardIntegrator>(
           {phase_field_coefficients(Coefficient(Glossary::Mobility, 1.)), h_mobility(2.)})},
      {"SplitAllenCahn, W(phi), M constant", 2,
       maker<physics::SplitAllenCahnIntegrator>(
           {phase_field_coefficients(Coefficient(Glossary::Mobility, 1.)),
            phase_field_coefficients(Coefficient(Glossary::Mobility, 1.))})},
      {"SplitAllenCahn, mobility M(phi)", 2,
       maker<physics::SplitAllenCahnIntegrator>(
           {phase_field_coefficients(Coefficient(Glossary::Mobility, 1.)),
            phase_field_coefficients(mobility_phi)})},
      {"SourceTerm, implicit W(u)", 1,
       maker<physics::SourceTermIntegrator>(
           {Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Implicit, W(4.)))})},
      {"SourceTerm, 2 blocks, H(u_b) and constant", 2,
       maker<physics::SourceTermIntegrator>(
           {Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Implicit, H(4.))),
            Coefficients(Coefficient(Glossary::SourceTerm, 2.))})},
      {"SourceTerm, 2 blocks, f(u_0, u_1) implicit and explicit", 2,
       maker<physics::SourceTermIntegrator>(
           {Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Implicit, MobilityCross())),
            Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Explicit, MobilityCross()))})},
      {"SourceTerm, coordinates", 2,
       maker<physics::SourceTermIntegrator>(
           {Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Implicit, MobilityX())),
            Coefficients(Coefficient(Glossary::SourceTerm, 0.))})},
      {"Advection, constant velocity", 1,
       maker<physics::AdvectionIntegrator>({Coefficients(Coefficient(Glossary::Velocity_X, 1.),
                                                      Coefficient(Glossary::Velocity_Y, 0.5))})},
      {"SplitAdvection, constant velocity", 2,
       maker<physics::SplitAdvectionIntegrator>(
           {Coefficients(Coefficient(Glossary::Velocity_X, 1.),
                         Coefficient(Glossary::Velocity_Y, 0.5)),
            Coefficients()})},
      {"SplitTimeDerivative, implicit A(phi)", 2,
       maker<physics::SplitTimeDerivativeIntegrator>(
           {Coefficients(),
            Coefficients(Coefficient(Glossary::ExplicitTime_A, Scheme::Implicit, H(2.)))})},
  };
}
}  // namespace

TEST_CASE_METHOD(sloth_unit::UnitSquare,
                 "Integrators: same residual and Jacobian with the coefficients prepared on the mesh",
                 "[Integrators][coefficients]") {
  for (const AssemblyCase& c : assembly_cases()) {
    INFO(c.name);
    const int nb = c.nb_blocks;
    std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
    if (nb == 2) u_old.push_back(project(phi1_old));
    mfem::Array<mfem::ParFiniteElementSpace*> spaces(nb);
    for (int b = 0; b < nb; ++b) spaces[b] = fes.get();
    check_same_assembly(spaces, [&c, &u_old]() { return c.make(u_old); });
  }
}

// -----------------------------------------------------------------------------
// Integrators with auxiliary variables: SLOTH Variables recognised by their additional
// information, built on the mesh of a SpatialDiscretization
// -----------------------------------------------------------------------------
namespace {
struct AuxiliarySquare {
  using SPA2D = Sloth2D::SPA;
  using BCS2D = Sloth2D::BCS;
  using VAR2D = Sloth2D::VAR;
  static constexpr int DIM2 = 2;

  std::unique_ptr<SPA2D> spatial =
      std::make_unique<SPA2D>("InlineSquareWithQuadrangles", 1, 0, std::make_tuple(4, 4, 1., 1.));
  std::unique_ptr<BCS2D> bcs = std::make_unique<BCS2D>(
      spatial.get(), Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
      Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann"));

  mfem::ParFiniteElementSpace* fes() const { return spatial->get_finite_element_space(); }

  mfem::ParGridFunction project(double (*f)(const mfem::Vector&)) const {
    mfem::ParGridFunction gf(fes());
    mfem::FunctionCoefficient c(f);
    gf.ProjectCoefficient(c);
    return gf;
  }

  /// @brief Auxiliary variable with its additional informations (e.g. {"U", "mu"})
  VARS2D aux_variable(const std::string& name, const std::vector<std::string>& infos,
                      GlossaryQuantity qty,
                      std::function<double(const mfem::Vector&, double)> f) const {
    auto v = VAR2D(spatial.get(), *bcs, name, qty, 2, AnalyticalFunctions<DIM2>(f));
    for (const auto& info : infos) v.set_additional_information(info);
    return VARS2D(v);
  }
};
}  // namespace

// Mass diffusion flux M grad(mu) with a stabilisation coefficient D (prepared on the mesh)
TEST_CASE_METHOD(AuxiliarySquare,
                 "MassDiffusionFlux: same residual and Jacobian with the coefficients prepared on "
                 "the mesh",
                 "[Integrators][coefficients]") {
  VARS2D mu = aux_variable("mu_U", {"U", "mu"}, Glossary::ChemicalPotential,
                           [](const mfem::Vector& p, double) { return p[0] * p[1]; });
  VARS2D mob = aux_variable("M_U", {"U", "inter_mob"}, Glossary::InterDiffusionMobility,
                            [](const mfem::Vector& p, double) { return 2. + p[0]; });
  const std::vector<VARS2D*> auxvars{&mu, &mob};
  const std::vector<mfem::ParGridFunction> aux_old{mu.getVariables()[0].get_gf(),
                                                   mob.getVariables()[0].get_gf()};
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes();

  const std::vector<std::pair<std::string, Coefficient>> stabilisations{
      {"D constant", Coefficient(Glossary::Diffusivity, 1.)},
      {"D = H(u)", Coefficient(Glossary::Diffusivity, Scheme::Implicit, H(3.))},
      {"D(u) generated", Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityPhi())},
  };
  for (const auto& stabilisation : stabilisations) {
    INFO(stabilisation.first);
    const Coefficient& diffusivity = stabilisation.second;
    check_same_assembly(spaces, [&]() {
      SlothNLFormIntegrator<VARS2D>* integrator = new physics::MassDiffusionFluxIntegrator<VARS2D>(
          Geometry::Cartesian, 0.1, u_old, aux_old, kNoParameters, auxvars,
          {Coefficients(diffusivity)});
      integrator->init();
      return integrator;
    });
  }
}

// Melting: mobility, phase change and interpolation function prepared on the mesh
TEST_CASE_METHOD(AuxiliarySquare,
                 "Melting: same residual and Jacobian with the coefficients prepared on the mesh",
                 "[Integrators][coefficients]") {
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes();
  const auto melting_coefficients = [](const Coefficient& mobility) {
    return Coefficients(mobility,
                        Coefficient(Glossary::InterpolationFunction, Scheme::Implicit, H()));
  };
  const std::vector<std::pair<std::string, Coefficient>> mobilities{
      {"M constant", Coefficient(Glossary::Mobility, 3.)},
      {"M(phi)", Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi())},
  };

  // T = 1000 + 200 x: melting (T > 1100) on half of the domain
  VARS2D temperature =
      aux_variable("T", {"T"}, Glossary::Temperature,
                   [](const mfem::Vector& p, double) { return 1000. + 200. * p[0]; });
  const std::vector<VARS2D*> auxvars{&temperature};
  const std::vector<mfem::ParGridFunction> aux_old{temperature.getVariables()[0].get_gf()};
  const Parameters constant_params(Parameter("melting_factor", 2.));
  const Parameters temperature_params(Parameter("melting_temperature", 1100.),
                                      Parameter("melting_enthalpy", 5.));

  for (const auto& m : mobilities) {
    const Coefficient& mobility = m.second;
    INFO("MeltingConstant, " << m.first);
    check_same_assembly(spaces, [&]() {
      SlothNLFormIntegrator<VARS2D>* integrator = new physics::MeltingConstantIntegrator<VARS2D>(
          Geometry::Cartesian, 0.1, u_old, {}, constant_params, {},
          {melting_coefficients(mobility)});
      integrator->init();
      return integrator;
    });
    INFO("MeltingTemperature, " << m.first);
    check_same_assembly(spaces, [&]() {
      SlothNLFormIntegrator<VARS2D>* integrator = new physics::MeltingTemperatureIntegrator<VARS2D>(
          Geometry::Cartesian, 0.1, u_old, aux_old, temperature_params, auxvars,
          {melting_coefficients(mobility)});
      integrator->init();
      return integrator;
    });
  }
}

// Advection with a velocity depending on an auxiliary variable: v = (b, 0.5), b = x y
TEST_CASE_METHOD(AuxiliarySquare,
                 "Advection: same residual and Jacobian with the velocity prepared on the mesh",
                 "[Integrators][coefficients]") {
  VARS2D b = aux_variable("b", {"b"}, Glossary::Default,
                          [](const mfem::Vector& p, double) { return p[0] * p[1]; });
  const std::vector<VARS2D*> auxvars{&b};
  const std::vector<mfem::ParGridFunction> aux_old{b.getVariables()[0].get_gf()};
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes();
  const Coefficients velocity(
      Coefficient(Glossary::Velocity_X, Scheme::Implicit, FirstAuxiliary()),
      Coefficient(Glossary::Velocity_Y, 0.5));

  check_same_assembly(spaces, [&]() {
    SlothNLFormIntegrator<VARS2D>* integrator = new physics::AdvectionIntegrator<VARS2D>(
        Geometry::Cartesian, 0.1, u_old, aux_old, kNoParameters, auxvars, {velocity});
    integrator->init();
    return integrator;
  });
}

// -----------------------------------------------------------------------------
// Boundary integrators: coefficients prepared at the integration points of the boundary elements
// of their attribute
// -----------------------------------------------------------------------------
namespace {
// Boundaries of the unit square (index = attribute - 1): right side x = 1, left side x = 0
constexpr int kRight = 1;
constexpr int kLeft = 3;

/// @brief Coefficient attached to one boundary (as given by the user in SLOTH)
Coefficient on_boundary(Coefficient c, const int bdr) {
  c.set_bdr_index_coef({bdr});
  return c;
}

/// @brief Builds a boundary integrator of block 0 on boundary bdr
template <template <class> class INTEGRATOR>
std::function<SlothNLFormIntegrator<VARS2D>*()> boundary_maker(
    const std::vector<mfem::ParGridFunction>& u_old, const std::vector<mfem::ParGridFunction>& aux,
    const std::vector<VARS2D*>& auxvars, const std::vector<Coefficients>& coefficients,
    const int bdr) {
  return [&u_old, &aux, auxvars, coefficients, bdr]() {
    SlothNLFormIntegrator<VARS2D>* integrator =
        new INTEGRATOR<VARS2D>(Geometry::Cartesian, 0.1, u_old, aux, kNoParameters, auxvars,
                               coefficients, 0, static_cast<unsigned int>(bdr));
    integrator->init();
    return integrator;
  };
}
}  // namespace

TEST_CASE_METHOD(AuxiliarySquare,
                 "Boundary integrators: same residual and Jacobian with the coefficients prepared "
                 "on the boundary",
                 "[Integrators][coefficients]") {
  // Auxiliary variable b = 1 + x y (velocity v = (b, 0.5))
  VARS2D b = aux_variable("b", {"b"}, Glossary::Default,
                          [](const mfem::Vector& p, double) { return 1. + p[0] * p[1]; });
  const std::vector<VARS2D*> auxvars{&b};
  const std::vector<mfem::ParGridFunction> aux_old{b.getVariables()[0].get_gf()};
  const std::vector<VARS2D*> no_auxvars;
  const std::vector<mfem::ParGridFunction> no_aux;
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes();

  const auto robin = [](const Coefficient& a, const Coefficient& b_coef) {
    return Coefficients(on_boundary(a, kRight), on_boundary(b_coef, kRight));
  };
  const auto velocity = [](const Coefficient& vx, const Coefficient& inflow, const int bdr) {
    return Coefficients(vx, Coefficient(Glossary::Velocity_Y, 0.5), on_boundary(inflow, bdr));
  };
  const Coefficient vx_constant(Glossary::Velocity_X, 1.);
  const Coefficient vx_aux(Glossary::Velocity_X, Scheme::Implicit, FirstAuxiliary());
  const Coefficient inflow_constant(Glossary::Inflow, 3.);
  const Coefficient inflow_h(Glossary::Inflow, Scheme::Implicit, H(2.));

  SECTION("Robin, a and b constant") {
    check_same_assembly(spaces,
                        boundary_maker<physics::RobinIntegrator>(
                            u_old, no_aux, no_auxvars,
                            {robin(Coefficient(Glossary::Robin_a, 2.),
                                   Coefficient(Glossary::Robin_b, 3.))},
                            kRight),
                        kRight);
  }
  SECTION("Robin, a(u) and b(u)") {
    check_same_assembly(
        spaces,
        boundary_maker<physics::RobinIntegrator>(
            u_old, no_aux, no_auxvars,
            {robin(Coefficient(Glossary::Robin_a, Scheme::Implicit, MobilityPhi()),
                   Coefficient(Glossary::Robin_b, Scheme::Implicit, W(3.)))},
            kRight),
        kRight);
  }
  SECTION("AdvectionBoundary, constant velocity, outflow") {
    check_same_assembly(spaces,
                        boundary_maker<physics::AdvectionBoundaryIntegrator>(
                            u_old, no_aux, no_auxvars,
                            {velocity(vx_constant, inflow_constant, kRight)}, kRight),
                        kRight);
  }
  SECTION("AdvectionBoundary, velocity from an auxiliary variable, inflow H(u)") {
    check_same_assembly(spaces,
                        boundary_maker<physics::AdvectionBoundaryIntegrator>(
                            u_old, aux_old, auxvars, {velocity(vx_aux, inflow_h, kLeft)}, kLeft),
                        kLeft);
  }
  SECTION("AdvectionBoundary, velocity from an auxiliary variable, outflow") {
    check_same_assembly(spaces,
                        boundary_maker<physics::AdvectionBoundaryIntegrator>(
                            u_old, aux_old, auxvars, {velocity(vx_aux, inflow_h, kRight)}, kRight),
                        kRight);
  }
}

// Latent heat: mobility prepared on the mesh, auxiliary variables (phi, phi_old) read in the values
// prepared on the mesh
TEST_CASE_METHOD(AuxiliarySquare,
                 "LatentHeat: same residual and Jacobian with the coefficients prepared on the mesh",
                 "[Integrators][coefficients]") {
  VARS2D phi = aux_variable("phi", {"phi"}, Glossary::PhaseField,
                            [](const mfem::Vector& p, double) { return 0.4 + 0.1 * p[0] * p[1]; });
  const std::vector<VARS2D*> auxvars{&phi};
  const std::vector<mfem::ParGridFunction> aux_old{project(phi1_old)};
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes();

  const std::vector<std::pair<std::string, Coefficient>> mobilities{
      {"M constant", Coefficient(Glossary::Mobility, 2.)},
      {"M(u) generated", Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi())},
  };
  for (const auto& m : mobilities) {
    INFO(m.first);
    const Coefficient& mobility = m.second;
    check_same_assembly(spaces, [&]() {
      SlothNLFormIntegrator<VARS2D>* integrator =
          new physics::LatentHeatDissipativeIntegrator<VARS2D>(Geometry::Cartesian, 0.1, u_old,
                                                               aux_old, kNoParameters, auxvars,
                                                               {Coefficients(mobility)});
      integrator->init();
      return integrator;
    });
  }
}

// -----------------------------------------------------------------------------
// Theta-scheme: the coefficients prepared on the mesh are evaluated at t^{n + theta}, as during
// the assembly (SourceTerm and AdvectionBoundary: prepare_quadrature_points overloaded)
// -----------------------------------------------------------------------------
namespace {
/// Time of the step and time step of the theta-scheme tests
constexpr double kTime = 1.;
constexpr double kTimeStep = 0.1;

/// @brief Coefficient (1 + t^2) phi (generated from the JSON file) at the time of the step
Coefficient time_dependent(const GlossaryQuantity type) {
  Coefficient coef(type, Scheme::Implicit, TimeSource());
  coef.set_time(kTime);
  return coef;
}

/// @brief Integrator with the theta-scheme: time step of the step, theta, then init
template <class INTEGRATOR>
SlothNLFormIntegrator<VARS2D>* with_theta(INTEGRATOR* integrator, const double theta) {
  integrator->set_physical_time_step(kTimeStep);
  integrator->set_theta(theta);
  integrator->init();
  return integrator;
}
}  // namespace

// Residual of all the elements computed by prepare_quadrature_points: integrators concerned. Its
// values are checked by all the comparisons of the assemblies of this file.
TEST_CASE_METHOD(sloth_unit::UnitSquare, "Residual on the mesh: integrators concerned",
                 "[Integrators]") {
  if (!weak_form::residual_on_mesh_enabled()) {
    SUCCEED("not used: SLOTH_RESIDUAL_ON_MESH = 0");
    return;
  }
  using Fick = physics::FickIntegrator<VARS2D>;
  using AllenCahn = physics::AllenCahnIntegrator<VARS2D>;
  using Assembly = Base::Assembly;
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
  mfem::Array<int> offsets(2);
  offsets[0] = 0;
  offsets[1] = fes->GetVSize();
  mfem::BlockVector x(offsets);
  x.GetBlock(0) = project(phi0_now);
  mfem::Array<mfem::FiniteElementSpace*> spaces(1);
  spaces[0] = fes.get();

  const auto check = [&](auto& integrator, const bool on_mesh) {
    integrator.init();
    integrator.prepare_quadrature_points(spaces, x, Assembly::Residual, nullptr);
    CHECK(integrator.residual_available_on_mesh() == on_mesh);
    integrator.clear_quadrature_points();
    CHECK_FALSE(integrator.residual_available_on_mesh());
    integrator.prepare_quadrature_points(spaces, x, Assembly::Jacobian, nullptr);
    CHECK_FALSE(integrator.residual_available_on_mesh());
    integrator.clear_quadrature_points();
  };
  const Coefficients constant(Coefficient(Glossary::Diffusivity, 2.));
  const Coefficients variable(Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityPhi()));
  {
    INFO("Fick, constant diffusivity");
    Fick fick(Geometry::Cartesian, 0.1, u_old, {}, kNoParameters, {}, {constant});
    check(fick, true);
    CHECK(fick.uses_quadrature_points());
  }
  {
    INFO("Fick, D(u)");
    Fick fick(Geometry::Cartesian, 0.1, u_old, {}, kNoParameters, {}, {variable});
    check(fick, true);
  }
  {
    INFO("Allen-Cahn");
    AllenCahn allen_cahn(Geometry::Cartesian, 0.1, u_old, {}, kNoParameters, {},
                         {phase_field_coefficients(Coefficient(Glossary::Mobility, 1.))});
    check(allen_cahn, true);
  }
  {
    INFO("Fick, axisymmetric: element by element");
    Fick fick(Geometry::Axisymmetric, 0.1, u_old, {}, kNoParameters, {}, {constant});
    check(fick, false);
    CHECK_FALSE(fick.uses_quadrature_points());
  }
}

namespace {
/// @brief Fick integrator counting the residuals assembled element by element
class CountedFick : public physics::FickIntegrator<VARS2D> {
 public:
  CountedFick(const std::vector<mfem::ParGridFunction>& u_old, const Coefficient& diffusivity,
              const bool on_mesh)
      : physics::FickIntegrator<VARS2D>(Geometry::Cartesian, 0.1, u_old, {}, kNoParameters, {},
                                        {Coefficients(diffusivity)}),
        on_mesh_(on_mesh) {
    this->init();
  }

  bool uses_quadrature_points() const override {
    return this->on_mesh_ && physics::FickIntegrator<VARS2D>::uses_quadrature_points();
  }

  void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el,
                             mfem::ElementTransformation& Tr,
                             const mfem::Array<const mfem::Vector*>& elfun,
                             const mfem::Array<mfem::Vector*>& elvect) override {
    ++this->calls;
    physics::FickIntegrator<VARS2D>::AssembleElementVector(el, Tr, elfun, elvect);
  }

  int calls = 0;

 private:
  bool on_mesh_;
};
}  // namespace

// Integrators computed on the mesh, element by element and on a boundary in the same form, with
// Dirichlet dofs given to the form: same residual as mfem::ParBlockNonlinearForm, before and after
// a Jacobian. The integrator computed on the mesh is not assembled element by element.
TEST_CASE_METHOD(sloth_unit::UnitSquare, "Residual on the mesh: with other integrators",
                 "[Integrators]") {
  const bool by_element = GENERATE(false, true);
  const bool boundary = GENERATE(false, true);
  CAPTURE(by_element, boundary);
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
  const std::vector<mfem::ParGridFunction> no_aux;
  const Coefficient variable(Glossary::Diffusivity, Scheme::Implicit, MobilityPhi());
  const Coefficient constant(Glossary::Diffusivity, 2.);
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes.get();

  // Must outlive the forms
  mfem::Array<int> right(fes->GetMesh()->bdr_attributes.Max());
  mfem::Array<int> left(right.Size());
  right = 0;
  right[kRight] = 1;
  left = 0;
  left[kLeft] = 1;

  const auto add_integrators = [&](auto& form) {
    auto* on_mesh = new CountedFick(u_old, variable, true);
    form.AddDomainIntegrator(on_mesh);
    CountedFick* other = nullptr;
    if (by_element) {
      other = new CountedFick(u_old, constant, false);
      form.AddDomainIntegrator(other);
    }
    if (boundary) {
      form.AddBoundaryIntegrator(
          boundary_maker<physics::RobinIntegrator>(
              u_old, no_aux, {},
              {Coefficients(on_boundary(Coefficient(Glossary::Robin_a, 2.), kRight),
                            on_boundary(Coefficient(Glossary::Robin_b, 3.), kRight))},
              kRight)(),
          right);
    }
    mfem::Array<mfem::Array<int>*> dirichlet(1);
    mfem::Array<mfem::Vector*> rhs(1);
    dirichlet[0] = &left;
    rhs[0] = nullptr;
    form.SetEssentialBC(dirichlet, rhs);
    return std::make_pair(on_mesh, other);
  };
  mfem::ParBlockNonlinearForm reference(spaces);
  SlothParBlockNonlinearForm<VARS2D> form(spaces);
  add_integrators(reference);
  const auto [on_mesh, other] = add_integrators(form);

  const int size = fes->GetTrueVSize();
  mfem::Vector x(size), v(size), y_reference(size), y(size), jv_reference(size), jv(size);
  x.Randomize(5);
  x *= 0.6;
  x += 0.2;
  v.Randomize(7);

  reference.Mult(x, y_reference);
  form.Mult(x, y);
  CHECK(same_up_to_rounding(y, y_reference));
  if (weak_form::residual_on_mesh_enabled()) CHECK(on_mesh->calls == 0);
  if (by_element) CHECK(other->calls == fes->GetNE());

  reference.GetGradient(x).Mult(v, jv_reference);
  form.GetGradient(x).Mult(v, jv);
  CHECK(same_up_to_rounding(jv, jv_reference));

  form.Mult(x, y);
  CHECK(same_up_to_rounding(y, y_reference));
}

// With 2 ranks: one type of element on rank 1 only, the residual is computed on the mesh by this
// rank only
TEST_CASE("Residual on the mesh: mixed mesh, not the same calculation on all the ranks",
          "[Integrators]") {
  mfem::Mesh mesh(2, 6, 3);
  const double vertices[6][2] = {{0., 0.}, {1., 0.}, {2., 0.}, {0., 1.}, {1., 1.}, {2., 1.}};
  for (const auto& x : vertices) mesh.AddVertex(x);
  mesh.AddQuad(0, 1, 4, 3);
  mesh.AddTriangle(1, 2, 5);
  mesh.AddTriangle(1, 5, 4);
  mesh.FinalizeMesh();
  const int last_rank = mfem::Mpi::WorldSize() - 1;
  const int partitioning[3] = {0, 0, last_rank};
  mfem::ParMesh pmesh(MPI_COMM_WORLD, mesh, partitioning);
  const mfem::H1_FECollection fec(1, 2);
  mfem::ParFiniteElementSpace fes(&pmesh, &fec);

  mfem::FunctionCoefficient phi(phi0_old);
  mfem::ParGridFunction u(&fes);
  u.ProjectCoefficient(phi);
  const std::vector<mfem::ParGridFunction> u_old{u};
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = &fes;
  check_same_assembly(spaces, [&u_old]() {
    return new CountedFick(u_old, Coefficient(Glossary::Diffusivity, 2.), true);
  });
}

TEST_CASE_METHOD(sloth_unit::UnitSquare,
                 "Theta-scheme: same residual and Jacobian with the source term prepared on the "
                 "mesh",
                 "[Integrators][coefficients][theta]") {
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes.get();
  const Coefficient source = time_dependent(Glossary::SourceTerm);

  for (const double theta : {0.5, 1.}) {
    INFO("theta = " << theta);
    check_same_assembly(spaces, [&]() {
      return with_theta(new physics::SourceTermIntegrator<VARS2D>(Geometry::Cartesian, kTimeStep,
                                                               u_old, {}, kNoParameters, {},
                                                               {Coefficients(source)}),
                        theta);
    });
    // Time of the source term restored after the assemblies
    CHECK(source.get_time() == kTime);
  }
}

// The copies of a coefficient given to several blocks are evaluated once on the mesh. The values
// are checked by the comparisons of the assemblies (Allen-Cahn, 2 phases, coupled energy).
TEST_CASE_METHOD(sloth_unit::UnitSquare, "Coefficients on the mesh: copies evaluated once",
                 "[Integrators][coefficients]") {
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old), project(phi1_old)};
  const std::vector<mfem::ParGridFunction> aux, other_aux;
  const auto unknowns = MeshProbe::ValuesAt::Unknowns;
  const Coefficient energy(Glossary::FreeEnergy, Scheme::Implicit, CoupledEnergy());
  const Coefficient well(Glossary::FreeEnergy, Scheme::Implicit, W(3.));

  /// Number of evaluations of a (block 0) and b (block 1)
  const auto evaluations = [&](Coefficient a, Coefficient b, const int block_b,
                               const std::vector<mfem::ParGridFunction>& aux_b,
                               const MeshProbe::ValuesAt values_b) {
    MeshProbe probe(u_old);
    probe.init();
    probe.declare(a, 0, MeshProbe::kValue, aux, unknowns);
    probe.declare(b, block_b, MeshProbe::kValue | MeshProbe::kFirst, aux_b, values_b);
    return probe.nb_mesh_coefficients();
  };
  CHECK(evaluations(energy, energy, 1, aux, unknowns) == 1);
  // Function of one variable: the same block only
  CHECK(evaluations(well, well, 0, aux, unknowns) == 1);
  CHECK(evaluations(well, well, 1, aux, unknowns) == 2);
  // Other function, scheme, auxiliary variables or values of the unknowns
  const Coefficient other(Glossary::FreeEnergy, Scheme::Implicit, CoupledEnergy());
  Coefficient at_u_old = energy;
  at_u_old.set_scheme(Scheme::Explicit);
  CHECK(evaluations(energy, other, 1, aux, unknowns) == 2);
  CHECK(evaluations(energy, at_u_old, 1, aux, unknowns) == 2);
  CHECK(evaluations(energy, energy, 1, other_aux, unknowns) == 2);
  CHECK(evaluations(energy, energy, 1, aux, MeshProbe::ValuesAt::EndOfStep) == 2);
}

// The two blocks have copies of the same source term, which share its function and its time: same
// residual as with one function for each block (the time is shifted once)
TEST_CASE_METHOD(sloth_unit::UnitSquare, "Theta-scheme: source term shared by two blocks",
                 "[Integrators][coefficients][theta]") {
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old), project(phi1_old)};
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(2);
  spaces[0] = spaces[1] = fes.get();
  const Coefficient shared = time_dependent(Glossary::SourceTerm);
  const Coefficient first = time_dependent(Glossary::SourceTerm);
  const Coefficient second = time_dependent(Glossary::SourceTerm);
  REQUIRE(shared.same_function(Coefficient(shared)));
  REQUIRE_FALSE(first.same_function(second));

  const auto make = [&](const Coefficient& source_0, const Coefficient& source_1) {
    return with_theta(new physics::SourceTermIntegrator<VARS2D>(
                          Geometry::Cartesian, kTimeStep, u_old, {}, kNoParameters, {},
                          {Coefficients(source_0), Coefficients(source_1)}),
                      0.5);
  };
  mfem::Vector x(2 * fes->GetTrueVSize());
  x.Randomize(5);

  // Coefficients prepared on the mesh (SLOTH form), then evaluated element by element (MFEM form)
  SlothParBlockNonlinearForm<VARS2D> form_shared(spaces), form_separate(spaces);
  form_shared.AddDomainIntegrator(make(shared, shared));
  form_separate.AddDomainIntegrator(make(first, second));
  mfem::ParBlockNonlinearForm mfem_shared(spaces), mfem_separate(spaces);
  mfem_shared.AddDomainIntegrator(make(shared, shared));
  mfem_separate.AddDomainIntegrator(make(first, second));
  mfem::Vector y_shared(x.Size()), y_separate(x.Size());
  {
    INFO("SLOTH form");
    form_shared.Mult(x, y_shared);
    form_separate.Mult(x, y_separate);
    CHECK(same_up_to_rounding(y_shared, y_separate));
    CHECK(shared.get_time() == kTime);
  }
  {
    INFO("MFEM form");
    mfem_shared.Mult(x, y_shared);
    mfem_separate.Mult(x, y_separate);
    CHECK(same_up_to_rounding(y_shared, y_separate));
    CHECK(shared.get_time() == kTime);
  }
}

TEST_CASE_METHOD(AuxiliarySquare,
                 "Theta-scheme: same residual and Jacobian with the inflow value prepared on the "
                 "boundary",
                 "[Integrators][coefficients][theta]") {
  const std::vector<VARS2D*> no_auxvars;
  const std::vector<mfem::ParGridFunction> no_aux;
  const std::vector<mfem::ParGridFunction> u_old{project(phi0_old)};
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes();
  // Velocity (1, 0.5): inflow on the left side x = 0
  const Coefficient inflow = on_boundary(time_dependent(Glossary::Inflow), kLeft);
  const Coefficients velocity(Coefficient(Glossary::Velocity_X, 1.),
                              Coefficient(Glossary::Velocity_Y, 0.5), inflow);

  for (const double theta : {0.5, 1.}) {
    INFO("theta = " << theta);
    check_same_assembly(
        spaces,
        [&]() {
          return with_theta(new physics::AdvectionBoundaryIntegrator<VARS2D>(
                                Geometry::Cartesian, kTimeStep, u_old, no_aux, kNoParameters,
                                no_auxvars, {velocity}, 0, static_cast<unsigned int>(kLeft)),
                            theta);
        },
        kLeft);
    // Time of the inflow value restored after the assemblies
    CHECK(inflow.get_time() == kTime);
  }
}

// -----------------------------------------------------------------------------
// Other meshes: triangles (values interpolated with the native ordering of the dofs), elements of
// order 2, hexahedra and tetrahedra
// -----------------------------------------------------------------------------
namespace {
/// @brief Unit square or cube with one type of element and H1 elements of order p
struct UnitMesh {
  std::unique_ptr<mfem::H1_FECollection> fec;
  std::unique_ptr<mfem::ParMesh> pmesh;
  std::unique_ptr<mfem::ParFiniteElementSpace> fes;

  UnitMesh(mfem::Mesh mesh, const int order)
      : fec(std::make_unique<mfem::H1_FECollection>(order, mesh.Dimension())) {
    pmesh = std::make_unique<mfem::ParMesh>(MPI_COMM_WORLD, mesh);
    fes = std::make_unique<mfem::ParFiniteElementSpace>(pmesh.get(), fec.get());
  }

  mfem::ParGridFunction project(double (*f)(const mfem::Vector&)) const {
    mfem::ParGridFunction gf(fes.get());
    mfem::FunctionCoefficient c(f);
    gf.ProjectCoefficient(c);
    return gf;
  }
};

/// @brief All the cases of assembly_cases on the mesh m (2D integrators)
void check_assembly_cases(const UnitMesh& m) {
  for (const AssemblyCase& c : assembly_cases()) {
    INFO(c.name);
    const int nb = c.nb_blocks;
    std::vector<mfem::ParGridFunction> u_old{m.project(phi0_old)};
    if (nb == 2) u_old.push_back(m.project(phi1_old));
    mfem::Array<mfem::ParFiniteElementSpace*> spaces(nb);
    for (int b = 0; b < nb; ++b) spaces[b] = m.fes.get();
    check_same_assembly(spaces, [&c, &u_old]() { return c.make(u_old); });
  }
}

using VARS3D = Sloth3D::VARS;

/// @brief Builds a 3D integrator with its coefficients (one Coefficients per block)
template <template <class> class INTEGRATOR>
std::function<SlothNLFormIntegrator<VARS3D>*(const std::vector<mfem::ParGridFunction>&)> maker3d(
    std::vector<Coefficients> coefficients) {
  return [coefficients](const std::vector<mfem::ParGridFunction>& u_old) {
    SlothNLFormIntegrator<VARS3D>* integrator = new INTEGRATOR<VARS3D>(
        Geometry::Cartesian, 0.1, u_old, {}, kNoParameters, {}, coefficients);
    integrator->init();
    return integrator;
  };
}

/// @brief Cases of assembly_cases valid in 3D (no velocity, no coefficient of the coordinates)
void check_assembly_cases_3d(const UnitMesh& m) {
  const Coefficient mobility_phi(Glossary::Mobility, Scheme::Implicit, MobilityPhi());
  const auto diffusivity = [](const Coefficient& d) { return Coefficients(d); };
  struct Case3D {
    std::string name;
    int nb_blocks;
    std::function<SlothNLFormIntegrator<VARS3D>*(const std::vector<mfem::ParGridFunction>&)> make;
  };
  const std::vector<Case3D> cases{
      {"AllenCahn, 1 phase, M(phi)", 1,
       maker3d<physics::AllenCahnIntegrator>({phase_field_coefficients(mobility_phi)})},
      {"Fick, D(u)", 1,
       maker3d<physics::FickIntegrator>(
           {diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityPhi()))})},
      {"Fick, 2 blocks, D(u_0, u_1) explicit", 2,
       maker3d<physics::FickIntegrator>(
           {diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Explicit, MobilityCross())),
            diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityCross()))})},
      {"TimeDerivative, 2 blocks, implicit A(u_b) and B(u_b)", 2,
       maker3d<physics::TimeDerivativeIntegrator>(
           {Coefficients(Coefficient(Glossary::ExplicitTime_A, Scheme::Implicit, H(2.)),
                         Coefficient(Glossary::ExplicitTime_B, Scheme::Implicit, W(5.))),
            Coefficients(Coefficient(Glossary::ExplicitTime_A, Scheme::Implicit, H(3.)),
                         Coefficient(Glossary::ExplicitTime_B, 2.))})},
      {"CahnHilliard, mobility M(phi)", 2,
       maker3d<physics::CahnHilliardIntegrator>(
           {phase_field_coefficients(Coefficient(Glossary::Mobility, 1.)),
            phase_field_coefficients(mobility_phi)})},
      {"SourceTerm, 2 blocks, f(u_0, u_1) implicit and explicit", 2,
       maker3d<physics::SourceTermIntegrator>(
           {Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Implicit, MobilityCross())),
            Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Explicit, MobilityCross()))})},
  };
  for (const Case3D& c : cases) {
    INFO(c.name);
    const int nb = c.nb_blocks;
    std::vector<mfem::ParGridFunction> u_old{m.project(phi0_old)};
    if (nb == 2) u_old.push_back(m.project(phi1_old));
    mfem::Array<mfem::ParFiniteElementSpace*> spaces(nb);
    for (int b = 0; b < nb; ++b) spaces[b] = m.fes.get();
    check_same_assembly_of<VARS3D>(spaces, [&c, &u_old]() { return c.make(u_old); });
  }
}
}  // namespace

TEST_CASE("Integrators: same residual and Jacobian with the coefficients prepared on other "
          "meshes",
          "[Integrators][coefficients][meshes]") {
  SECTION("triangles, P1") {
    check_assembly_cases(
        UnitMesh(mfem::Mesh::MakeCartesian2D(4, 4, mfem::Element::TRIANGLE, true, 1., 1.), 1));
  }
  SECTION("triangles, P2") {
    check_assembly_cases(
        UnitMesh(mfem::Mesh::MakeCartesian2D(4, 4, mfem::Element::TRIANGLE, true, 1., 1.), 2));
  }
  SECTION("quadrangles, Q2") {
    check_assembly_cases(
        UnitMesh(mfem::Mesh::MakeCartesian2D(4, 4, mfem::Element::QUADRILATERAL, true, 1., 1.), 2));
  }
  SECTION("hexahedra, Q1") {
    check_assembly_cases_3d(UnitMesh(
        mfem::Mesh::MakeCartesian3D(3, 3, 3, mfem::Element::HEXAHEDRON, 1., 1., 1.), 1));
  }
  SECTION("tetrahedra, P1") {
    check_assembly_cases_3d(UnitMesh(
        mfem::Mesh::MakeCartesian3D(3, 3, 3, mfem::Element::TETRAHEDRON, 1., 1., 1.), 1));
  }
}
