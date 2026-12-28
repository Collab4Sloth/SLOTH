/**
 * @file test_NLFormIntegrators.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests of the SLOTH nonlinear integrators: Jacobian (AssembleElementGrad)
 *        against finite differences of the residual (AssembleElementVector)
 * @version 0.1
 * @date 2026-10-22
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
#include <catch2/benchmark/catch_benchmark.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <functional>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "Integrators/Physics/ListPhysics.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"
#include "sloth_unit.hpp"

// Mobility laws generated at configure time from Integrators/MobilityCoefficients.json:
//   MobilityPhi   = m0 (1 + phi^2)          (one variable)
//   MobilityCross = m0 phi0 (1 - phi1)      (two phases, monolithic coupling)
//   MobilityDegenerate = m0 phi0 (1 - phi0) (two phases, depends on phi0 only)
//   CoupledEnergy = w0 phi0^2 phi1^2         (free energy coupling two phases)
//   MobilityX = m0 (1 + X phi0 phi1)        (first coordinate only, X)
//   SemiImplicitEnergy = phi0^2 phi1e + phi1^2 phi0e^2  (explicit variables phi0e, phi1e)
//   FirstAuxiliary = a                      (first auxiliary variable)
//   AuxiliaryDensity = a phi^2              (first auxiliary variable a, FirstAuxiliary.hpp)
//   AuxiliaryOnly = a                       (no variable: auxiliary variable only)
//   GrandPotentialTest = omega(eta1, eta2, eta3, mu): grand potential of Aagesen et al. (2018),
//                        three order parameters and one chemical potential (variables)
//   SusceptibilityTest = chi(eta1, eta2, eta3) = -d2 omega / d mu2 (k_alpha != k_beta)
// Variational free energies f(phi, grad phi) (VariationalEnergies.hpp), W = omega phi^2 (1 -
// phi)^2:
//   VariationalDoubleWell   = kappa/2 |grad phi|^2 + W,  kappa = 0.15, omega = 120
//   VariationalKappaPhi     = (k0 + k1 phi)/2 |grad phi|^2 + W
//   VariationalAnisotropic  = 1/2 (W0 (1 + e4 cos 4 theta))^2 |grad phi|^2 + W  (PFHub 3)
//   VariationalTwoPhases    = 1/2 (k11 |grad phi0|^2 + 2 k12 grad phi0 . grad phi1
//                             + k22 |grad phi1|^2) + w0 phi0^2 phi1^2
//   VariationalSemiImplicit = kappa/2 grad phi . grad phie + omega phi^2 (1 - phie)^2,
//                             phie explicit variable
//   VariationalGradientOnly = kappa/2 |grad phi|^2
// Variational relaxation time tau(phi, grad phi) (VariationalEnergies.hpp):
//   VariationalTau = tau0 (1 + e4 cos 4 theta)^2 (1 + a phi^2)   (anisotropic relaxation time)
#include "CoupledEnergy.hpp"
#include "CrackEnergies.hpp"
#include "FirstAuxiliary.hpp"
#include "GrandPotentialTest.hpp"
#include "MobilityCross.hpp"
#include "MobilityDegenerate.hpp"
#include "MobilityPhi.hpp"
#include "MobilityX.hpp"
#include "SemiImplicitEnergy.hpp"
#include "VariationalEnergies.hpp"

using Catch::Matchers::WithinAbs;

namespace {
using VARS2D = Sloth2D::VARS;

/// @brief What an integrator needs to be built (the arguments of every SLOTH integrator)
struct Context {
  double dt = 0.1;
  std::vector<mfem::ParGridFunction> u_old;  // one per block
  std::vector<mfem::ParGridFunction> aux_old;
  Parameters params{std::vector<Parameter>{}};
  std::vector<VARS2D*> auxvars;
};

/// @brief One integrator to test: name, number of blocks, how to build it
struct Case {
  std::string name;
  int nb_blocks;
  std::function<mfem::BlockNonlinearFormIntegrator*(const Context&)> make;
  int boundary = -1;  ///< boundary index (attribute - 1) for a boundary integrator, -1 otherwise
};

// Coefficients depending on the unknown (implicit): the Jacobian then also
// contains the derivatives of the coefficients, which are checked as well.
Coefficients phase_field_coefficients(Coefficient mobility = Coefficient(Glossary::Mobility, 1.)) {
  const double lambda = 0.15, omega = 120.;
  return Coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(omega)),
                      Coefficient(Glossary::Capillary, lambda), mobility,
                      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(lambda)));
}

/// @brief Allen-Cahn coefficients with a mobility defined on the two phases
template <class MOBILITY>
Coefficients two_phase_mobility_coefficients() {
  const double lambda = 0.15;
  return Coefficients(Coefficient(Glossary::FreeEnergy, 0.),
                      Coefficient(Glossary::Capillary, lambda),
                      Coefficient(Glossary::Mobility, Scheme::Implicit, MOBILITY()),
                      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(lambda)));
}

/// @brief Allen-Cahn coefficients with a free energy coupling the two phases
Coefficients coupled_energy_coefficients(double mobility) {
  const double lambda = 0.15;
  return Coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, CoupledEnergy()),
                      Coefficient(Glossary::Capillary, lambda),
                      Coefficient(Glossary::Mobility, mobility),
                      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(lambda)));
}

/// @brief Coefficients of AllenCahn with a variational free energy (no Capillary) and mobility
Coefficients variational_coefficients(Coefficient energy,
                                      Coefficient mobility = Coefficient(Glossary::Mobility, 1.)) {
  return Coefficients(energy, mobility);
}

/// @brief Lame parameters of the linear elasticity (lambda != mu, to distinguish the terms)
Coefficients elasticity_coefficients() {
  return Coefficients(Coefficient(Glossary::LameFirstParameter, 2.),
                      Coefficient(Glossary::ShearModulus, 0.7));
}

template <template <class> class INTEGRATOR>
std::function<mfem::BlockNonlinearFormIntegrator*(const Context&)> maker(
    std::vector<Coefficients> coefficients) {
  return [coefficients](const Context& c) {
    // Through the base class, as OperatorBase::set_nlfi_ptr
    SlothNLFormIntegrator<VARS2D>* integ = new INTEGRATOR<VARS2D>(
        Geometry::Cartesian, c.dt, c.u_old, c.aux_old, c.params, c.auxvars, coefficients);
    integ->init();
    return integ;
  };
}

/// @brief Builds a boundary integrator (extra arguments: block, boundary index)
template <template <class> class INTEGRATOR>
std::function<mfem::BlockNonlinearFormIntegrator*(const Context&)> bdr_maker(
    std::vector<Coefficients> coefficients, unsigned int block, unsigned int bdr) {
  return [coefficients, block, bdr](const Context& c) {
    SlothNLFormIntegrator<VARS2D>* integ =
        new INTEGRATOR<VARS2D>(Geometry::Cartesian, c.dt, c.u_old, c.aux_old, c.params, c.auxvars,
                               coefficients, block, bdr);
    integ->init();
    return integ;
  };
}

/// @brief Builds the integrator of the first variant of a physics that applies (see
/// weak_form::make_integrator), as the factories of the operators do
template <weak_form::PhysicsSystem... Variants>
std::function<mfem::BlockNonlinearFormIntegrator*(const Context&)> variants(
    std::vector<Coefficients> coefficients) {
  return [coefficients](const Context& c) {
    SlothNLFormIntegrator<VARS2D>* integ = weak_form::make_integrator<VARS2D, Variants...>(
        Geometry::Cartesian, c.dt, c.u_old, c.aux_old, c.params, c.auxvars, coefficients);
    integ->init();
    return integ;
  };
}

/// Physics with variants, chosen as by the factories
auto allen_cahn(std::vector<Coefficients> c) {
  return variants<physics::AllenCahnVariational, physics::AllenCahn>(std::move(c));
}
auto cahn_hilliard(std::vector<Coefficients> c) {
  return variants<physics::CahnHilliardVariational, physics::CahnHilliard>(std::move(c));
}
auto relaxation_time(std::vector<Coefficients> c) {
  return variants<physics::RelaxationTimeVariational, physics::RelaxationTime>(std::move(c));
}
auto latent_heat(std::vector<Coefficients> c) {
  return variants<physics::LatentHeatLinear, physics::LatentHeatDissipative>(std::move(c));
}

/// @brief Coefficient attached to one boundary (as given by the user in SLOTH)
Coefficient on_boundary(Coefficient c, int bdr) {
  c.set_bdr_index_coef({bdr});
  return c;
}

// Boundaries used for the boundary integrators (index = attribute - 1) of the
// unit square: right side x = 1, left side x = 0, both of length 1
constexpr int kRight = 1;
constexpr int kLeft = 3;

/// @brief Constant advection velocity v = (vx, vy)
Coefficients velocity(double vx, double vy) {
  return Coefficients(Coefficient(Glossary::Velocity_X, vx), Coefficient(Glossary::Velocity_Y, vy));
}

/// @brief Constant velocity and an inflow value on one boundary
Coefficients velocity_with_inflow(double vx, double vy, double inflow, int bdr) {
  Coefficients c = velocity(vx, vy);
  c.add(on_boundary(Coefficient(Glossary::Inflow, inflow), bdr));
  return c;
}

/// @brief Grand-potential model with three order parameters and one chemical potential (blocks
/// eta1, eta2, eta3, mu): time derivative alone, omega (Glossary::GrandPotential) on block 0
std::function<mfem::BlockNonlinearFormIntegrator*(const Context&)> grand_potential_time_maker() {
  const Coefficients none;
  const std::vector<Coefficients> coefficients{
      Coefficients(Coefficient(Glossary::GrandPotential, Scheme::Implicit, GrandPotentialTest())),
      none, none, none};
  return [coefficients](const Context& c) {
    const Parameters params(Parameter("species_number", 1));
    SlothNLFormIntegrator<VARS2D>* integ = new physics::GrandPotentialTimeIntegrator<VARS2D>(
        Geometry::Cartesian, c.dt, c.u_old, c.aux_old, params, c.auxvars, coefficients);
    integ->init();
    return integ;
  };
}

/// @brief Spatial terms of the grand-potential model with AllenCahn on the four blocks: omega,
/// kappa and L for the order parameters; FreeEnergy 0, Capillary 1 and mobility chi(eta) for mu
std::vector<Coefficients> grand_potential_allen_cahn_coefficients() {
  const Coefficients eta(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, GrandPotentialTest()),
                         Coefficient(Glossary::Capillary, 0.15),
                         Coefficient(Glossary::Mobility, 1.));
  const Coefficients mu(Coefficient(Glossary::FreeEnergy, 0.), Coefficient(Glossary::Capillary, 1.),
                        Coefficient(Glossary::Mobility, Scheme::Implicit, SusceptibilityTest()));
  return {eta, eta, eta, mu};
}

std::vector<Case> all_cases() {
  const Coefficients none;
  return {
      {"TimeDerivative", 1, maker<physics::TimeDerivativeIntegrator>({none})},
      {"SplitTimeDerivative", 2, maker<physics::SplitTimeDerivativeIntegrator>({none, none})},
      // Two concentrations and two chemical potentials (c0, c1, mu0, mu1)
      {"SplitTimeDerivative, 2 concentrations", 4,
       maker<physics::SplitTimeDerivativeIntegrator>({none, none, none, none})},
      {"AllenCahn", 1, allen_cahn({phase_field_coefficients()})},
      {"AllenCahn, mobility M(phi)", 1,
       allen_cahn({phase_field_coefficients(
           Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))})},
      // Two phases solved together, mobility depending on both: the Jacobian
      // gets dM/dphi_j in every block (b, j). Constant free energy, so that
      // only the mobility couples the blocks.
      {"AllenCahn, 2 phases, mobility M(phi0, phi1)", 2,
       allen_cahn({two_phase_mobility_coefficients<MobilityCross>(),
                   two_phase_mobility_coefficients<MobilityCross>()})},
      // Defined on the two phases but depending on phi0 only: dM/dphi1 = 0
      {"AllenCahn, 2 phases, mobility M(phi0) = phi0 (1 - phi0)", 2,
       allen_cahn({two_phase_mobility_coefficients<MobilityDegenerate>(),
                   two_phase_mobility_coefficients<MobilityDegenerate>()})},
      // Free energy coupling the two phases, different mobilities: the off-diagonal
      // block (b, j) is M_b d2W/dphi_b dphi_j (mobility of the row block)
      {"AllenCahn, 2 phases, coupled energy, mobilities 1 and 3", 2,
       allen_cahn({coupled_energy_coefficients(1.), coupled_energy_coefficients(3.)})},
      // W and H(phi_b) of one variable on each phase: each block uses its own phase
      {"AllenCahn, 2 phases, W(phi_b) and M = H(phi_b) per phase", 2,
       allen_cahn(
           {phase_field_coefficients(Coefficient(Glossary::Mobility, Scheme::Implicit, H(2.))),
            phase_field_coefficients(Coefficient(Glossary::Mobility, Scheme::Implicit, H(2.)))})},
      // Variational free energy f(u, grad u): the Jacobian gets the second derivatives of f with
      // respect to the variables and to the components of their gradients
      {"AllenCahn variational, isotropic energy", 1,
       allen_cahn({variational_coefficients(
           Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalDoubleWell()))})},
      {"AllenCahn variational, kappa(phi) and M(phi)", 1,
       allen_cahn({variational_coefficients(
           Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalKappaPhi()),
           Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))})},
      {"AllenCahn variational, anisotropic energy", 1,
       allen_cahn({variational_coefficients(
           Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalAnisotropic()))})},
      // Energy of the first block used for the two blocks, cross gradient term, mobility
      // depending on the two phases
      {"AllenCahn variational, 2 phases, cross gradient term and M(phi0, phi1)", 2,
       allen_cahn({variational_coefficients(
                       Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalTwoPhases()),
                       Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross())),
                   variational_coefficients(
                       Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalTwoPhases()),
                       Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross()))})},
      // Explicit energy (u_old): no contribution to the Jacobian
      {"AllenCahn variational, explicit energy and M(phi)", 1,
       allen_cahn({variational_coefficients(
           Coefficient(Glossary::FreeEnergy, Scheme::Explicit, VariationalDoubleWell()),
           Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))})},
      // Semi-implicit energy: derivatives with respect to u, explicit variables u_old
      {"AllenCahn variational, semi-implicit energy", 1,
       allen_cahn({variational_coefficients(
           Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit, VariationalSemiImplicit()))})},
      {"CahnHilliard", 2, cahn_hilliard({phase_field_coefficients(), phase_field_coefficients()})},
      // Mobility depending on phi (block 1 = equation of mu), e.g. a degenerate mobility
      {"CahnHilliard, mobility M(phi)", 2,
       cahn_hilliard({phase_field_coefficients(),
                      phase_field_coefficients(
                          Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))})},
      // Variational free energy f(phi, grad phi) of block 0 (phi), no Capillary
      {"CahnHilliard variational, isotropic energy", 2,
       cahn_hilliard({variational_coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit,
                                                           VariationalDoubleWell())),
                      variational_coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit,
                                                           VariationalDoubleWell()))})},
      {"CahnHilliard variational, kappa(phi) and M(phi)", 2,
       cahn_hilliard(
           {variational_coefficients(
                Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalKappaPhi())),
            variational_coefficients(
                Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalKappaPhi()),
                Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))})},
      {"CahnHilliard variational, anisotropic energy", 2,
       cahn_hilliard({variational_coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit,
                                                           VariationalAnisotropic())),
                      variational_coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit,
                                                           VariationalAnisotropic()))})},
      {"CahnHilliard variational, explicit energy", 2,
       cahn_hilliard({variational_coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Explicit,
                                                           VariationalKappaPhi())),
                      variational_coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Explicit,
                                                           VariationalKappaPhi()))})},
      // Two concentrations (c0, c1, mu0, mu1): energy of the two concentrations with a cross
      // gradient term, mobilities of mu0 and mu1 depending on c0 and c1
      {"CahnHilliard variational, 2 concentrations, cross gradient term and M(c0, c1)", 4,
       cahn_hilliard(
           {variational_coefficients(
                Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalTwoPhases())),
            variational_coefficients(
                Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalTwoPhases())),
            variational_coefficients(
                Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalTwoPhases()),
                Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross())),
            variational_coefficients(
                Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalTwoPhases()),
                Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross()))})},
      {"Fick", 1,
       maker<physics::FickIntegrator>(
           {Coefficients(Coefficient(Glossary::Diffusivity, Scheme::Implicit, H(2.)))})},
      // D = H(u_b) of one variable on each block: each block uses its own unknown
      {"Fick, 2 blocks, D = H(u_b) per block", 2,
       maker<physics::FickIntegrator>(
           {Coefficients(Coefficient(Glossary::Diffusivity, Scheme::Implicit, H(2.))),
            Coefficients(Coefficient(Glossary::Diffusivity, Scheme::Implicit, H(2.)))})},
      {"Fourier", 1,
       maker<physics::FourierIntegrator>(
           {Coefficients(Coefficient(Glossary::Conductivity, Scheme::Implicit, H(3.)))})},
      // Time-derivative integrators: the unknown is k = du/dt, implicit coefficients
      // are evaluated at the end of the step u = u_old + dt k (Jacobian: d/dk = dt d/du)
      {"HeatTimeDerivative, explicit Cp(T)", 1,
       maker<physics::HeatTimeIntegrator>(
           {Coefficients(Coefficient(Glossary::Concentration, 2.),
                         Coefficient(Glossary::Cp, Scheme::Explicit, W(5.)))})},
      {"HeatTimeDerivative, implicit rho(T) and Cp(T)", 1,
       maker<physics::HeatTimeIntegrator>(
           {Coefficients(Coefficient(Glossary::Concentration, Scheme::Implicit, H(2.)),
                         Coefficient(Glossary::Cp, Scheme::Implicit, W(5.)))})},
      {"MassTimeDerivative, implicit chi(mu)", 1,
       maker<physics::MassTimeIntegrator>(
           {Coefficients(Coefficient(Glossary::Susceptibility, Scheme::Implicit, H(2.)))})},
      {"MassTimeDerivative, no susceptibility (chi = 1)", 1,
       maker<physics::MassTimeIntegrator>({none})},
      {"TimeDerivative, 2 blocks, implicit A(u_b) and B(u_b)", 2,
       maker<physics::TimeDerivativeIntegrator>(
           {Coefficients(Coefficient(Glossary::ExplicitTime_A, Scheme::Implicit, H(2.)),
                         Coefficient(Glossary::ExplicitTime_B, Scheme::Implicit, W(5.))),
            Coefficients(Coefficient(Glossary::ExplicitTime_A, Scheme::Implicit, H(3.)),
                         Coefficient(Glossary::ExplicitTime_B, 2.))})},
      // Relaxation time: function of phi, anisotropic tau(n) depending on the gradient (PFHub 3)
      {"RelaxationTimeDerivative, implicit tau(phi)", 1,
       relaxation_time(
           {Coefficients(Coefficient(Glossary::RelaxationTime, Scheme::Implicit, H(2.)))})},
      {"RelaxationTimeDerivative, implicit variational tau(phi, grad phi)", 1,
       relaxation_time({Coefficients(
           Coefficient(Glossary::RelaxationTime, Scheme::Implicit, VariationalTau()))})},
      {"RelaxationTimeDerivative, explicit variational tau(phi, grad phi)", 1,
       relaxation_time({Coefficients(
           Coefficient(Glossary::RelaxationTime, Scheme::Explicit, VariationalTau()))})},
      {"SplitTimeDerivative, implicit A(phi)", 2,
       maker<physics::SplitTimeDerivativeIntegrator>(
           {none, Coefficients(Coefficient(Glossary::ExplicitTime_A, Scheme::Implicit, H(2.)))})},
      {"SourceTerm", 1,
       maker<physics::SourceTermIntegrator>(
           {Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Implicit, W(4.)))})},
      {"SourceTerm, 2 blocks, H(u_b) per block", 2,
       maker<physics::SourceTermIntegrator>(
           {Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Implicit, H(4.))),
            Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Implicit, H(4.)))})},
      {"SplitAllenCahn", 2,
       maker<physics::SplitAllenCahnIntegrator>(
           {phase_field_coefficients(), phase_field_coefficients()})},
      // Linear elasticity: one block per displacement component, lambda and mu
      // depending on nothing (constant) and the Jacobian couples the two blocks
      {"LinearElasticity", 2,
       maker<physics::LinearElasticityIntegrator>(
           {elasticity_coefficients(), elasticity_coefficients()})},
      // Boundary integrators, on the right side
      {"Robin (a(u), b constant)", 1,
       bdr_maker<physics::RobinIntegrator>(
           {Coefficients(
               on_boundary(Coefficient(Glossary::Robin_a, Scheme::Implicit, H(2.)), kRight),
               on_boundary(Coefficient(Glossary::Robin_b, 3.), kRight))},
           0, kRight),
       kRight},
      {"Neumann (constant flux)", 1,
       bdr_maker<physics::NeumannIntegrator>(
           {Coefficients(on_boundary(Coefficient(Glossary::Neumann, 2.), kRight))}, 0, kRight),
       kRight},
      // Advection with a constant velocity v = (1, 0.5)
      {"Advection", 1, maker<physics::AdvectionIntegrator>({velocity(1., 0.5)})},
      {"SplitAdvection", 2, maker<physics::SplitAdvectionIntegrator>({velocity(1., 0.5), none})},
      {"AdvectionBoundary, outflow (v.n > 0)", 1,
       bdr_maker<physics::AdvectionBoundaryIntegrator>({velocity_with_inflow(1., 0.5, 3., kRight)},
                                                       0, kRight),
       kRight},
      {"AdvectionBoundary, inflow (v.n < 0)", 1,
       bdr_maker<physics::AdvectionBoundaryIntegrator>({velocity_with_inflow(1., 0.5, 3., kLeft)},
                                                       0, kLeft),
       kLeft},
      {"AdvectionBoundaryCH, outflow", 2,
       bdr_maker<physics::AdvectionBoundaryCHIntegrator>(
           {velocity_with_inflow(1., 0.5, 3., kRight), none}, 0, kRight),
       kRight},
      // Grand-potential model (eta1, eta2, eta3, mu)
      {"GrandPotentialTimeDerivative, 3 order parameters + 1 species", 4,
       grand_potential_time_maker()},
      {"AllenCahn, grand potential (3 order parameters + mu)", 4,
       allen_cahn(grand_potential_allen_cahn_coefficients())},
  };
}

/**
 * @brief Checks the Jacobian of a nonlinear form at x against centred finite
 * differences of its residual, in a random direction v:
 *   J(x) v  ~  (F(x + h v) - F(x - h v)) / 2h.
 * The error of the finite difference is O(h^2): with h = 1e-6 and a tolerance
 * of 1e-5 relative to max |J v|, a wrong term of the Jacobian is detected.
 */
void check_gradient(mfem::ParBlockNonlinearForm& form, const mfem::Vector& x) {
  const double h = 1.e-6;
  mfem::Vector v(x.Size());
  v.Randomize(11);
  mfem::Vector xp(x), xm(x), fp(x.Size()), fm(x.Size()), fd(x.Size()), jv(x.Size());
  xp.Add(h, v);
  xm.Add(-h, v);
  form.Mult(xp, fp);
  form.Mult(xm, fm);
  subtract(0.5 / h, fp, fm, fd);
  form.GetGradient(x).Mult(v, jv);

  // Scale of the problem (all ranks)
  double local_max = jv.Normlinf(), scale = 0.;
  MPI_Allreduce(&local_max, &scale, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  // Zero Jacobian (e.g. Neumann with a constant flux): the residual must not
  // depend on x either
  const double tol = scale > 0. ? 1.e-5 * scale : 1.e-8;
  jv.HostRead();
  fd.HostRead();
  for (int r = 0; r < x.Size(); ++r) {
    CAPTURE(r);
    CHECK_THAT(jv(r), WithinAbs(fd(r), tol));
  }
}

double phi_old(const mfem::Vector& p) {
  return 0.5 + 0.2 * std::sin(3. * p[0]) * std::cos(2. * p[1]);
}
}  // namespace

TEST_CASE_METHOD(sloth_unit::UnitSquare, "NLFormIntegrators: Jacobian matches the residual",
                 "[Integrators][derivatives]") {
  const Case c = GENERATE(Catch::Generators::from_range(all_cases()));
  INFO(c.name);

  Context ctx;
  for (int i = 0; i < c.nb_blocks; ++i) ctx.u_old.push_back(project(phi_old));

  mfem::Array<mfem::ParFiniteElementSpace*> spaces(c.nb_blocks);
  for (int i = 0; i < c.nb_blocks; ++i) spaces[i] = fes.get();
  mfem::ParBlockNonlinearForm form(spaces);
  mfem::Array<int> marker(pmesh->bdr_attributes.Max());  // must outlive the form
  marker = 0;
  if (c.boundary < 0) {
    form.AddDomainIntegrator(c.make(ctx));
  } else {
    marker[c.boundary] = 1;
    form.AddBoundaryIntegrator(c.make(ctx), marker);
  }

  // Evaluation point: values in [0.2, 0.8] (inside the wells of W, away from 0 and 1)
  mfem::Vector x(c.nb_blocks * fes->GetTrueVSize());
  x.Randomize(5);
  x *= 0.6;
  x += 0.2;
  check_gradient(form, x);
}

// Pairs (row, variable) such that the row holds d(variable)/dt, read by the explicit schemes of
// the split systems: the row mu_i (block n + i) holds dc_i/dt (block i). The other time
// derivatives declare no pair.
TEST_CASE_METHOD(sloth_unit::UnitSquare, "SplitTimeDerivative: time derivative map",
                 "[Integrators]") {
  using Map = std::vector<std::pair<int, int>>;
  const auto context = [&](const int nb_blocks) {
    Context ctx;
    for (int i = 0; i < nb_blocks; ++i) ctx.u_old.push_back(project(phi_old));
    return ctx;
  };
  const auto split_map = [&](const int nb_blocks) {
    const Context c = context(nb_blocks);
    const std::vector<Coefficients> none(static_cast<std::size_t>(nb_blocks));
    const physics::SplitTimeDerivativeIntegrator<VARS2D> integ(
        Geometry::Cartesian, c.dt, c.u_old, c.aux_old, c.params, c.auxvars, none);
    return integ.time_derivative_map();
  };

  SECTION("one concentration (c, mu)") {
    const Map expected{{1, 0}};
    CHECK(split_map(2) == expected);
  }
  SECTION("two concentrations (c0, c1, mu0, mu1)") {
    const Map expected{{2, 0}, {3, 1}};
    CHECK(split_map(4) == expected);
  }
  SECTION("TimeDerivative: no pair") {
    const Context c = context(1);
    const std::vector<Coefficients> none(1);
    const physics::TimeDerivativeIntegrator<VARS2D> integ(Geometry::Cartesian, c.dt, c.u_old,
                                                          c.aux_old, c.params, c.auxvars, none);
    CHECK(integ.time_derivative_map().empty());
  }
}

/// @brief Sum of the entries of a true-dof vector over all the ranks
double global_sum(const mfem::Vector& v) {
  double local = v.Sum(), global = 0.;
  MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return global;
}

// BDF2 (history u^n, u^{n-1}, a, b): rho* = a rho(u^n) - b rho(u^{n-1}) replaces rho(u_old).
// With a - b = 1 and u^n = u_old, u^{n-1} = u_old, or with b = 0 and u^n = u_old, rho* =
// rho(u_old): the residual is the one of implicit Euler, also at a second evaluation point (rho* is
// kept for the step, the tables of the element are those of the assembly).
TEST_CASE_METHOD(sloth_unit::UnitSquare, "GrandPotentialTime: previous state of BDF2",
                 "[Integrators]") {
  constexpr int nb = 4;
  const Coefficients none;
  const std::vector<Coefficients> coefficients{
      Coefficients(Coefficient(Glossary::GrandPotential, Scheme::Implicit, GrandPotentialTest())),
      none, none, none};
  const Parameters params(Parameter("species_number", 1));
  const double dt = 0.1;
  std::vector<mfem::ParGridFunction> u_old;
  for (int i = 0; i < nb; ++i) u_old.push_back(project(phi_old));
  std::vector<mfem::ParGridFunction> other;
  for (int i = 0; i < nb; ++i) {
    other.push_back(project([](const mfem::Vector& p) { return 0.3 + 0.2 * p[0] * p[1]; }));
  }
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(nb);
  for (int i = 0; i < nb; ++i) spaces[i] = fes.get();
  // Form with the history (u_n, u_nm1, a, b), or of implicit Euler without u_n
  const auto make_form = [&](const std::vector<mfem::ParGridFunction>* u_n,
                             const std::vector<mfem::ParGridFunction>* u_nm1, const double a,
                             const double b) {
    auto* integ = new physics::GrandPotentialTimeIntegrator<VARS2D>(Geometry::Cartesian, dt, u_old,
                                                                    {}, params, {}, coefficients);
    if (u_n != nullptr) integ->set_multistep_history(*u_n, *u_nm1, a, b);
    integ->init();
    auto form = std::make_unique<mfem::ParBlockNonlinearForm>(spaces);
    form->AddDomainIntegrator(integ);
    return form;
  };
  auto euler = make_form(nullptr, nullptr, 1., 0.);
  auto bdf2 = GENERATE(0, 1) == 0 ? make_form(&u_old, &u_old, 4. / 3., 1. / 3.)
                                  : make_form(&u_old, &other, 1., 0.);

  for (const int seed : {5, 7}) {
    mfem::Vector x(nb * fes->GetTrueVSize());
    x.Randomize(seed);
    x *= 0.6;
    x += 0.2;
    mfem::Vector y_euler(x.Size()), y_bdf2(x.Size());
    euler->Mult(x, y_euler);
    bdf2->Mult(x, y_bdf2);
    for (int r = 0; r < x.Size(); ++r) {
      CAPTURE(seed, r);
      CHECK_THAT(y_bdf2(r), Catch::Matchers::WithinAbs(y_euler(r), 1.e-10 * y_euler.Normlinf()));
    }
  }
  mfem::Vector x(nb * fes->GetTrueVSize());
  x.Randomize(9);
  x *= 0.6;
  x += 0.2;
  check_gradient(*bdf2, x);
}

TEST_CASE_METHOD(sloth_unit::UnitSquare, "Neumann: residual = - integral of g", "[Integrators]") {
  // The shape functions sum to 1: sum_i F_i = - int_right g = - g (length 1)
  const double g = 2.;
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes.get();
  mfem::ParBlockNonlinearForm form(spaces);
  mfem::Array<int> marker(pmesh->bdr_attributes.Max());
  marker = 0;
  marker[kRight] = 1;
  form.AddBoundaryIntegrator(
      bdr_maker<physics::NeumannIntegrator>(
          {Coefficients(on_boundary(Coefficient(Glossary::Neumann, g), kRight))}, 0, kRight)(ctx),
      marker);

  mfem::Vector x(fes->GetTrueVSize()), y(fes->GetTrueVSize());
  x = 0.5;
  form.Mult(x, y);
  CHECK_THAT(global_sum(y), Catch::Matchers::WithinRel(-g, 1.e-12));
}

// Residual (a(u) u - b(u)), Jacobian a + a'(u) u - b'(u), with a and b
// depending on the unknown.
TEST_CASE_METHOD(sloth_unit::UnitSquare, "Robin: Jacobian with b(u)",
                 "[Integrators][derivatives]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes.get();
  mfem::ParBlockNonlinearForm form(spaces);
  mfem::Array<int> marker(pmesh->bdr_attributes.Max());
  marker = 0;
  marker[kRight] = 1;
  form.AddBoundaryIntegrator(
      bdr_maker<physics::RobinIntegrator>(
          {Coefficients(
              on_boundary(Coefficient(Glossary::Robin_a, 1.), kRight),
              on_boundary(Coefficient(Glossary::Robin_b, Scheme::Implicit, W(3.)), kRight))},
          0, kRight)(ctx),
      marker);

  mfem::Vector x(fes->GetTrueVSize());
  x.Randomize(5);
  x *= 0.6;
  x += 0.2;
  check_gradient(form, x);
}

// =============================================================================
// Integrators with auxiliary variables (melting, latent heat)
// =============================================================================
// The auxiliary variables are SLOTH Variables, recognised by their additional
// information ("T", "phi"). Their grid functions must live on the same mesh as
// the tested form: everything is built on the mesh of a SpatialDiscretization.
namespace {
using SPA2D = Sloth2D::SPA;
using BCS2D = Sloth2D::BCS;
using VAR2D = Sloth2D::VAR;

struct SlothSquare {
  std::unique_ptr<SPA2D> spatial;
  std::unique_ptr<BCS2D> bcs;  // Neumann everywhere

  SlothSquare() {
    spatial =
        std::make_unique<SPA2D>("InlineSquareWithQuadrangles", 1, 0, std::make_tuple(4, 4, 1., 1.));
    auto neumann = {Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                    Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann")};
    bcs = std::make_unique<BCS2D>(spatial.get(), neumann);
  }
  mfem::ParFiniteElementSpace* fes() const { return spatial->get_finite_element_space(); }

  mfem::ParGridFunction project(const std::function<double(const mfem::Vector&)>& f) const {
    mfem::ParGridFunction gf(fes());
    mfem::FunctionCoefficient c(f);
    gf.ProjectCoefficient(c);
    return gf;
  }

  /// @brief Auxiliary variable with its additional information (e.g. "T")
  VARS2D aux_variable(const std::string& name, const std::string& info, GlossaryQuantity qty,
                      std::function<double(const mfem::Vector&, double)> f) const {
    auto v = VAR2D(spatial.get(), *bcs, name, qty, 2, AnalyticalFunctions<DIM2>(f));
    v.set_additional_information(info);
    return VARS2D(v);
  }
  static constexpr int DIM2 = 2;

  /// @brief Auxiliary variable with several additional informations (e.g. {"U", "mu"})
  VARS2D aux_variable(const std::string& name, const std::vector<std::string>& infos,
                      GlossaryQuantity qty,
                      std::function<double(const mfem::Vector&, double)> f) const {
    auto v = VAR2D(spatial.get(), *bcs, name, qty, 2, AnalyticalFunctions<DIM2>(f));
    for (const auto& info : infos) v.set_additional_information(info);
    return VARS2D(v);
  }

  /// @brief Random point in [0.2, 0.8] (one block)
  mfem::Vector random_point() const {
    mfem::Vector x(fes()->GetTrueVSize());
    x.Randomize(5);
    x *= 0.6;
    x += 0.2;
    return x;
  }
};

/// @brief One-block form with one domain integrator, on the given space
std::unique_ptr<mfem::ParBlockNonlinearForm> one_block_form(mfem::ParFiniteElementSpace* fes,
                                                            mfem::BlockNonlinearFormIntegrator* i) {
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes;
  auto form = std::make_unique<mfem::ParBlockNonlinearForm>(spaces);
  form->AddDomainIntegrator(i);
  return form;
}

Coefficients melting_coefficients(Coefficient mobility) {
  return Coefficients(mobility,
                      Coefficient(Glossary::InterpolationFunction, Scheme::Implicit, H()));
}
}  // namespace

TEST_CASE_METHOD(SlothSquare, "MeltingConstant: Jacobian", "[Integrators][derivatives]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  ctx.params = Parameters(Parameter("melting_factor", 2.));
  auto form =
      one_block_form(fes(), maker<physics::MeltingConstantIntegrator>(
                                {melting_coefficients(Coefficient(Glossary::Mobility, 3.))})(ctx));
  check_gradient(*form, random_point());
}

TEST_CASE_METHOD(SlothSquare, "MeltingTemperature: Jacobian", "[Integrators][derivatives]") {
  // T = 1000 + 200 x: melting (T > 1100) on half of the domain
  auto temperature =
      aux_variable("T", "T", Glossary::Temperature,
                   [](const mfem::Vector& p, double) { return 1000. + 200. * p[0]; });
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  ctx.auxvars = {&temperature};
  ctx.aux_old = {temperature.getVariables()[0].get_gf()};
  ctx.params =
      Parameters(Parameter("melting_temperature", 1100.), Parameter("melting_enthalpy", 5.));
  auto form =
      one_block_form(fes(), maker<physics::MeltingTemperatureIntegrator>(
                                {melting_coefficients(Coefficient(Glossary::Mobility, 3.))})(ctx));
  check_gradient(*form, random_point());
}

// CALPHAD outputs of the phases LIQUID (primary) and FCC_A1 (secondary): driving forces "dgm"
// (zero for x <= 1/2 for the liquid: no phase change there) and nuclei "nucleus". The auxiliary
// variables are given in an order different from the order of their declaration.
TEST_CASE_METHOD(SlothSquare, "MeltingCalphad: Jacobian", "[Integrators][derivatives]") {
  const auto phase_variable = [this](const std::string& phase, const std::string& symbol,
                                     std::function<double(const mfem::Vector&, double)> f) {
    return aux_variable(phase + "_" + symbol, std::vector<std::string>{phase, symbol},
                        Glossary::Default, f);
  };
  auto nucleus_fcc = phase_variable(
      "FCC_A1", "nucleus", [](const mfem::Vector& p, double) { return 0.02 * (1. - p[0]); });
  auto dgm_liquid = phase_variable("LIQUID", "dgm", [](const mfem::Vector& p, double) {
    return p[0] > 0.5 ? 300. * (p[0] - 0.5) : 0.;
  });
  auto nucleus_liquid = phase_variable(
      "LIQUID", "nucleus", [](const mfem::Vector& p, double) { return 0.01 * p[0] * p[1]; });
  auto dgm_fcc = phase_variable("FCC_A1", "dgm",
                                [](const mfem::Vector& p, double) { return -100. + 50. * p[1]; });
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  ctx.auxvars = {&nucleus_fcc, &dgm_liquid, &nucleus_liquid, &dgm_fcc};
  ctx.aux_old = {nucleus_fcc.getVariables()[0].get_gf(), dgm_liquid.getVariables()[0].get_gf(),
                 nucleus_liquid.getVariables()[0].get_gf(), dgm_fcc.getVariables()[0].get_gf()};
  ctx.params =
      Parameters(Parameter("melting_factor", 2.), Parameter("primary_phase", std::string("LIQUID")),
                 Parameter("secondary_phase", std::string("FCC_A1")));
  SECTION("constant M") {
    auto form = one_block_form(
        fes(), maker<physics::MeltingCalphadIntegrator>(
                   {melting_coefficients(Coefficient(Glossary::Mobility, 3.))})(ctx));
    check_gradient(*form, random_point());
  }
  SECTION("M(u)") {
    auto form = one_block_form(
        fes(), maker<physics::MeltingCalphadIntegrator>({melting_coefficients(
                   Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))})(ctx));
    check_gradient(*form, random_point());
  }
}

TEST_CASE_METHOD(SlothSquare, "LatentHeat: residual and Jacobian", "[Integrators][derivatives]") {
  // phi - phi_old = c everywhere: residual = - ((c / dt)^2 / M) psi
  const double c = 0.3, dt = 0.1, M = 2.;
  auto phi = aux_variable("phi", "phi", Glossary::PhaseField,
                          [](const mfem::Vector& p, double) { return 0.4 + 0.1 * p[0]; });
  Context ctx;
  ctx.dt = dt;
  ctx.u_old.push_back(project(phi_old));
  ctx.auxvars = {&phi};
  ctx.aux_old = {project([c](const mfem::Vector& p) { return 0.4 + 0.1 * p[0] - c; })};
  auto form =
      one_block_form(fes(), latent_heat({Coefficients(Coefficient(Glossary::Mobility, M))})(ctx));

  const mfem::Vector x = random_point();
  SECTION("residual: sum = - (c / dt)^2 / M over the unit square") {
    mfem::Vector y(x.Size());
    form->Mult(x, y);
    CHECK_THAT(global_sum(y), Catch::Matchers::WithinRel(-(c / dt) * (c / dt) / M, 1.e-10));
  }
  SECTION("Jacobian: zero (the residual does not depend on the unknown)") {
    check_gradient(*form, x);
  }
}

// Phase-change source: [rho(u, eta^{n+1}) - rho(u, eta^n)] / dt psi, eta auxiliary variable
TEST_CASE_METHOD(SlothSquare, "PhaseChangeSource: residual and Jacobian",
                 "[Integrators][derivatives]") {
  // eta - eta_old = c everywhere
  const double c = 0.3, dt = 0.1;
  auto eta = aux_variable("eta", "eta", Glossary::PhaseField,
                          [](const mfem::Vector& p, double) { return 0.4 + 0.1 * p[0]; });
  Context ctx;
  ctx.dt = dt;
  ctx.u_old.push_back(project(phi_old));
  ctx.auxvars = {&eta};
  ctx.aux_old = {project([c](const mfem::Vector& p) { return 0.4 + 0.1 * p[0] - c; })};
  const mfem::Vector x = random_point();
  SECTION("rho = eta: sum of the residual = c / dt over the unit square") {
    auto form =
        one_block_form(fes(), maker<physics::PhaseChangeSourceIntegrator>({Coefficients(Coefficient(
                                  Glossary::Density, Scheme::Implicit, FirstAuxiliary()))})(ctx));
    mfem::Vector y(x.Size());
    form->Mult(x, y);
    CHECK_THAT(global_sum(y), Catch::Matchers::WithinRel(c / dt, 1.e-10));
    check_gradient(*form, x);
  }
  SECTION("rho = eta without variable: same residual, zero Jacobian") {
    auto form =
        one_block_form(fes(), maker<physics::PhaseChangeSourceIntegrator>({Coefficients(Coefficient(
                                  Glossary::Density, Scheme::Implicit, AuxiliaryOnly()))})(ctx));
    mfem::Vector y(x.Size());
    form->Mult(x, y);
    CHECK_THAT(global_sum(y), Catch::Matchers::WithinRel(c / dt, 1.e-10));
    check_gradient(*form, x);
  }
  SECTION("implicit rho(u, eta) = eta u^2: Jacobian (eta^{n+1} - eta^n) 2 u / dt") {
    auto form =
        one_block_form(fes(), maker<physics::PhaseChangeSourceIntegrator>({Coefficients(Coefficient(
                                  Glossary::Density, Scheme::Implicit, AuxiliaryDensity()))})(ctx));
    check_gradient(*form, x);
  }
}

// Linear form (LatentHeat coefficient L): residual = - L dphi/dt psi = - L (c / dt) psi,
// Jacobian - L'(u) dphi/dt psi_j psi for L depending on the unknown.
TEST_CASE_METHOD(SlothSquare, "LatentHeat: linear form L dphi/dt", "[Integrators][derivatives]") {
  const double c = 0.3, dt = 0.1, L = 0.5;
  auto phi = aux_variable("phi", "phi", Glossary::PhaseField,
                          [](const mfem::Vector& p, double) { return 0.4 + 0.1 * p[0]; });
  Context ctx;
  ctx.dt = dt;
  ctx.u_old.push_back(project(phi_old));
  ctx.auxvars = {&phi};
  ctx.aux_old = {project([c](const mfem::Vector& p) { return 0.4 + 0.1 * p[0] - c; })};
  const mfem::Vector x = random_point();
  SECTION("constant L: sum of the residual = - L c / dt over the unit square") {
    auto form = one_block_form(
        fes(), latent_heat({Coefficients(Coefficient(Glossary::LatentHeat, L))})(ctx));
    mfem::Vector y(x.Size());
    form->Mult(x, y);
    CHECK_THAT(global_sum(y), Catch::Matchers::WithinRel(-L * c / dt, 1.e-10));
    check_gradient(*form, x);
  }
  SECTION("implicit L(u): Jacobian with the derivative of L") {
    auto form =
        one_block_form(fes(), latent_heat({Coefficients(Coefficient(
                                  Glossary::LatentHeat, Scheme::Implicit, MobilityPhi()))})(ctx));
    check_gradient(*form, x);
  }
}

// Residual M(u) alpha h'(phi), Jacobian M alpha h''(phi) + M'(u) alpha h'(phi).
// The second term comes from the mobility depending on u.
TEST_CASE_METHOD(SlothSquare, "MeltingConstant: Jacobian with M(u)", "[Integrators][derivatives]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  auto form = one_block_form(
      fes(), maker<physics::MeltingConstantIntegrator>({melting_coefficients(
                 Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))})(ctx));
  check_gradient(*form, random_point());
}

// =============================================================================
// Mass diffusion flux
//   residual: (sum_i M_i grad mu_i + D (grad u - grad u_old), grad psi)
// Physical flux M_i grad mu_i (mu_i, M_i: auxiliary variables [element, "mu"],
// [element, "inter_mob"]) and a stabilisation term D grad(u - u_old), which
// vanishes when u no longer changes over the time step.
// =============================================================================
namespace {
struct MassFluxSetup : SlothSquare {
  VARS2D mu = aux_variable("mu_U", std::vector<std::string>{"U", "mu"}, Glossary::ChemicalPotential,
                           [](const mfem::Vector& p, double) { return p[0]; });  // mu = x
  VARS2D mob = aux_variable("M_U", std::vector<std::string>{"U", "inter_mob"},
                            Glossary::InterDiffusionMobility,
                            [](const mfem::Vector&, double) { return 2.; });  // M = 2

  std::unique_ptr<mfem::ParBlockNonlinearForm> form(Coefficient diffusivity, Context& ctx) {
    ctx.u_old.push_back(project(phi_old));
    ctx.auxvars = {&mu, &mob};
    ctx.aux_old = {mu.getVariables()[0].get_gf(), mob.getVariables()[0].get_gf()};
    return one_block_form(
        fes(), maker<physics::MassDiffusionFluxIntegrator>({Coefficients(diffusivity)})(ctx));
  }
};
}  // namespace

TEST_CASE_METHOD(MassFluxSetup, "MassDiffusionFlux: residual and Jacobian",
                 "[Integrators][derivatives]") {
  Context ctx;
  auto f = form(Coefficient(Glossary::Diffusivity, 1.), ctx);

  SECTION("Jacobian") { check_gradient(*f, random_point()); }

  SECTION("residual at u = u_old: no stabilisation, physical flux M grad(mu) = (2, 0)") {
    // sum_i X_i F_i = (flux, grad x) = 2 over the unit square, X = interpolant of x
    mfem::Vector u_old, y(fes()->GetTrueVSize()), X;
    ctx.u_old[0].GetTrueDofs(u_old);
    f->Mult(u_old, y);
    project([](const mfem::Vector& p) { return p[0]; }).GetTrueDofs(X);
    CHECK_THAT(mfem::InnerProduct(MPI_COMM_WORLD, X, y), Catch::Matchers::WithinRel(2., 1.e-10));
  }
}

TEST_CASE_METHOD(SlothSquare, "MassDiffusionFlux: invalid data", "[Integrators][errors]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  SECTION("no chemical potential") {
    SLOTH_CHECK_MFEM_ERROR_WITH(maker<physics::MassDiffusionFluxIntegrator>(
                                    {Coefficients(Coefficient(Glossary::Diffusivity, 1.))})(ctx),
                                "[qualifier, \"MU\"] are missing");
  }
  SECTION("chemical potential without element") {
    auto mu = aux_variable("mu", std::vector<std::string>{"mu"}, Glossary::ChemicalPotential,
                           [](const mfem::Vector&, double) { return 0.; });
    ctx.auxvars = {&mu};
    ctx.aux_old = {mu.getVariables()[0].get_gf()};
    SLOTH_CHECK_MFEM_ERROR_WITH(maker<physics::MassDiffusionFluxIntegrator>(
                                    {Coefficients(Coefficient(Glossary::Diffusivity, 1.))})(ctx),
                                "[qualifier, \"MU\"] are missing");
  }
}

// Physical flux scaled by the temperature T (auxiliary variable ["T"]):
//   ScaleVariablesByTemperature (diffusion chemical potentials dmu, [element, "dmu"]):
//     M grad(dmu / T) = M (grad dmu / T - dmu grad T / T^2)
//   ScaleCoefficientsByTemperature: (M / (R T)) grad mu
// Moments (F, x) at u = u_old (no stabilisation), fields exact in Q1.
TEST_CASE_METHOD(SlothSquare, "MassDiffusionFlux: scaling by the temperature", "[Integrators]") {
  using Field = std::function<double(const mfem::Vector&, double)>;
  auto make = [this](const std::string& name, const std::vector<std::string>& infos,
                     GlossaryQuantity qty, Field f) { return aux_variable(name, infos, qty, f); };
  auto mob = make("M_U", {"U", "inter_mob"}, Glossary::InterDiffusionMobility,
                  [](const mfem::Vector&, double) { return 2.; });
  auto T_uniform =
      make("T", {"T"}, Glossary::Temperature, [](const mfem::Vector&, double) { return 2.; });
  auto T_affine = make("T", {"T"}, Glossary::Temperature,
                       [](const mfem::Vector& p, double) { return 1. + p[0]; });
  auto dmu_x = make("dmu_U", {"U", "dmu"}, Glossary::ChemicalPotential,
                    [](const mfem::Vector& p, double) { return p[0]; });
  auto dmu_3T = make("dmu_U", {"U", "dmu"}, Glossary::ChemicalPotential,
                     [](const mfem::Vector& p, double) { return 3. * (1. + p[0]); });
  auto mu_x = make("mu_U", {"U", "mu"}, Glossary::ChemicalPotential,
                   [](const mfem::Vector& p, double) { return p[0]; });

  const Parameters scale_variables(Parameter("EnableDiffusionChemicalPotentials", true),
                                   Parameter("ScaleVariablesByTemperature", true));

  // (F, x) at u = u_old, X = interpolant of x
  auto moment = [this](const std::vector<VARS2D*>& aux, const Parameters& params) {
    Context ctx;
    ctx.u_old.push_back(project(phi_old));
    ctx.auxvars = aux;
    for (auto* v : aux) ctx.aux_old.push_back(v->getVariables()[0].get_gf());
    ctx.params = params;
    auto f =
        one_block_form(fes(), maker<physics::MassDiffusionFluxIntegrator>(
                                  {Coefficients(Coefficient(Glossary::Diffusivity, 1.))})(ctx));
    mfem::Vector u_old, y(fes()->GetTrueVSize()), X;
    ctx.u_old[0].GetTrueDofs(u_old);
    f->Mult(u_old, y);
    project([](const mfem::Vector& p) { return p[0]; }).GetTrueDofs(X);
    return mfem::InnerProduct(MPI_COMM_WORLD, X, y);
  };

  SECTION("dmu = x, T = 2: flux M grad(x) / 2 = (1, 0)") {
    const std::vector<VARS2D*> aux{&dmu_x, &mob, &T_uniform};
    CHECK_THAT(moment(aux, scale_variables), Catch::Matchers::WithinRel(1., 1.e-10));
  }
  SECTION("dmu = 3 T, T = 1 + x: dmu / T is uniform, no flux") {
    const std::vector<VARS2D*> aux{&dmu_3T, &mob, &T_affine};
    CHECK_THAT(moment(aux, scale_variables), Catch::Matchers::WithinAbs(0., 1.e-12));
  }
  SECTION("mu = x, T = 2, mobility scaled: flux (M / (R T)) grad(x) = (1 / R, 0)") {
    const Parameters scale_coefficients(Parameter("ScaleCoefficientsByTemperature", true));
    const std::vector<VARS2D*> aux{&mu_x, &mob, &T_uniform};
    CHECK_THAT(moment(aux, scale_coefficients),
               Catch::Matchers::WithinRel(1. / Physical::R, 1.e-10));
  }
  SECTION("the temperature is required to scale") {
    const std::vector<VARS2D*> no_temperature{&dmu_x, &mob};
    SLOTH_CHECK_MFEM_ERROR_WITH(moment(no_temperature, scale_variables),
                                "the auxiliary variable with the symbol \"T\" is missing");
  }
}

// Stabilisation coefficient depending on u (not the usual case, D is generally
// constant): Jacobian D grad psi_j . grad psi_i + D'(u) psi_j grad(u - u_old) . grad psi_i
TEST_CASE_METHOD(MassFluxSetup, "MassDiffusionFlux: Jacobian with D(u)",
                 "[Integrators][derivatives]") {
  Context ctx;
  auto f = form(Coefficient(Glossary::Diffusivity, Scheme::Implicit, H(3.)), ctx);
  check_gradient(*f, random_point());
}

// =============================================================================
// Advection in divergence form: div(v u), v not necessarily solenoidal
//   domain:   - (u v, grad psi)
//   boundary: + (u v.n, psi) where v.n > 0, (g v.n, psi) where v.n < 0 (inflow g)
// =============================================================================
namespace {
/// @brief Sum_i X_i F_i over all the ranks, X = interpolant of x: (F, x)
double moment_x(const SlothSquare& sq, const mfem::Vector& F) {
  mfem::Vector X;
  sq.project([](const mfem::Vector& p) { return p[0]; }).GetTrueDofs(X);
  return mfem::InnerProduct(MPI_COMM_WORLD, X, F);
}
}  // namespace

TEST_CASE_METHOD(SlothSquare, "Advection: divergence form with a non-solenoidal velocity",
                 "[Integrators]") {
  // v = (b, 0) with the auxiliary variable b = x (exact in Q1): v = (x, 0), div v = 1.
  // With u = 1: div(v u) = 1, so (div(v u), x) = int x = 1/2 over the unit square.
  auto b =
      aux_variable("b", "b", Glossary::Default, [](const mfem::Vector& p, double) { return p[0]; });
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  ctx.auxvars = {&b};
  ctx.aux_old = {b.getVariables()[0].get_gf()};
  auto v = [](int bdr) {
    Coefficients c(Coefficient(Glossary::Velocity_X, Scheme::Implicit, FirstAuxiliary()),
                   Coefficient(Glossary::Velocity_Y, 0.));
    if (bdr >= 0) c.add(on_boundary(Coefficient(Glossary::Inflow, 0.), bdr));
    return c;
  };

  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes();
  mfem::ParBlockNonlinearForm form(spaces);
  form.AddDomainIntegrator(maker<physics::AdvectionIntegrator>({v(-1)})(ctx));

  mfem::Vector u(fes()->GetTrueVSize()), F(fes()->GetTrueVSize());
  u = 1.;

  SECTION("domain term alone: - (v, grad x) = - int x = -1/2") {
    form.Mult(u, F);
    CHECK_THAT(moment_x(*this, F), Catch::Matchers::WithinAbs(-0.5, 1.e-10));
  }
  SECTION("with the outflow boundary x = 1: (div(v u), x) = 1/2") {
    // Outflow on x = 1 (v.n = 1); v = 0 on x = 0, v.n = 0 on y = 0 and y = 1
    mfem::Array<int> marker(spatial->get_mesh()->bdr_attributes.Max());
    marker = 0;
    marker[kRight] = 1;
    form.AddBoundaryIntegrator(
        bdr_maker<physics::AdvectionBoundaryIntegrator>({v(kRight)}, 0, kRight)(ctx), marker);
    form.Mult(u, F);
    CHECK_THAT(moment_x(*this, F), Catch::Matchers::WithinAbs(0.5, 1.e-10));
  }
}

TEST_CASE_METHOD(SlothSquare, "Advection: gradient velocity v = alpha grad(a)", "[Integrators]") {
  // a = x^2 / 2: in Q1, grad(a_h) is constant per element (mean slope), and
  // - (grad(a_h), grad x) = - int d(a_h)/dx = -(a(1) - a(0)) = -1/2 exactly (u = 1)
  auto a = aux_variable("a", "a", Glossary::Default,
                        [](const mfem::Vector& p, double) { return 0.5 * p[0] * p[0]; });
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  ctx.auxvars = {&a};
  ctx.aux_old = {a.getVariables()[0].get_gf()};
  ctx.params = Parameters(Parameter("velocity_gradient", std::string("a")));
  auto form =
      one_block_form(fes(), maker<physics::AdvectionIntegrator>(
                                {Coefficients(Coefficient(Glossary::VelocityPrefactor, 1.))})(ctx));
  mfem::Vector u(fes()->GetTrueVSize()), F(fes()->GetTrueVSize());
  u = 1.;
  form->Mult(u, F);
  CHECK_THAT(moment_x(*this, F), Catch::Matchers::WithinAbs(-0.5, 1.e-10));
}

TEST_CASE_METHOD(SlothSquare, "AdvectionBoundary: inflow value", "[Integrators]") {
  // v = (1, 0), inflow g = 3 on x = 0 (v.n = -1): residual (g v.n, psi), sum = -3
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = fes();
  mfem::ParBlockNonlinearForm form(spaces);
  mfem::Array<int> marker(spatial->get_mesh()->bdr_attributes.Max());
  marker = 0;
  marker[kLeft] = 1;
  form.AddBoundaryIntegrator(bdr_maker<physics::AdvectionBoundaryIntegrator>(
                                 {velocity_with_inflow(1., 0., 3., kLeft)}, 0, kLeft)(ctx),
                             marker);
  mfem::Vector u = random_point(), F(u.Size());
  form.Mult(u, F);  // independent of u on an inflow boundary
  CHECK_THAT(global_sum(F), Catch::Matchers::WithinRel(-3., 1.e-12));
}

TEST_CASE_METHOD(SlothSquare, "Advection integrators: invalid data", "[Integrators][errors]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  SECTION("no velocity") {
    SLOTH_CHECK_MFEM_ERROR_WITH(maker<physics::AdvectionIntegrator>({Coefficients()})(ctx),
                                "no advected variable");
  }
  SECTION("only one velocity component in 2D") {
    SLOTH_CHECK_MFEM_ERROR_WITH(maker<physics::AdvectionIntegrator>(
                                    {Coefficients(Coefficient(Glossary::Velocity_X, 1.))})(ctx),
                                "only some of the velocity components");
  }
  SECTION("velocity prefactor without velocity_gradient") {
    SLOTH_CHECK_MFEM_ERROR_WITH(maker<physics::AdvectionIntegrator>({Coefficients(
                                    Coefficient(Glossary::VelocityPrefactor, 1.))})(ctx),
                                "velocity_gradient");
  }
  SECTION("boundary without inflow coefficient") {
    SLOTH_CHECK_MFEM_ERROR_WITH(
        bdr_maker<physics::AdvectionBoundaryIntegrator>({velocity(1., 0.)}, 0, kLeft)(ctx),
        "on the boundary 3 is missing");
  }
}

// =============================================================================
// Residual of the phase-field integrators against their weak form
// (each term is isolated on fields for which it is computed exactly)
//   Allen-Cahn:    R(u)   = M [ (W'(u), psi) + lambda (grad u, grad psi) ]
//   Cahn-Hilliard: R_phi  = (mu - W'(phi), psi) - lambda (grad phi, grad psi)
//                  R_mu   = (M grad mu, grad psi)
// with W(u) = omega u^2 (1 - u)^2, W'(u) = 2 omega u (1 - u) (1 - 2 u).
// =============================================================================
namespace {
constexpr double kM = 2., kLambda = 0.15, kOmega = 120.;

double dW(double u) { return 2. * kOmega * u * (1. - u) * (1. - 2. * u); }

/// @brief Coefficients of a phase-field integrator; omega = 0 removes the double well
Coefficients pf_coefficients(double omega) {
  return Coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(omega)),
                      Coefficient(Glossary::Capillary, kLambda),
                      Coefficient(Glossary::Mobility, kM),
                      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(kLambda)));
}

/// @brief Residual of a block form on the unit square, for given fields (one per block)
struct BlockResidual {
  mfem::Vector F;  // true dofs, blocks one after the other
  int tsize;

  BlockResidual(const sloth_unit::UnitSquare& sq, mfem::BlockNonlinearFormIntegrator* integ,
                const std::vector<double (*)(const mfem::Vector&)>& fields) {
    const int nb = static_cast<int>(fields.size());
    mfem::Array<mfem::ParFiniteElementSpace*> spaces(nb);
    for (int i = 0; i < nb; ++i) spaces[i] = sq.fes.get();
    mfem::ParBlockNonlinearForm form(spaces);
    form.AddDomainIntegrator(integ);
    tsize = sq.fes->GetTrueVSize();
    mfem::Vector x(nb * tsize), xi;
    for (int i = 0; i < nb; ++i) {
      sq.project(fields[static_cast<size_t>(i)]).GetTrueDofs(xi);
      x.SetVector(xi, i * tsize);
    }
    F.SetSize(x.Size());
    form.Mult(x, F);
  }

  /// @brief Copy of the block i of F (host)
  mfem::Vector block(int i) const {
    const double* f = F.HostRead() + i * tsize;
    mfem::Vector b(tsize);
    std::copy(f, f + tsize, b.HostWrite());
    return b;
  }

  /// @brief (R_i, 1): sum over all the dofs and all the ranks
  double sum(int i) const { return global_sum(block(i)); }

  /// @brief (R_i, x): moment against the interpolant of x
  double moment_x(const sloth_unit::UnitSquare& sq, int i) const {
    mfem::Vector X;
    sq.project([](const mfem::Vector& p) { return p[0]; }).GetTrueDofs(X);
    mfem::Vector bi = block(i);
    return mfem::InnerProduct(MPI_COMM_WORLD, X, bi);
  }
};

double c03(const mfem::Vector&) { return 0.3; }
double c07(const mfem::Vector&) { return 0.7; }
double x_of(const mfem::Vector& p) { return p[0]; }
}  // namespace

TEST_CASE_METHOD(sloth_unit::UnitSquare, "AllenCahn: residual", "[Integrators][residual]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));

  SECTION("u = 0.3: (R, 1) = M W'(0.3)") {
    const BlockResidual r(*this, allen_cahn({pf_coefficients(kOmega)})(ctx), {c03});
    CHECK_THAT(r.sum(0), Catch::Matchers::WithinRel(kM * dW(0.3), 1.e-12));
  }
  SECTION("u = x, no double well: (R, x) = M lambda (grad x, grad x) = M lambda") {
    const BlockResidual r(*this, allen_cahn({pf_coefficients(0.)})(ctx), {x_of});
    CHECK_THAT(r.moment_x(*this, 0), Catch::Matchers::WithinRel(kM * kLambda, 1.e-12));
  }
}

// AllenCahn with f = lambda/2 |grad u|^2 + W(u) (variational) and with the capillary
// coefficient lambda and the free energy W: same residual and same Jacobian.
namespace {
/// @brief Residual F(x) and product J(x) v of a one-block form on the unit square
std::pair<mfem::Vector, mfem::Vector> residual_and_jacobian(
    const sloth_unit::UnitSquare& sq, mfem::BlockNonlinearFormIntegrator* integ,
    const mfem::Vector& x, const mfem::Vector& v) {
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(1);
  spaces[0] = sq.fes.get();
  mfem::ParBlockNonlinearForm form(spaces);
  form.AddDomainIntegrator(integ);
  mfem::Vector F(x.Size()), Jv(x.Size());
  form.Mult(x, F);
  form.GetGradient(x).Mult(v, Jv);
  return {F, Jv};
}

/// @brief max |a - b| <= tol max |a| over all the ranks
void check_same(const mfem::Vector& a, const mfem::Vector& b, const double tol) {
  mfem::Vector diff(a);
  diff -= b;
  double local[2] = {diff.Normlinf(), a.Normlinf()}, global[2] = {0., 0.};
  MPI_Allreduce(local, global, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  REQUIRE(global[1] > 0.);
  CHECK(global[0] <= tol * global[1]);
}
}  // namespace

TEST_CASE_METHOD(sloth_unit::UnitSquare,
                 "AllenCahn, variational free energy: same residual and Jacobian "
                 "as AllenCahn",
                 "[Integrators][variational]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  mfem::Vector x(fes->GetTrueVSize()), v(fes->GetTrueVSize());
  x.Randomize(5);
  x *= 0.6;
  x += 0.2;
  v.Randomize(11);

  const auto [F, Jv] =
      residual_and_jacobian(*this, allen_cahn({pf_coefficients(kOmega)})(ctx), x, v);
  // VariationalDoubleWell: kappa = lambda = 0.15, omega = 120
  const auto [F_var, Jv_var] = residual_and_jacobian(
      *this,
      allen_cahn({variational_coefficients(
          Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalDoubleWell()),
          Coefficient(Glossary::Mobility, kM))})(ctx),
      x, v);
  check_same(F, F_var, 1.e-12);
  check_same(Jv, Jv_var, 1.e-12);
}

// AllenCahn with the sum of kappa/2 |grad u|^2 (implicit) and W (explicit) (variational) and
// AllenCahn with the capillary coefficient lambda and the explicit free energy W: same residual and
// same Jacobian, to the bit (isotropic gradient term: same operations as the classic form, W
// evaluated by the same structure).
TEST_CASE_METHOD(sloth_unit::UnitSquare,
                 "AllenCahn, variational free energy: sum of an implicit gradient "
                 "term and an explicit double well, same residual and Jacobian as AllenCahn",
                 "[Integrators][variational]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  mfem::Vector x(fes->GetTrueVSize()), v(fes->GetTrueVSize());
  x.Randomize(5);
  x *= 0.6;
  x += 0.2;
  v.Randomize(11);

  const Coefficients ac_coefficients(
      Coefficient(Glossary::FreeEnergy, Scheme::Explicit, W(kOmega)),
      Coefficient(Glossary::Capillary, kLambda), Coefficient(Glossary::Mobility, kM),
      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(kLambda)));
  const auto [F, Jv] = residual_and_jacobian(*this, allen_cahn({ac_coefficients})(ctx), x, v);
  // VariationalGradientOnly: kappa = lambda = 0.15
  VariationalGradientOnly gradient_term;
  W double_well(kOmega);
  const auto [F_var, Jv_var] = residual_and_jacobian(
      *this,
      allen_cahn(
          {variational_coefficients(Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit,
                                                SumCoefficient({{&gradient_term, Scheme::Implicit},
                                                                {&double_well, Scheme::Explicit}})),
                                    Coefficient(Glossary::Mobility, kM))})(ctx),
      x, v);
  check_same(F, F_var, 0.);
  check_same(Jv, Jv_var, 0.);

  SECTION("implicit double well: same residual and Jacobian to the bit") {
    const auto [F_impl, Jv_impl] =
        residual_and_jacobian(*this, allen_cahn({pf_coefficients(kOmega)})(ctx), x, v);
    const auto [F_sum, Jv_sum] = residual_and_jacobian(
        *this,
        allen_cahn(
            {variational_coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit,
                                                  SumCoefficient({&gradient_term, &double_well})),
                                      Coefficient(Glossary::Mobility, kM))})(ctx),
        x, v);
    check_same(F_impl, F_sum, 0.);
    check_same(Jv_impl, Jv_sum, 0.);
  }
}

// Energies of the system (SystemEnergyNLFormIntegrator::system_energies) on a non-uniform field:
// the same with W and GradientEnergy(lambda), with W explicit (evaluated with the current values)
// and with the variational energies lambda/2 |grad u|^2 + W and the sum of an implicit gradient
// term and an explicit double well.
TEST_CASE_METHOD(sloth_unit::UnitSquare,
                 "SystemEnergyNLFormIntegrator: same energies with the classic and the variational "
                 "coefficients",
                 "[Integrators][variational]") {
  const mfem::ParGridFunction u = project(phi_old);
  struct Energies {
    double density = 0.;
    double interface = 0.;
    bool with_interface = false;
  };
  // nb_blocks > 1: Cahn-Hilliard layout, the free energy is a function of block 0 only
  auto energies = [&](const Coefficients& coefficients, const int nb_blocks = 1) {
    SystemEnergyNLFormIntegrator<VARS2D> integ(Geometry::Cartesian,
                                               std::vector<mfem::ParGridFunction>(nb_blocks, u),
                                               Parameters(std::vector<Parameter>{}), {},
                                               std::vector<Coefficients>(nb_blocks, coefficients));
    REQUIRE(integ.prepare_system_energies());
    Energies result;
    result.with_interface = integ.has_interface_energy();
    mfem::Array<const mfem::FiniteElement*> el(nb_blocks);
    mfem::Array<const mfem::Vector*> elfun(nb_blocks);
    mfem::Array<int> vdofs;
    mfem::Vector dofs;
    for (int e = 0; e < fes->GetNE(); ++e) {
      fes->GetElementVDofs(e, vdofs);
      u.GetSubVector(vdofs, dofs);
      for (int b = 0; b < nb_blocks; ++b) {
        el[b] = fes->GetFE(e);
        elfun[b] = &dofs;
      }
      const auto element = integ.system_energies(el, *fes->GetElementTransformation(e), elfun);
      result.density += element.density;
      result.interface += element.interface;
    }
    return result;
  };
  auto check_same_energies = [](const Energies& a, const Energies& b) {
    CHECK(b.with_interface);
    CHECK_THAT(b.density, Catch::Matchers::WithinRel(a.density, 1.e-12));
    CHECK_THAT(b.interface, Catch::Matchers::WithinRel(a.interface, 1.e-12));
  };

  const Energies classic = energies(pf_coefficients(kOmega));
  REQUIRE(classic.with_interface);
  REQUIRE(classic.interface > 0.);
  check_same_energies(
      classic, energies(Coefficients(
                   Coefficient(Glossary::FreeEnergy, Scheme::Explicit, W(kOmega)),
                   Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(kLambda)))));
  check_same_energies(
      classic, energies(Coefficients(
                   Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalDoubleWell()))));
  VariationalGradientOnly gradient_term;
  W double_well(kOmega);
  check_same_energies(
      classic,
      energies(Coefficients(Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit,
                                        SumCoefficient({{&gradient_term, Scheme::Implicit},
                                                        {&double_well, Scheme::Explicit}})))));

  SECTION("variational free energy of the concentration only, with the potential (2 blocks)") {
    check_same_energies(classic,
                        energies(Coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit,
                                                          VariationalDoubleWell())),
                                 2));
  }

  SECTION("no interface energy without GradientEnergy") {
    const Energies bulk =
        energies(Coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(kOmega))));
    CHECK_FALSE(bulk.with_interface);
    CHECK(bulk.interface == 0.);
    CHECK_THAT(bulk.density,
               Catch::Matchers::WithinRel(classic.density - classic.interface / 2., 1.e-12));
  }
}

// CahnHilliard with the variational energies lambda/2 |grad phi|^2 + W(phi) (sympy) and
// SumCoefficient(lambda/2 |grad phi|^2, W), and with the capillary coefficient lambda and the free
// energy W: same residual and Jacobian, to the bit with the sum (isotropic gradient term: same
// operations as the classic form, W evaluated by the same structure).
TEST_CASE_METHOD(sloth_unit::UnitSquare,
                 "CahnHilliard, variational free energy: same residual and "
                 "Jacobian as the classic form",
                 "[Integrators][variational]") {
  Context ctx;
  ctx.u_old = {project(phi_old), project(phi_old)};
  mfem::Array<int> offsets({0, fes->GetTrueVSize(), 2 * fes->GetTrueVSize()});
  mfem::BlockVector x(offsets), v(offsets);
  x.Randomize(5);
  x *= 0.6;
  x += 0.2;
  v.Randomize(11);
  auto residual_and_jacobian_2 = [&](mfem::BlockNonlinearFormIntegrator* integ) {
    mfem::Array<mfem::ParFiniteElementSpace*> spaces({fes.get(), fes.get()});
    mfem::ParBlockNonlinearForm form(spaces);
    form.AddDomainIntegrator(integ);
    mfem::Vector F(x.Size()), Jv(x.Size());
    form.Mult(x, F);
    form.GetGradient(x).Mult(v, Jv);
    return std::make_pair(F, Jv);
  };

  const auto [F, Jv] = residual_and_jacobian_2(
      cahn_hilliard({phase_field_coefficients(), phase_field_coefficients()})(ctx));
  // VariationalDoubleWell: kappa = lambda = 0.15, omega = 120
  const Coefficients variational = variational_coefficients(
      Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalDoubleWell()));
  const auto [F_var, Jv_var] =
      residual_and_jacobian_2(cahn_hilliard({variational, variational})(ctx));
  check_same(F, F_var, 1.e-12);
  check_same(Jv, Jv_var, 1.e-12);

  VariationalGradientOnly gradient_term;
  W double_well(kOmega);
  const Coefficients sum = variational_coefficients(Coefficient(
      Glossary::FreeEnergy, Scheme::Implicit, SumCoefficient({&gradient_term, &double_well})));
  const auto [F_sum, Jv_sum] = residual_and_jacobian_2(cahn_hilliard({sum, sum})(ctx));
  check_same(F, F_sum, 0.);
  check_same(Jv, Jv_sum, 0.);
}

TEST_CASE_METHOD(sloth_unit::UnitSquare, "AllenCahn, variational free energy: invalid data",
                 "[Integrators][variational][errors]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  SECTION("classic free energy without capillary coefficient") {
    SLOTH_CHECK_MFEM_ERROR_WITH(allen_cahn({variational_coefficients(Coefficient(
                                    Glossary::FreeEnergy, Scheme::Implicit, W(kOmega)))})(ctx),
                                "a coefficient of the equation of block 0 is missing");
  }
  SECTION("variational free energy with a capillary coefficient") {
    SLOTH_CHECK_MFEM_ERROR_WITH(
        allen_cahn({Coefficients(
            Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalDoubleWell()),
            Coefficient(Glossary::Capillary, kLambda), Coefficient(Glossary::Mobility, kM))})(ctx),
        "Capillary coefficient must not be given");
  }
  SECTION("free energy of one variable for two blocks") {
    ctx.u_old.push_back(project(phi_old));
    const Coefficients coefs = variational_coefficients(
        Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalDoubleWell()));
    SLOTH_CHECK_MFEM_ERROR_WITH(BlockResidual(*this, allen_cahn({coefs, coefs})(ctx), {c03, c07}),
                                "free energy of 1 variables for 2 blocks");
  }
}

// Coefficients of one variable (W, H) on each phase: block b is evaluated on phi_b.
// phi0 = 0.3, phi1 = 0.7 (uniform): (R_b, 1) = H(phi_b) W'(phi_b).
TEST_CASE_METHOD(sloth_unit::UnitSquare, "AllenCahn: coefficients of one variable on each phase",
                 "[Integrators][residual]") {
  Context ctx;
  ctx.u_old = {project(phi_old), project(phi_old)};
  auto coefs = [] {
    return Coefficients(
        Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(kOmega)),
        Coefficient(Glossary::Capillary, kLambda),
        Coefficient(Glossary::Mobility, Scheme::Implicit, H()),
        Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(kLambda)));
  };
  const BlockResidual r(*this, allen_cahn({coefs(), coefs()})(ctx), {c03, c07});
  H h;
  const double h03 = h.eval_f(std::vector{0.3}, 1), h07 = h.eval_f(std::vector{0.7}, 1);
  REQUIRE(h03 != h07);
  CHECK_THAT(r.sum(0), Catch::Matchers::WithinRel(h03 * dW(0.3), 1.e-12));
  CHECK_THAT(r.sum(1), Catch::Matchers::WithinRel(h07 * dW(0.7), 1.e-12));
}

// Source H(u_b) of one variable on each block, u0 = 0.3 and u1 = 0.7 (uniform):
// |(R_b, 1)| = H(u_b) over the unit square.
TEST_CASE_METHOD(sloth_unit::UnitSquare, "SourceTerm: source of one variable on each block",
                 "[Integrators][residual]") {
  Context ctx;
  ctx.u_old = {project(phi_old), project(phi_old)};
  auto source = [] {
    return Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Implicit, H()));
  };
  const BlockResidual r(*this, maker<physics::SourceTermIntegrator>({source(), source()})(ctx),
                        {c03, c07});
  H h;
  CHECK_THAT(std::abs(r.sum(0)), Catch::Matchers::WithinRel(h.eval_f(std::vector{0.3}, 1), 1.e-12));
  CHECK_THAT(std::abs(r.sum(1)), Catch::Matchers::WithinRel(h.eval_f(std::vector{0.7}, 1), 1.e-12));
}

// Implicit coefficient of the time derivative, evaluated at the end of the step:
// u_old = 0.3, k = du/dt = 2, dt = 0.1: u = 0.5 and (R, 1) = rho Cp(0.5) k.
double c2(const mfem::Vector&) { return 2.; }

TEST_CASE_METHOD(sloth_unit::UnitSquare, "HeatTime: implicit Cp evaluated at the end of the step",
                 "[Integrators][residual]") {
  Context ctx;
  ctx.dt = 0.1;
  ctx.u_old = {project(c03)};
  const BlockResidual r(*this,
                        maker<physics::HeatTimeIntegrator>(
                            {Coefficients(Coefficient(Glossary::Concentration, 1.5),
                                          Coefficient(Glossary::Cp, Scheme::Implicit, H()))})(ctx),
                        {c2});
  H h;
  CHECK_THAT(r.sum(0),
             Catch::Matchers::WithinRel(1.5 * h.eval_f(std::vector{0.5}, 1) * 2., 1.e-12));
}

TEST_CASE_METHOD(sloth_unit::UnitSquare, "CahnHilliard: residual", "[Integrators][residual]") {
  Context ctx;
  ctx.u_old = {project(phi_old), project(phi_old)};

  SECTION("phi = 0.3, mu = 0.7: (R_phi, 1) = mu - W'(phi), R_mu = 0") {
    const BlockResidual r(
        *this, cahn_hilliard({pf_coefficients(kOmega), pf_coefficients(kOmega)})(ctx), {c03, c07});
    CHECK_THAT(r.sum(0), Catch::Matchers::WithinRel(0.7 - dW(0.3), 1.e-12));
    CHECK(r.block(1).Normlinf() < 1.e-12);
  }
  SECTION("phi = x, mu = 0, no double well: (R_phi, x) = - lambda") {
    const BlockResidual r(*this, cahn_hilliard({pf_coefficients(0.), pf_coefficients(0.)})(ctx),
                          {x_of, [](const mfem::Vector&) { return 0.; }});
    CHECK_THAT(r.moment_x(*this, 0), Catch::Matchers::WithinRel(-kLambda, 1.e-12));
  }
  SECTION("phi = 0.3, mu = x: (R_mu, x) = M (grad x, grad x) = M") {
    const BlockResidual r(
        *this, cahn_hilliard({pf_coefficients(kOmega), pf_coefficients(kOmega)})(ctx), {c03, x_of});
    CHECK_THAT(r.moment_x(*this, 1), Catch::Matchers::WithinRel(kM, 1.e-12));
  }
}

// -----------------------------------------------------------------------------
// Coefficient of the spatial coordinates in an integrator: the integrator
// gives it the physical point of each integration point.
// Source f = 1 + x + y: |sum_i F_i| = |(f, 1)| = 2 over the unit square.
// Written by hand on purpose (not generated from a JSON file): a coefficient without
// evaluation structure, evaluated point by point by eval_coefficient_at_points.
// -----------------------------------------------------------------------------
namespace {
class OnePlusXPlusY final : public FunctionCoefficient {
 public:
  bool uses_coordinates() const override { return true; }

 protected:
  std::function<double(const std::span<const double>&, const std::span<const double>&,
                       const std::span<const double>&, const unsigned int)>
  F() override {
    return [this](const std::span<const double>&, const std::span<const double>&,
                  const std::span<const double>&, const unsigned int) {
      return 1. + this->coordinates_[0] + this->coordinates_[1];
    };
  }
  std::function<std::vector<double>(const std::span<const double>&, const std::span<const double>&,
                                    const std::span<const double>&, const unsigned int)>
  GradientF() override {
    return [](const std::span<const double>& u, const std::span<const double>&,
              const std::span<const double>&,
              const unsigned int) { return std::vector<double>(u.size(), 0.); };
  }
  std::function<std::vector<double>(const std::span<const double>&, const std::span<const double>&,
                                    const std::span<const double>&, const unsigned int)>
  HessianF() override {
    return [](const std::span<const double>& u, const std::span<const double>&,
              const std::span<const double>&,
              const unsigned int) { return std::vector<double>(u.size() * u.size(), 0.); };
  }
};
}  // namespace

TEST_CASE_METHOD(sloth_unit::UnitSquare, "SourceTerm: source of the coordinates", "[Integrators]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  auto form = one_block_form(
      fes.get(), maker<physics::SourceTermIntegrator>({Coefficients(
                     Coefficient(Glossary::SourceTerm, Scheme::Implicit, OnePlusXPlusY()))})(ctx));
  mfem::Vector x(fes->GetTrueVSize()), y(fes->GetTrueVSize());
  x = 0.5;
  form->Mult(x, y);
  CHECK_THAT(std::abs(global_sum(y)), Catch::Matchers::WithinRel(2., 1.e-12));
}

// -----------------------------------------------------------------------------
// Phases on different finite element spaces: not supported, all the phases of a
// multiphase Allen-Cahn problem share the same finite element space.
// -----------------------------------------------------------------------------
TEST_CASE_METHOD(sloth_unit::UnitSquare, "AllenCahn: phases on different finite element spaces",
                 "[Integrators][errors]") {
  mfem::H1_FECollection fec2(2, 2);
  mfem::ParFiniteElementSpace fes2(pmesh.get(), &fec2);
  Context ctx;
  mfem::Array<mfem::ParFiniteElementSpace*> spaces(2);
  spaces[0] = fes.get();
  spaces[1] = &fes2;
  for (auto* s : spaces) {
    mfem::ParGridFunction old(s);
    mfem::FunctionCoefficient c(phi_old);
    old.ProjectCoefficient(c);
    ctx.u_old.push_back(old);
  }
  mfem::ParBlockNonlinearForm form(spaces);
  form.AddDomainIntegrator(allen_cahn({two_phase_mobility_coefficients<MobilityCross>(),
                                       two_phase_mobility_coefficients<MobilityCross>()})(ctx));
  mfem::Vector x(fes->GetTrueVSize() + fes2.GetTrueVSize()), y(x.Size());
  x = 0.5;
  SLOTH_CHECK_MFEM_ERROR_WITH(form.Mult(x, y), "same finite element space");
}

// -----------------------------------------------------------------------------
// Blocks of different orders with constant coefficients: the integration rule is
// the one of the highest order. The Q2 block of a (Q1, Q2) system has the same
// residual as the Q2 block alone (the rule of Q1 is not exact for its stiffness).
// -----------------------------------------------------------------------------
TEST_CASE_METHOD(sloth_unit::UnitSquare, "Fick: integration rule of the highest order",
                 "[Integrators]") {
  mfem::H1_FECollection fec2(2, 2);
  mfem::ParFiniteElementSpace fes2(pmesh.get(), &fec2);
  const Coefficients diffusivity(Coefficient(Glossary::Diffusivity, 2.));
  const auto make_form = [&](const std::vector<mfem::ParFiniteElementSpace*>& blocks) {
    Context ctx;
    mfem::Array<mfem::ParFiniteElementSpace*> spaces(static_cast<int>(blocks.size()));
    for (int b = 0; b < spaces.Size(); ++b) {
      spaces[b] = blocks[static_cast<std::size_t>(b)];
      mfem::ParGridFunction old(spaces[b]);
      mfem::FunctionCoefficient c(phi_old);
      old.ProjectCoefficient(c);
      ctx.u_old.push_back(old);
    }
    auto form = std::make_unique<mfem::ParBlockNonlinearForm>(spaces);
    form->AddDomainIntegrator(
        maker<physics::FickIntegrator>(std::vector<Coefficients>(blocks.size(), diffusivity))(ctx));
    return form;
  };
  auto q1_q2 = make_form({fes.get(), &fes2});
  auto q2 = make_form({&fes2});

  const int n1 = fes->GetTrueVSize(), n2 = fes2.GetTrueVSize();
  mfem::Vector x(n1 + n2), y(n1 + n2), y2(n2);
  x.Randomize(5);
  mfem::Vector x2(x, n1, n2);  // Q2 block
  q1_q2->Mult(x, y);
  q2->Mult(x2, y2);
  for (int i = 0; i < n2; ++i) {
    CAPTURE(i);
    CHECK_THAT(y(n1 + i), WithinAbs(y2(i), 1.e-12 * y2.Normlinf()));
  }
}

// -----------------------------------------------------------------------------
// Evaluation of a coefficient at all the integration points of an element
// (eval_coefficient_at_points): same values as the point by point evaluation,
// by batch for the generated coefficients, point by point for the others.
// -----------------------------------------------------------------------------
namespace {
/// @brief Allen-Cahn integrator giving access to eval_coefficient_at_points
template <class VARS>
class CoefficientAtPointsProbe : public physics::AllenCahnIntegrator<VARS> {
  using Base = physics::AllenCahnIntegrator<VARS>;

 public:
  using Base::Base;

  /// Result of the comparison on one element
  struct Comparison {
    double max_difference = 0.;  ///< max over the points of |at points - point by point|
    bool by_batch = false;       ///< evaluated by batch
  };

  /**
   * @brief Compares eval_coefficient_at_points with the point by point evaluation on element e
   * @param with_table values at the points from the tables of prepare_element_values
   * @param at_end_of_step coefficient evaluated at the end of the step (u_old + dt k)
   */
  Comparison compare(Coefficient& coef, const int var_blk, mfem::ParFiniteElementSpace& fes,
                     const std::vector<mfem::ParGridFunction>& u, const int e,
                     const bool with_table, const bool at_end_of_step = false) {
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
    const mfem::IntegrationRule& ir =
        mfem::IntRules.Get(fe.GetGeomType(), 2 * fe.GetOrder() + Tr.OrderW());
    const std::vector<mfem::ParGridFunction> no_aux;
    if (with_table) {
      this->prepare_element_values(el, Tr, elfun, no_aux, ir);
    } else {
      // Tables of another rule: not used
      this->prepare_element_values(el, Tr, elfun, no_aux, mfem::IntRules.Get(fe.GetGeomType(), 1));
    }

    typename SlothNLFormIntegrator<VARS>::CoefficientAtPoints out;
    this->eval_coefficient_at_points(
        coef, var_blk, Base::CoefValue | Base::CoefFirstDerivative | Base::CoefSecondDerivative, fe,
        Tr, ir, elfun, no_aux, out,
        at_end_of_step ? Base::ValuesAt::EndOfStep : Base::ValuesAt::Unknowns);

    Comparison result;
    result.by_batch = out.by_batch;
    mfem::Vector shape(fe.GetDof());
    auto update = [&result](const double a, const double b) {
      result.max_difference = std::max(result.max_difference, std::abs(a - b));
    };
    for (int q = 0; q < ir.GetNPoints(); ++q) {
      const mfem::IntegrationPoint& ip = ir.IntPoint(q);
      this->set_int_point(Tr, ip);
      fe.CalcShape(ip, shape);
      const auto ipv = this->values_at_ip(ir, q, shape, elfun, no_aux, Tr);
      // Integrators of the time derivative: values at the end of the step
      const std::span<const double> values =
          at_end_of_step ? this->values_at_end_of_step(ipv.u) : ipv.u;
      update(out.value(q), this->eval_coefficient(coef, values, ipv.aux, var_blk));
      for (int i = 0; i < nb; ++i) {
        update(out.derivative(q, i),
               this->eval_gradient_coefficient(coef, i, values, ipv.aux, var_blk));
        update(out.energy_derivative(q, i),
               this->eval_gradient_energy_coefficient(coef, i, values, ipv.aux, var_blk));
        for (int j = 0; j < nb; ++j) {
          update(out.second_derivative(q, i, j),
                 this->eval_hessian_coefficient(coef, i, j, values, ipv.aux, var_blk));
        }
      }
    }
    return result;
  }
};

double phi1_old(const mfem::Vector& p) {
  return 0.4 + 0.15 * std::cos(2. * p[0]) * std::sin(3. * p[1]);
}
double phi0_now(const mfem::Vector& p) { return 0.3 + 0.2 * p[0] * p[1]; }
double phi1_now(const mfem::Vector& p) { return 0.6 - 0.25 * p[0] + 0.1 * p[1]; }

/// @brief One coefficient to compare: name, coefficient, block of a coefficient of one
/// variable, expected evaluation by batch
struct AtPointsCase {
  std::string name;
  Coefficient coef;
  int var_blk;
  bool by_batch;
};
}  // namespace

TEST_CASE_METHOD(sloth_unit::UnitSquare,
                 "eval_coefficient_at_points: same values as the point by point evaluation",
                 "[Integrators][coefficients]") {
  // Two blocks: u_old and u differ, so that the scheme of each coefficient is checked
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  ctx.u_old.push_back(project(phi1_old));
  std::vector<mfem::ParGridFunction> u;
  u.push_back(project(phi0_now));
  u.push_back(project(phi1_now));

  CoefficientAtPointsProbe<VARS2D> probe(Geometry::Cartesian, ctx.dt, ctx.u_old, ctx.aux_old,
                                         ctx.params, ctx.auxvars,
                                         {phase_field_coefficients(), phase_field_coefficients()});
  probe.init();

  // Coefficient from a file: F = 1 + x y + t on a 3 x 3 grid (bilinear in each cell)
  std::string csv_content = "t,x,y,F\n";
  for (const double t : {0., 1.}) {
    for (const double x : {0., 0.5, 1.}) {
      for (const double y : {0., 0.5, 1.}) {
        csv_content += std::to_string(t) + "," + std::to_string(x) + "," + std::to_string(y) + "," +
                       std::to_string(1. + x * y + t) + "\n";
      }
    }
  }
  const sloth_unit::TemporaryFile csv("at_points.csv", csv_content);

  const std::vector<AtPointsCase> cases{
      {"W, implicit, block 0", Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(3.)), 0, true},
      {"W, implicit, block 1", Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(3.)), 1, true},
      {"Log, implicit", Coefficient(Glossary::FreeEnergy, Scheme::Implicit, Log(2.)), 1, true},
      {"H, explicit", Coefficient(Glossary::FreeEnergy, Scheme::Explicit, H()), 0, true},
      {"MobilityCross, implicit",
       Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross()), 0, true},
      {"MobilityCross, explicit",
       Coefficient(Glossary::Mobility, Scheme::Explicit, MobilityCross()), 0, true},
      {"SemiImplicitEnergy, semi-implicit",
       Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit, SemiImplicitEnergy()), 0, true},
      {"MobilityX, first coordinate only",
       Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityX()), 1, true},
      {"constant", Coefficient(Glossary::Mobility, 3.5), 0, false},
      {"file", Coefficient(Glossary::Mobility, FileCoefficient(csv.path())), 0, true},
      {"hand-written, coordinates",
       Coefficient(Glossary::Mobility, Scheme::Implicit, OnePlusXPlusY()), 0, false},
  };

  // Values at the points: from the element tables or point by point; values of the unknowns
  // (u, u_old) or at the end of the step (integrators of the time derivative: u_old + dt k)
  for (const bool with_table : {true, false}) {
    for (const bool at_end_of_step : {false, true}) {
      for (const AtPointsCase& c : cases) {
        INFO(c.name << (with_table ? " (element tables)" : " (point by point values)")
                    << (at_end_of_step ? " (end of step)" : ""));
        Coefficient coef = c.coef;
        for (int e = 0; e < fes->GetNE(); ++e) {
          CAPTURE(e);
          const auto r = probe.compare(coef, c.var_blk, *fes, u, e, with_table, at_end_of_step);
          CHECK(r.by_batch == c.by_batch);
          // Coefficient from a file: same tabulated values at the same points
          CHECK(r.max_difference <= (c.name == "file" ? 0. : 1.e-12));
        }
      }
    }
  }
}

// -----------------------------------------------------------------------------
// LinearElasticity: energy of a homogeneous strain. For u = (a x, b y):
//   eps = diag(a, b), R(u).u = integral of sigma:eps = lambda (a + b)^2 + 2 mu (a^2 + b^2)
// on the unit square. Checks that the integrator contributes (a Jacobian test alone also
// passes when the residual and the Jacobian are both zero).
// -----------------------------------------------------------------------------
namespace {
double strain_x(const mfem::Vector& p) { return 0.3 * p[0]; }
double strain_y(const mfem::Vector& p) { return -0.2 * p[1]; }
}  // namespace

TEST_CASE_METHOD(sloth_unit::UnitSquare, "LinearElasticity: energy of a homogeneous strain",
                 "[Integrators][Elasticity]") {
  const double lambda = 2., mu = 0.7, a = 0.3, b = -0.2;
  Context ctx;
  ctx.u_old.push_back(project(strain_x));
  ctx.u_old.push_back(project(strain_y));

  mfem::Array<mfem::ParFiniteElementSpace*> spaces(2);
  spaces[0] = fes.get();
  spaces[1] = fes.get();
  mfem::ParBlockNonlinearForm form(spaces);
  form.AddDomainIntegrator(maker<physics::LinearElasticityIntegrator>(
      {elasticity_coefficients(), elasticity_coefficients()})(ctx));

  const int n = fes->GetTrueVSize();
  mfem::Vector x(2 * n), r(2 * n), x0, x1;
  project(strain_x).GetTrueDofs(x0);
  project(strain_y).GetTrueDofs(x1);
  x.SetVector(x0, 0);
  x.SetVector(x1, n);
  form.Mult(x, r);

  const double energy = mfem::InnerProduct(MPI_COMM_WORLD, x, r);
  CHECK_THAT(energy, WithinAbs(lambda * (a + b) * (a + b) + 2. * mu * (a * a + b * b), 1.e-12));
}

// -----------------------------------------------------------------------------
// Domain integrator coupling two blocks (LinearElasticity) and boundary integrator on one
// block (Neumann) in the same form. MFEM reuses the element matrices of the form for all its
// integrators: the boundary integrator must not leave the off-diagonal blocks of the domain
// integrator in them, otherwise they are added again on the boundary elements.
// -----------------------------------------------------------------------------
TEST_CASE_METHOD(sloth_unit::UnitSquare,
                 "NLFormIntegrators: coupled domain integrator and Neumann boundary integrator",
                 "[Integrators][Elasticity][derivatives]") {
  Context ctx;
  ctx.u_old.push_back(project(phi_old));
  ctx.u_old.push_back(project(phi_old));

  mfem::Array<mfem::ParFiniteElementSpace*> spaces(2);
  spaces[0] = fes.get();
  spaces[1] = fes.get();
  mfem::ParBlockNonlinearForm form(spaces);
  form.AddDomainIntegrator(maker<physics::LinearElasticityIntegrator>(
      {elasticity_coefficients(), elasticity_coefficients()})(ctx));
  Coefficients with_traction = elasticity_coefficients();
  with_traction.add(on_boundary(Coefficient(Glossary::Neumann, 2.), kRight));
  mfem::Array<int> marker(pmesh->bdr_attributes.Max());  // must outlive the form
  marker = 0;
  marker[kRight] = 1;
  form.AddBoundaryIntegrator(bdr_maker<physics::NeumannIntegrator>(
                                 {with_traction, elasticity_coefficients()}, 0, kRight)(ctx),
                             marker);

  mfem::Vector x(2 * fes->GetTrueVSize());
  x.Randomize(5);
  check_gradient(form, x);
}

namespace {
/// @brief Context whose parameters select the spectral split (elastic_split = spectral)
Context spectral_context() {
  Context ctx;
  ctx.params = Parameters(Parameter("elastic_split", std::string("spectral")));
  return ctx;
}
}  // namespace

// -----------------------------------------------------------------------------
// Phase-field fracture: damage equation as a steady Allen-Cahn equation, ElasticEnergy
// -----------------------------------------------------------------------------
// The damage equation of the AT2 model, Gc lc lap d = Gc / lc d - 2 (1 - d) H, is the stationarity
// of the crack energy: Allen-Cahn residual M (df/d(grad d) . grad w + df/dd w), M = 1, with the
// variational energy density f(d, grad d; H) = Gc / (2 lc) (d^2 + lc^2 |grad d|^2) + (1 - d)^2 H
// (JSON: CrackEnergyAT2, with Gc = 2, lc = 0.1; H is the only auxiliary value).
namespace {
template <class W>
Coefficients crack_coefficients() {
  return variational_coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W()));
}

/// @brief Damage form with a uniform history h0
template <class W>
std::unique_ptr<mfem::ParBlockNonlinearForm> damage_form(SlothSquare& square, double h0,
                                                         Context& ctx,
                                                         std::unique_ptr<VARS2D>& history) {
  history = std::make_unique<VARS2D>(square.aux_variable(
      "H", "H", Glossary::ElasticEnergyDensity, [h0](const mfem::Vector&, double) { return h0; }));
  ctx.u_old.push_back(square.project(phi_old));
  ctx.auxvars = {history.get()};
  ctx.aux_old = {history->getVariables()[0].get_gf()};
  return one_block_form(square.fes(), allen_cahn({crack_coefficients<W>()})(ctx));
}
}  // namespace

// AT2 (c0 = 2): uniform damage d0 and history H0, the gradient term vanishes and the residual
// sums to (Gc / lc d0 - 2 (1 - d0) H0) |Omega| (partition of unity, unit square).
TEST_CASE_METHOD(SlothSquare, "Damage equation (AllenCahn): AT2", "[Integrators][Fracture]") {
  const double gc = 2., lc = 0.1, h0 = 3., d0 = 0.4;
  Context ctx;
  std::unique_ptr<VARS2D> history;
  auto form = damage_form<CrackEnergyAT2>(*this, h0, ctx, history);
  SECTION("residual of a uniform damage") {
    mfem::Vector x(fes()->GetTrueVSize()), y(fes()->GetTrueVSize());
    x = d0;
    form->Mult(x, y);
    CHECK_THAT(global_sum(y), WithinAbs(gc / lc * d0 - 2. * (1. - d0) * h0, 1.e-10));
  }
  SECTION("Jacobian") { check_gradient(*form, random_point()); }
}

// Hydrostatic stress of u = (a x, b y), plane strain: sigma_h = (lambda + 2 mu / 3) (a + b)
TEST_CASE_METHOD(SlothSquare, "ElasticEnergy: hydrostatic stress", "[Integrators][Fracture]") {
  const double lambda = 2., mu = 0.7, a = 0.3, b = -0.1;
  auto ux = aux_variable("ux", "ux", Glossary::Displacement_X,
                         [a](const mfem::Vector& p, double) { return a * p[0]; });
  auto uy = aux_variable("uy", "uy", Glossary::Displacement_Y,
                         [b](const mfem::Vector& p, double) { return b * p[1]; });
  Context ctx;
  ctx.params = Parameters(Parameter("quantity", std::string("hydrostatic_stress")));
  ctx.u_old.push_back(project(phi_old));
  ctx.auxvars = {&ux, &uy};
  ctx.aux_old = {ux.getVariables()[0].get_gf(), uy.getVariables()[0].get_gf()};
  auto form = one_block_form(
      fes(), maker<physics::ElasticEnergyIntegrator>({elasticity_coefficients()})(ctx));
  mfem::Vector x(fes()->GetTrueVSize()), y(fes()->GetTrueVSize());
  x = (lambda + 2. * mu / 3.) * (a + b);
  form->Mult(x, y);
  double local = y.Normlinf(), global = 0.;
  MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  CHECK_THAT(global, WithinAbs(0., 1.e-12));
}

// Spectral split, u = (a x, b y), plane strain: eps = diag(a, b, 0).
// Tension (a, b > 0): psi^+ = psi_e = lambda / 2 (a + b)^2 + mu (a^2 + b^2).
// Mixed (a > 0 > b, a + b > 0): psi^+ = lambda / 2 (a + b)^2 + mu a^2.
// Compression (a, b < 0): psi^+ = 0.
TEST_CASE_METHOD(SlothSquare, "ElasticEnergy: spectral split", "[Integrators][Fracture]") {
  const double lambda = 2., mu = 0.7;
  const auto residual_max = [&](double a, double b, double psi) {
    auto ux = aux_variable("ux", "ux", Glossary::Displacement_X,
                           [a](const mfem::Vector& p, double) { return a * p[0]; });
    auto uy = aux_variable("uy", "uy", Glossary::Displacement_Y,
                           [b](const mfem::Vector& p, double) { return b * p[1]; });
    Context ctx = spectral_context();
    ctx.u_old.push_back(project(phi_old));
    ctx.auxvars = {&ux, &uy};
    ctx.aux_old = {ux.getVariables()[0].get_gf(), uy.getVariables()[0].get_gf()};
    auto form = one_block_form(
        fes(), maker<physics::ElasticEnergyIntegrator>({elasticity_coefficients()})(ctx));
    mfem::Vector x(fes()->GetTrueVSize()), y(fes()->GetTrueVSize());
    x = psi;
    form->Mult(x, y);
    double local = y.Normlinf(), global = 0.;
    MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return global;
  };
  SECTION("tension") {
    CHECK_THAT(residual_max(0.3, 0.2, 0.5 * lambda * 0.25 + mu * 0.13), WithinAbs(0., 1.e-12));
  }
  SECTION("mixed") {
    CHECK_THAT(residual_max(0.3, -0.1, 0.5 * lambda * 0.04 + mu * 0.09), WithinAbs(0., 1.e-12));
  }
  SECTION("compression: no driving energy") {
    CHECK_THAT(residual_max(-0.3, -0.2, 0.), WithinAbs(0., 1.e-12));
  }
}

TEST_CASE_METHOD(SlothSquare, "ElasticEnergy: unknown split", "[Integrators][Fracture][errors]") {
  Context ctx;
  ctx.params = Parameters(Parameter("elastic_split", std::string("volumetric")));
  ctx.u_old.push_back(project(phi_old));
  SLOTH_CHECK_MFEM_ERROR_WITH(
      maker<physics::ElasticEnergyIntegrator>({elasticity_coefficients()})(ctx),
      "unknown elastic split");
}

// =============================================================================
// Assembly times (hidden tests [benchmark], to run in Release), e.g. (all, or one physics):
//   ./Unit_Integrators "[benchmark]" --benchmark-samples 10
//   ./Unit_Integrators "[benchmark][AllenCahn]" --benchmark-samples 10 -r xml -o times.xml
// Names of the measures: "<case> | Q<order> | <n>x<n> | <residual|Jacobian>". Coefficients
// evaluated by batch (generated from the JSON file).
// =============================================================================
namespace {
/// @brief Integrator to measure: name, number of blocks, how to build it
struct BenchmarkCase {
  std::string name;
  int nb_blocks;
  std::function<mfem::BlockNonlinearFormIntegrator*(const Context&)> make;
};

/// @brief Two blocks with the variational energy VariationalTwoPhases and M(u_0, u_1)
std::vector<Coefficients> two_phases_variational() {
  const Coefficients c = variational_coefficients(
      Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalTwoPhases()),
      Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross()));
  return {c, c};
}

std::vector<BenchmarkCase> fick_benchmark_cases() {
  const auto fick = [](std::vector<Coefficients> c, const std::string& name) {
    const int nb = static_cast<int>(c.size());
    return BenchmarkCase{name, nb, maker<physics::FickIntegrator>(std::move(c))};
  };
  const auto diffusivity = [](const Coefficient& d) { return Coefficients(d); };
  return {
      fick({diffusivity(Coefficient(Glossary::Diffusivity, 2.))}, "Fick, D constant"),
      fick({diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityPhi()))},
           "Fick, D(u)"),
      fick({diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityCross())),
            diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityCross()))},
           "Fick, 2 blocks, D(u_0, u_1)"),
  };
}

std::vector<BenchmarkCase> cahn_hilliard_benchmark_cases() {
  const auto ch = [](std::vector<Coefficients> c, const std::string& name) {
    const int nb = static_cast<int>(c.size());
    return BenchmarkCase{name, nb, cahn_hilliard(std::move(c))};
  };
  const auto energy = [](auto f) {
    return variational_coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, f));
  };
  const std::vector<Coefficients> two = two_phases_variational();
  return {
      ch({phase_field_coefficients(), phase_field_coefficients(Coefficient(
                                          Glossary::Mobility, Scheme::Implicit, MobilityPhi()))},
         "CahnHilliard, M(phi)"),
      ch({energy(VariationalDoubleWell()), energy(VariationalDoubleWell())},
         "CahnHilliard variational, isotropic"),
      ch({energy(VariationalTwoPhases()), energy(VariationalTwoPhases()), two[0], two[1]},
         "CahnHilliard variational, 2 concentrations"),
  };
}

std::vector<BenchmarkCase> allen_cahn_benchmark_cases() {
  const auto ac = [](std::vector<Coefficients> c, const std::string& name) {
    const int nb = static_cast<int>(c.size());
    return BenchmarkCase{name, nb, allen_cahn(std::move(c))};
  };
  const Coefficients coupled(
      Coefficient(Glossary::FreeEnergy, Scheme::Implicit, CoupledEnergy()),
      Coefficient(Glossary::Capillary, 0.15),
      Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross()),
      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(0.15)));
  return {
      ac({phase_field_coefficients(
             Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))},
         "AllenCahn, 1 phase, M(phi)"),
      ac({coupled, coupled}, "AllenCahn, 2 phases, coupled energy"),
      ac({variational_coefficients(
             Coefficient(Glossary::FreeEnergy, Scheme::Implicit, VariationalDoubleWell()))},
         "AllenCahn variational, isotropic"),
      ac(two_phases_variational(), "AllenCahn variational, 2 phases"),
  };
}

/**
 * @brief Assembly times of the cases with SlothParBlockNonlinearForm (coefficients prepared on
 * the local mesh): residual (Mult) and Jacobian (GetGradient, which includes the parallel
 * assembly of the matrix), on Q1 and Q2 unit squares of 32^2, 64^2 and 128^2 elements.
 */
void measure_assembly_times(const std::vector<BenchmarkCase>& cases) {
  for (const int order : {1, 2}) {
    for (const int n : {32, 64, 128}) {
      const sloth_unit::UnitSquare sq(n, order);
      for (const BenchmarkCase& c : cases) {
        Context ctx;
        for (int b = 0; b < c.nb_blocks; ++b) {
          ctx.u_old.push_back(sq.project(b % 2 ? phi1_old : phi_old));
        }
        mfem::Array<mfem::ParFiniteElementSpace*> spaces(c.nb_blocks);
        for (int b = 0; b < c.nb_blocks; ++b) spaces[b] = sq.fes.get();
        const int size = c.nb_blocks * sq.fes->GetTrueVSize();
        mfem::Vector x(size), y(size);
        x.Randomize(5);
        x *= 0.6;
        x += 0.2;

        SlothParBlockNonlinearForm<VARS2D> form(spaces);
        // The makers build SLOTH integrators (SlothParBlockNonlinearForm expects their base)
        form.AddDomainIntegrator(static_cast<SlothNLFormIntegrator<VARS2D>*>(c.make(ctx)));
        const std::string name = c.name + " | Q" + std::to_string(order) + " | " +
                                 std::to_string(n) + "x" + std::to_string(n);
        BENCHMARK(name + " | residual") {
          form.Mult(x, y);
          return y(0);
        };
        BENCHMARK(name + " | Jacobian") { return &form.GetGradient(x); };
      }
    }
  }
}
}  // namespace

TEST_CASE("Integrators: assembly times, Fick", "[.][benchmark][Fick]") {
  measure_assembly_times(fick_benchmark_cases());
}

TEST_CASE("Integrators: assembly times, Cahn-Hilliard", "[.][benchmark][CahnHilliard]") {
  measure_assembly_times(cahn_hilliard_benchmark_cases());
}

TEST_CASE("Integrators: assembly times, Allen-Cahn", "[.][benchmark][AllenCahn]") {
  measure_assembly_times(allen_cahn_benchmark_cases());
}
