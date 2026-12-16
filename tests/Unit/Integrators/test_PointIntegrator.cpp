/**
 * @file test_PointIntegrator.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Unit tests of the generic integrator by blocks (weak_form::PointIntegrator): same
 * residual and Jacobian as the integrators it replaces
 * @version 0.1
 * @date 2026-12-13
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
#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "Physics/Advection.hpp"
#include "Physics/AllenCahn.hpp"
#include "Physics/Boundary.hpp"
#include "Physics/CahnHilliard.hpp"
#include "Physics/Diffusion.hpp"
#include "Physics/DiffusionFlux.hpp"
#include "Physics/Elasticity.hpp"
#include "Physics/Heat.hpp"
#include "Physics/Melting.hpp"
#include "Physics/Projection.hpp"
#include "Physics/Source.hpp"
#include "Physics/Time.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"
#include "sloth_unit.hpp"

// Coefficients generated at configure time from Integrators/MobilityCoefficients.json
#include "CoupledEnergy.hpp"
#include "FirstAuxiliary.hpp"
#include "MobilityCross.hpp"
#include "MobilityPhi.hpp"
#include "MobilityX.hpp"
#include "TimeSource.hpp"
#include "VariationalEnergies.hpp"
#include "VelocitySign.hpp"
#include "VelocityXY.hpp"

namespace {
using VARS2D = Sloth2D::VARS;
using Integrator = SlothNLFormIntegrator<VARS2D>;
using Maker = std::function<Integrator*(const std::vector<mfem::ParGridFunction>&, double)>;

const Parameters kNoParameters{std::vector<Parameter>{}};

double u0_old(const mfem::Vector& p) {
  return 0.5 + 0.2 * std::sin(3. * p[0]) * std::cos(2. * p[1]);
}
double u1_old(const mfem::Vector& p) {
  return 0.4 + 0.15 * std::cos(2. * p[0]) * std::sin(3. * p[1]);
}

/// Time step of the integrators and time of the time-dependent coefficients
constexpr double kTimeStep = 0.1;
constexpr double kTime = 1.;

/// Relative tolerance of the comparisons: same operations in another order
constexpr double kRoundOff = 1.e-12;

/// @brief Same vectors of true dofs up to the rounding errors (all ranks)
bool same_up_to_rounding(const mfem::Vector& a, const mfem::Vector& b) {
  REQUIRE(a.Size() == b.Size());
  double local[2] = {0., 0.}, global[2] = {0., 0.};
  for (int i = 0; i < a.Size(); ++i) {
    local[0] = std::max(local[0], std::abs(a(i) - b(i)));
    local[1] = std::max(local[1], std::abs(b(i)));
  }
  MPI_Allreduce(local, global, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  CAPTURE(global[0], global[1]);
  return global[0] <= kRoundOff * global[1];
}

/// @brief Builds an integrator with its coefficients (one Coefficients per block), the time step
/// and the weight of the theta-scheme, as OperatorBase does (set_theta, then init)
template <template <class> class INTEGRATOR>
Maker maker(std::vector<Coefficients> coefficients) {
  return [coefficients](const std::vector<mfem::ParGridFunction>& u_old, const double theta) {
    Integrator* integrator = new INTEGRATOR<VARS2D>(Geometry::Cartesian, kTimeStep, u_old, {},
                                                    kNoParameters, {}, coefficients);
    integrator->set_physical_time_step(kTimeStep);
    integrator->set_theta(theta);
    integrator->init();
    return integrator;
  };
}

/// @brief Builds a boundary integrator of the block on the boundary bdr (attribute - 1)
template <template <class> class INTEGRATOR>
Maker boundary_maker(std::vector<Coefficients> coefficients, const int block, const int bdr) {
  return [coefficients, block, bdr](const std::vector<mfem::ParGridFunction>& u_old,
                                    const double theta) {
    Integrator* integrator = new INTEGRATOR<VARS2D>(
        Geometry::Cartesian, kTimeStep, u_old, {}, kNoParameters, {}, coefficients,
        static_cast<unsigned int>(block), static_cast<unsigned int>(bdr));
    integrator->set_physical_time_step(kTimeStep);
    integrator->set_theta(theta);
    integrator->init();
    return integrator;
  };
}

/**
 * @brief Assembles the reference integrator and the generic one with the form FORM, and checks
 * that the residuals and the products J v are the same up to the rounding errors.
 *
 * @param bdr Boundary (attribute - 1) of boundary integrators, -1 for domain integrators
 */
template <class FORM>
void check_same_assembly(mfem::Array<mfem::ParFiniteElementSpace*>& spaces,
                         const std::function<Integrator*()>& make_reference,
                         const std::function<Integrator*()>& make_generic, const int bdr) {
  mfem::Array<int> marker(spaces[0]->GetMesh()->bdr_attributes.Max());  // must outlive the forms
  marker = 0;
  FORM reference(spaces);
  FORM generic(spaces);
  if (bdr < 0) {
    reference.AddDomainIntegrator(make_reference());
    generic.AddDomainIntegrator(make_generic());
  } else {
    marker[bdr] = 1;
    reference.AddBoundaryIntegrator(make_reference(), marker);
    generic.AddBoundaryIntegrator(make_generic(), marker);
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
  generic.Mult(x, y);
  CHECK(same_up_to_rounding(y, y_reference));

  mfem::Vector jv_reference(size), jv(size);
  reference.GetGradient(x).Mult(v, jv_reference);
  generic.GetGradient(x).Mult(v, jv);
  CHECK(same_up_to_rounding(jv, jv_reference));
}

/// @brief Builds the generic integrator of the first variant of a physics that applies (see
/// weak_form::make_integrator), as the factory does
template <class... Variants>
Maker variants_maker(std::vector<Coefficients> coefficients) {
  return [coefficients](const std::vector<mfem::ParGridFunction>& u_old, const double theta) {
    Integrator* integrator = weak_form::make_integrator<VARS2D, Variants...>(
        Geometry::Cartesian, kTimeStep, u_old, {}, kNoParameters, {}, coefficients);
    integrator->set_physical_time_step(kTimeStep);
    integrator->set_theta(theta);
    integrator->init();
    return integrator;
  };
}

/// @brief Coefficients of a phase-field block: classic free energy W, capillary coefficient and
/// the given mobility
Coefficients phase_field_coefficients(const Coefficient& mobility) {
  const double lambda = 0.15, omega = 120.;
  return Coefficients(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, W(omega)),
                      Coefficient(Glossary::Capillary, lambda), mobility,
                      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(lambda)));
}

/// @brief Coefficients of a phase-field block with a variational free energy (no Capillary)
Coefficients variational_coefficients(const Coefficient& energy,
                                      const Coefficient& mobility = Coefficient(Glossary::Mobility,
                                                                                1.)) {
  return Coefficients(energy, mobility);
}

/// @brief Integrator to compare: name, number of blocks, reference and generic integrators
struct Case {
  std::string name;
  int nb_blocks;
  Maker reference;
  Maker generic;
  bool theta_scheme = true;  ///< theta = 1/2 accepted (not for a non-isotropic energy)
  int bdr = -1;              ///< boundary (attribute - 1) of a boundary integrator
};

/// Boundary of the boundary conditions: right side x = 1 (attribute - 1 of the unit square)
constexpr int kRight = 1;

/// @brief Coefficient attached to the right side (as given by the user in SLOTH)
Coefficient on_right(Coefficient c) {
  c.set_bdr_index_coef({kRight});
  return c;
}

/// @brief Case of a boundary integrator of the block on the right side (theta-scheme if
/// theta_scheme)
template <template <class> class REFERENCE, template <class> class GENERIC>
Case boundary_case(std::vector<Coefficients> c, const std::string& name, const int block = 0,
                   const bool theta_scheme = false) {
  const int nb = static_cast<int>(c.size());
  return Case{name, nb, boundary_maker<REFERENCE>(c, block, kRight),
              boundary_maker<GENERIC>(c, block, kRight), theta_scheme, kRight};
}

/// @brief Case of an integrator without theta-scheme (one Coefficients per block)
template <template <class> class REFERENCE, template <class> class GENERIC>
Case without_theta(std::vector<Coefficients> c, const std::string& name) {
  const int nb = static_cast<int>(c.size());
  return Case{name, nb, maker<REFERENCE>(c), maker<GENERIC>(c), false};
}

std::vector<Case> cases() {
  const auto fick = [](std::vector<Coefficients> c, const std::string& name, const int nb) {
    return Case{name, nb, maker<FickNLFormIntegrator>(c), maker<physics::FickIntegrator>(c)};
  };
  const auto diffusivity = [](const Coefficient& d) { return Coefficients(d); };
  // Cahn-Hilliard: variant chosen as by the factory (variational free energy or not)
  const auto ch = [](std::vector<Coefficients> c, const std::string& name,
                     const bool theta_scheme = true) {
    const int nb = static_cast<int>(c.size());
    return Case{name, nb, maker<CahnHilliardNLFormIntegrator>(c),
                variants_maker<physics::CahnHilliardVariational, physics::CahnHilliard>(c),
                theta_scheme};
  };
  const auto energy = [](const Coefficient& f) { return variational_coefficients(f); };
  const auto implicit_energy = [](auto f) {
    return Coefficient(Glossary::FreeEnergy, Scheme::Implicit, std::move(f));
  };
  const Coefficients constant = phase_field_coefficients(Coefficient(Glossary::Mobility, 1.));
  // Allen-Cahn: variant chosen as by the factory (variational free energy or not)
  const auto ac = [](std::vector<Coefficients> c, const std::string& name,
                     const bool theta_scheme = true) {
    const int nb = static_cast<int>(c.size());
    return Case{name, nb, maker<AllenCahnNLFormIntegrator>(c),
                variants_maker<physics::AllenCahnVariational, physics::AllenCahn>(c),
                theta_scheme};
  };
  const Coefficients coupled(
      Coefficient(Glossary::FreeEnergy, Scheme::Implicit, CoupledEnergy()),
      Coefficient(Glossary::Capillary, 0.15),
      Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross()),
      Coefficient(Glossary::GradEnergy, Scheme::Implicit, GradientEnergy(0.15)));
  const auto h_mobility = [](const double a) {
    return phase_field_coefficients(Coefficient(Glossary::Mobility, Scheme::Implicit, H(a)));
  };
  const auto source = [](std::vector<Coefficients> c, const std::string& name) {
    const int nb = static_cast<int>(c.size());
    return Case{name, nb, maker<SourceTermNLFormIntegrator>(c),
                maker<physics::SourceTermIntegrator>(c)};
  };
  const auto implicit_source = [](auto f) {
    return Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Implicit, std::move(f)));
  };
  const auto relaxation = [](std::vector<Coefficients> c, const std::string& name) {
    const int nb = static_cast<int>(c.size());
    return Case{name, nb, maker<RelaxationTimeNLFormIntegrator>(c),
                variants_maker<physics::RelaxationTimeVariational, physics::RelaxationTime>(c),
                false};
  };
  const auto implicit = [](const GlossaryQuantity& type, auto f) {
    return Coefficient(type, Scheme::Implicit, std::move(f));
  };
  // (1 + t^2) u at the time of the step: evaluated at t - (1 - theta) dt by the theta-scheme
  Coefficient time_source(Glossary::SourceTerm, Scheme::Implicit, TimeSource());
  time_source.set_time(kTime);
  // Advection: velocity of a block (value only, not derived)
  const auto velocity = [](const double vx, const double vy) {
    return Coefficients(Coefficient(Glossary::Velocity_X, vx),
                        Coefficient(Glossary::Velocity_Y, vy));
  };
  // v = (1/2 - y, 1/2 + x y): on the right side, outflow for y < 1/2 and inflow for y > 1/2
  const Coefficients varying_velocity(implicit(Glossary::Velocity_X, VelocitySign()),
                                      implicit(Glossary::Velocity_Y, VelocityXY()));
  const auto with_inflow = [](Coefficients c, const Coefficient& inflow) {
    c.add(on_right(inflow));
    return c;
  };
  const Coefficient constant_inflow(Glossary::Inflow, 0.3);
  // (1 + t^2) u at the time of the step: evaluated at t - (1 - theta) dt by the theta-scheme
  Coefficient time_inflow(Glossary::Inflow, Scheme::Implicit, TimeSource());
  time_inflow.set_time(kTime);
  const auto advection = [](std::vector<Coefficients> c, const std::string& name) {
    const int nb = static_cast<int>(c.size());
    return Case{name, nb, maker<AdvectionNLFormIntegrator>(c),
                maker<physics::AdvectionIntegrator>(c)};
  };
  return {
      fick({diffusivity(Coefficient(Glossary::Diffusivity, 2.))}, "Fick, D constant", 1),
      fick({diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityPhi()))},
           "Fick, D(u)", 1),
      fick({diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, H(2.))),
            diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, H(2.)))},
           "Fick, 2 blocks, D = H(u_b) per block", 2),
      fick({diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Explicit, MobilityCross())),
            diffusivity(Coefficient(Glossary::Diffusivity, Scheme::Implicit, MobilityCross()))},
           "Fick, 2 blocks, D(u_0, u_1) explicit and implicit", 2),
      Case{"Fourier, lambda(T)", 1,
           maker<FourierNLFormIntegrator>(
               {Coefficients(Coefficient(Glossary::Conductivity, Scheme::Implicit, H(3.)))}),
           maker<physics::FourierIntegrator>(
               {Coefficients(Coefficient(Glossary::Conductivity, Scheme::Implicit, H(3.)))})},
      ch({constant, constant}, "CahnHilliard, W(phi), M constant"),
      ch({constant, phase_field_coefficients(
                        Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))},
         "CahnHilliard, mobility M(phi)"),
      ch({constant,
          phase_field_coefficients(Coefficient(Glossary::Mobility, Scheme::Implicit, H(2.)))},
         "CahnHilliard, degenerate mobility H(phi)"),
      ch({energy(implicit_energy(VariationalDoubleWell())),
          energy(implicit_energy(VariationalDoubleWell()))},
         "CahnHilliard variational, isotropic energy"),
      ch({energy(implicit_energy(VariationalKappaPhi())),
          variational_coefficients(
              implicit_energy(VariationalKappaPhi()),
              Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))},
         "CahnHilliard variational, kappa(phi) and M(phi)", false),
      ch({energy(implicit_energy(VariationalAnisotropic())),
          energy(implicit_energy(VariationalAnisotropic()))},
         "CahnHilliard variational, anisotropic energy", false),
      ch({energy(Coefficient(Glossary::FreeEnergy, Scheme::Explicit, VariationalKappaPhi())),
          energy(Coefficient(Glossary::FreeEnergy, Scheme::Explicit, VariationalKappaPhi()))},
         "CahnHilliard variational, explicit energy", false),
      ch({energy(implicit_energy(VariationalTwoPhases())),
          energy(implicit_energy(VariationalTwoPhases())),
          variational_coefficients(
              implicit_energy(VariationalTwoPhases()),
              Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross())),
          variational_coefficients(
              implicit_energy(VariationalTwoPhases()),
              Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross()))},
         "CahnHilliard variational, 2 concentrations, cross gradient term and M(c0, c1)", false),
      ac({constant}, "AllenCahn, 1 phase, M constant"),
      ac({phase_field_coefficients(
             Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))},
         "AllenCahn, 1 phase, M(phi)"),
      ac({coupled, coupled}, "AllenCahn, 2 phases, M(phi0, phi1), coupled energy"),
      ac({h_mobility(2.), h_mobility(2.)}, "AllenCahn, 2 phases, W(phi_b) and M = H(phi_b)"),
      ac({energy(implicit_energy(VariationalDoubleWell()))},
         "AllenCahn variational, isotropic energy"),
      ac({variational_coefficients(
             implicit_energy(VariationalKappaPhi()),
             Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))},
         "AllenCahn variational, kappa(phi) and M(phi)", false),
      ac({energy(implicit_energy(VariationalAnisotropic()))},
         "AllenCahn variational, anisotropic energy", false),
      ac({variational_coefficients(
              implicit_energy(VariationalTwoPhases()),
              Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross())),
          variational_coefficients(
              implicit_energy(VariationalTwoPhases()),
              Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross()))},
         "AllenCahn variational, 2 phases, cross gradient term and M(phi0, phi1)", false),
      ac({variational_coefficients(
             Coefficient(Glossary::FreeEnergy, Scheme::Explicit, VariationalDoubleWell()),
             Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))},
         "AllenCahn variational, explicit energy and M(phi)", false),
      ac({energy(Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit,
                             VariationalSemiImplicit()))},
         "AllenCahn variational, semi-implicit energy", false),
      // Split Allen-Cahn: no theta-scheme
      Case{"SplitAllenCahn, W(phi), M constant", 2, maker<BlockAllenCahnNLFormIntegrator>(
               {constant, constant}),
           maker<physics::SplitAllenCahnIntegrator>({constant, constant}), false},
      Case{"SplitAllenCahn, mobility M(phi)", 2,
           maker<BlockAllenCahnNLFormIntegrator>(
               {constant, phase_field_coefficients(
                              Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))}),
           maker<physics::SplitAllenCahnIntegrator>(
               {constant, phase_field_coefficients(
                              Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))}),
           false},
      // Source terms
      source({implicit_source(W(4.))}, "SourceTerm, implicit W(u)"),
      source({implicit_source(H(4.)), Coefficients(Coefficient(Glossary::SourceTerm, 2.))},
             "SourceTerm, 2 blocks, H(u_b) and constant"),
      source({implicit_source(MobilityCross()),
              Coefficients(Coefficient(Glossary::SourceTerm, Scheme::Explicit, MobilityCross()))},
             "SourceTerm, 2 blocks, f(u_0, u_1) implicit and explicit"),
      source({implicit_source(MobilityX()), Coefficients(Coefficient(Glossary::SourceTerm, 0.))},
             "SourceTerm, coordinates"),
      source({Coefficients(time_source)}, "SourceTerm, time-dependent (1 + t^2) u"),
      // Boundary conditions
      boundary_case<RobinNLFormIntegrator, physics::RobinIntegrator>(
          {Coefficients(on_right(Coefficient(Glossary::Robin_a, 2.)),
                        on_right(Coefficient(Glossary::Robin_b, 3.)))},
          "Robin, a and b constant"),
      boundary_case<RobinNLFormIntegrator, physics::RobinIntegrator>(
          {Coefficients(on_right(implicit(Glossary::Robin_a, MobilityPhi())),
                        on_right(implicit(Glossary::Robin_b, W(3.))))},
          "Robin, a(u) and b(u)"),
      boundary_case<RobinNLFormIntegrator, physics::RobinIntegrator>(
          {Coefficients(), Coefficients(on_right(implicit(Glossary::Robin_a, H(2.))),
                                        on_right(Coefficient(Glossary::Robin_b, 3.)))},
          "Robin on block 1 of 2, a(u_1)", 1),
      boundary_case<NeumannNLFormIntegrator, physics::NeumannIntegrator>(
          {Coefficients(on_right(Coefficient(Glossary::Neumann, 3.)))}, "Neumann, constant"),
      boundary_case<NeumannNLFormIntegrator, physics::NeumannIntegrator>(
          {Coefficients(on_right(implicit(Glossary::Neumann, H(2.))))}, "Neumann, b(u)"),
      boundary_case<NeumannNLFormIntegrator, physics::NeumannIntegrator>({Coefficients()},
                                                                       "Neumann, homogeneous"),
      // Advection
      advection({velocity(1., 0.5)}, "Advection, constant velocity"),
      advection({velocity(1., 0.5), varying_velocity}, "Advection, 2 blocks, constant and v(x, y)"),
      advection({Coefficients(), velocity(-0.5, 1.)}, "Advection, 2 blocks, block 0 not advected"),
      Case{"SplitAdvection, v(x, y)", 2,
           maker<SplitAdvectionNLFormIntegrator>({varying_velocity, Coefficients()}),
           maker<physics::SplitAdvectionIntegrator>({varying_velocity, Coefficients()})},
      boundary_case<AdvectionBoundaryNLFormIntegrator, physics::AdvectionBoundaryIntegrator>(
          {with_inflow(varying_velocity, constant_inflow)},
          "AdvectionBoundary, inflow and outflow, constant inflow", 0, true),
      boundary_case<AdvectionBoundaryNLFormIntegrator, physics::AdvectionBoundaryIntegrator>(
          {with_inflow(varying_velocity, time_inflow)},
          "AdvectionBoundary, time-dependent inflow (1 + t^2) u", 0, true),
      boundary_case<AdvectionBoundaryNLFormIntegrator, physics::AdvectionBoundaryIntegrator>(
          {Coefficients(), with_inflow(velocity(1., 0.5), constant_inflow)},
          "AdvectionBoundary on block 1 of 2, outflow only", 1, true),
      boundary_case<AdvectionBoundaryCHNLFormIntegrator, physics::AdvectionBoundaryCHIntegrator>(
          {with_inflow(varying_velocity, constant_inflow), Coefficients()},
          "AdvectionBoundaryCH, inflow and outflow", 0, true),
      // Time derivatives
      without_theta<TimeNLFormIntegrator, physics::TimeDerivativeIntegrator>(
          {Coefficients()}, "TimeDerivative, A = B = 1"),
      without_theta<TimeNLFormIntegrator, physics::TimeDerivativeIntegrator>(
          {Coefficients(implicit(Glossary::ExplicitTime_A, H(2.)),
                        implicit(Glossary::ExplicitTime_B, W(5.))),
           Coefficients(implicit(Glossary::ExplicitTime_A, H(3.)),
                        Coefficient(Glossary::ExplicitTime_B, 2.))},
          "TimeDerivative, 2 blocks, implicit A(u_b) and B(u_b)"),
      without_theta<TimeNLFormIntegrator, physics::TimeDerivativeIntegrator>(
          {Coefficients(implicit(Glossary::ExplicitTime_A, MobilityCross())),
           Coefficients(
               Coefficient(Glossary::ExplicitTime_A, Scheme::Explicit, MobilityCross()))},
          "TimeDerivative, 2 blocks, A(u_0, u_1) implicit and explicit"),
      without_theta<HeatTimeNLFormIntegrator, physics::HeatTimeIntegrator>(
          {Coefficients(Coefficient(Glossary::Concentration, 2.),
                        Coefficient(Glossary::Cp, Scheme::Explicit, W(5.)))},
          "HeatTime, rho constant and explicit Cp(T)"),
      without_theta<HeatTimeNLFormIntegrator, physics::HeatTimeIntegrator>(
          {Coefficients(implicit(Glossary::Concentration, H(2.)), implicit(Glossary::Cp, W(5.)))},
          "HeatTime, implicit rho(T) and Cp(T)"),
      without_theta<RelaxationTimeNLFormIntegrator, physics::RelaxationTimeIntegrator>(
          {Coefficients()}, "RelaxationTime, tau = 1"),
      without_theta<RelaxationTimeNLFormIntegrator, physics::RelaxationTimeIntegrator>(
          {Coefficients(implicit(Glossary::RelaxationTime, H(2.))),
           Coefficients(Coefficient(Glossary::RelaxationTime, 3.))},
          "RelaxationTime, 2 blocks, implicit tau(u_b) and constant"),
      // Variational relaxation time tau(u, grad u): variant chosen as by the factory
      relaxation({Coefficients(implicit(Glossary::RelaxationTime, VariationalTau()))},
                 "RelaxationTime, variational implicit tau(phi, grad phi)"),
      relaxation({Coefficients(
                     Coefficient(Glossary::RelaxationTime, Scheme::Explicit, VariationalTau()))},
                 "RelaxationTime, variational explicit tau(phi, grad phi)"),
      relaxation({Coefficients(Coefficient(Glossary::RelaxationTime, Scheme::SemiImplicit,
                                           VariationalSemiImplicit()))},
                 "RelaxationTime, variational semi-implicit tau(phi, phi_old)"),
      relaxation({Coefficients(implicit(Glossary::RelaxationTime, VariationalTau())),
                  Coefficients(Coefficient(Glossary::RelaxationTime, 3.))},
                 "RelaxationTime, 2 blocks, variational tau(phi_0) and constant"),
      relaxation({Coefficients(implicit(Glossary::RelaxationTime, VariationalTwoPhases())),
                  Coefficients(implicit(Glossary::RelaxationTime, H(2.)))},
                 "RelaxationTime, 2 blocks, variational tau(phi_0, phi_1) and implicit tau(u_1)"),
      without_theta<TimeCHNLFormIntegrator, physics::SplitTimeDerivativeIntegrator>(
          {Coefficients(), Coefficients()}, "SplitTimeDerivative, A = 1"),
      without_theta<TimeCHNLFormIntegrator, physics::SplitTimeDerivativeIntegrator>(
          {Coefficients(), Coefficients(implicit(Glossary::ExplicitTime_A, H(2.)))},
          "SplitTimeDerivative, implicit A(c)"),
      // Linear elasticity: one block per component, Lame parameters of the block 0 for all
      // the rows (values only)
      without_theta<LinearElasticityNLFormIntegrator, physics::LinearElasticityIntegrator>(
          {Coefficients(Coefficient(Glossary::LameFirstParameter, 2.),
                        Coefficient(Glossary::ShearModulus, 1.5)),
           Coefficients(Coefficient(Glossary::LameFirstParameter, 2.),
                        Coefficient(Glossary::ShearModulus, 1.5))},
          "LinearElasticity, lambda and mu constant"),
      without_theta<LinearElasticityNLFormIntegrator, physics::LinearElasticityIntegrator>(
          {Coefficients(Coefficient(Glossary::LameFirstParameter, 2.),
                        Coefficient(Glossary::ShearModulus, 1.5)),
           Coefficients(Coefficient(Glossary::LameFirstParameter, 7.),
                        Coefficient(Glossary::ShearModulus, 4.))},
          "LinearElasticity, other values on the block 1 (not read)"),
      without_theta<LinearElasticityNLFormIntegrator, physics::LinearElasticityIntegrator>(
          {Coefficients(implicit(Glossary::LameFirstParameter, MobilityX()),
                        implicit(Glossary::ShearModulus, MobilityCross())),
           Coefficients(implicit(Glossary::LameFirstParameter, MobilityX()),
                        implicit(Glossary::ShearModulus, MobilityCross()))},
          "LinearElasticity, lambda(x, u) and mu(u), not derived"),
  };
}

/// @brief All the cases on the finite element space of sq, for theta = 1 and theta = 1/2, with
/// the coefficients evaluated element by element (mfem::ParBlockNonlinearForm) and prepared on
/// the local mesh (SlothParBlockNonlinearForm)
void check_all_cases(const sloth_unit::UnitSquare& sq) {
  for (const Case& c : cases()) {
    for (const double theta : {1., 0.5}) {
      if (theta != 1. && !c.theta_scheme) continue;
      INFO(c.name << ", theta = " << theta);
      std::vector<mfem::ParGridFunction> u_old;
      for (int b = 0; b < c.nb_blocks; ++b) u_old.push_back(sq.project(b % 2 ? u1_old : u0_old));
      mfem::Array<mfem::ParFiniteElementSpace*> spaces(c.nb_blocks);
      for (int b = 0; b < c.nb_blocks; ++b) spaces[b] = sq.fes.get();
      const auto reference = [&]() { return c.reference(u_old, theta); };
      const auto generic = [&]() { return c.generic(u_old, theta); };
      check_same_assembly<mfem::ParBlockNonlinearForm>(spaces, reference, generic, c.bdr);
      check_same_assembly<SlothParBlockNonlinearForm<VARS2D>>(spaces, reference, generic, c.bdr);
    }
  }
}
}  // namespace

TEST_CASE("PointIntegrator: same assembly as the reference integrators, Q1",
          "[Integrators][PointIntegrator]") {
  check_all_cases(sloth_unit::UnitSquare(4, 1));
}

TEST_CASE("PointIntegrator: same assembly as the reference integrators, Q2",
          "[Integrators][PointIntegrator]") {
  check_all_cases(sloth_unit::UnitSquare(4, 2));
}

namespace {
//////////////////////////////////////////////////////////////////////////////
// Integrators with auxiliary variables: SLOTH Variables recognised by their symbol (additional
// information), whose grid functions live on the mesh of a SpatialDiscretization
//////////////////////////////////////////////////////////////////////////////
using SPA2D = Sloth2D::SPA;
using BCS2D = Sloth2D::BCS;
using VAR2D = Sloth2D::VAR;

/// @brief Unit square 4 x 4 of a SpatialDiscretization of order 'order', Neumann everywhere
struct AuxSquare {
  std::unique_ptr<SPA2D> spatial;
  std::unique_ptr<BCS2D> bcs;

  explicit AuxSquare(const int order) {
    spatial = std::make_unique<SPA2D>("InlineSquareWithQuadrangles", order, 0,
                                      std::make_tuple(4, 4, 1., 1.));
    auto neumann = {Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                    Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann")};
    bcs = std::make_unique<BCS2D>(spatial.get(), neumann);
  }

  mfem::ParFiniteElementSpace* fes() const { return spatial->get_finite_element_space(); }

  mfem::ParGridFunction project(double (*f)(const mfem::Vector&)) const {
    mfem::ParGridFunction gf(fes());
    mfem::FunctionCoefficient c(f);
    gf.ProjectCoefficient(c);
    return gf;
  }

  /// @brief Auxiliary variable of symbol 'symbol' (its additional information)
  VARS2D aux_variable(const std::string& symbol, const GlossaryQuantity& qty,
                      std::function<double(const mfem::Vector&, double)> f) const {
    auto v = VAR2D(spatial.get(), *bcs, symbol, qty, 2, AnalyticalFunctions<2>(f));
    v.set_additional_information(symbol);
    return VARS2D(v);
  }

  /// @brief Auxiliary variable of a phase: additional information [phase, symbol]
  VARS2D phase_variable(const std::string& phase, const std::string& symbol,
                        std::function<double(const mfem::Vector&, double)> f) const {
    auto v = VAR2D(spatial.get(), *bcs, phase + "_" + symbol, Glossary::Default, 2,
                   AnalyticalFunctions<2>(f));
    v.set_additional_information(phase, symbol);
    return VARS2D(v);
  }
};

/// @brief Arguments of the integrators with auxiliary variables
struct AuxData {
  std::vector<mfem::ParGridFunction> u_old;
  std::vector<mfem::ParGridFunction> aux_old;
  Parameters params{std::vector<Parameter>{}};
  std::vector<VARS2D*> auxvars;
};

using AuxMaker = std::function<Integrator*(const AuxData&, double)>;

/// @brief Integrator with the auxiliary variables of data (see maker)
template <template <class> class INTEGRATOR>
AuxMaker aux_maker(std::vector<Coefficients> coefficients) {
  return [coefficients](const AuxData& d, const double theta) {
    Integrator* integrator = new INTEGRATOR<VARS2D>(Geometry::Cartesian, kTimeStep, d.u_old,
                                                    d.aux_old, d.params, d.auxvars, coefficients);
    integrator->set_physical_time_step(kTimeStep);
    integrator->set_theta(theta);
    integrator->init();
    return integrator;
  };
}

/// @brief Generic integrator of the first variant that applies (see variants_maker)
template <class... Variants>
AuxMaker aux_variants_maker(std::vector<Coefficients> coefficients) {
  return [coefficients](const AuxData& d, const double theta) {
    Integrator* integrator = weak_form::make_integrator<VARS2D, Variants...>(
        Geometry::Cartesian, kTimeStep, d.u_old, d.aux_old, d.params, d.auxvars, coefficients);
    integrator->set_physical_time_step(kTimeStep);
    integrator->set_theta(theta);
    integrator->init();
    return integrator;
  };
}

/// @brief Boundary integrator of the block on the right side (see boundary_maker)
template <template <class> class INTEGRATOR>
AuxMaker aux_boundary_maker(std::vector<Coefficients> coefficients, const int block) {
  return [coefficients, block](const AuxData& d, const double theta) {
    Integrator* integrator = new INTEGRATOR<VARS2D>(
        Geometry::Cartesian, kTimeStep, d.u_old, d.aux_old, d.params, d.auxvars, coefficients,
        static_cast<unsigned int>(block), static_cast<unsigned int>(kRight));
    integrator->set_physical_time_step(kTimeStep);
    integrator->set_theta(theta);
    integrator->init();
    return integrator;
  };
}

struct AuxCase {
  std::string name;
  int nb_blocks;
  AuxMaker reference;
  AuxMaker generic;
  bool theta_scheme = false;  ///< theta = 1/2 also
  int bdr = -1;               ///< boundary (attribute - 1) of a boundary integrator
};

/// Auxiliary variables: phase field phi (symbol "phi") and a (symbol "a", parameter
/// "velocity_gradient" of the gradient velocities v = alpha grad(a))
double phi_now(const mfem::Vector& p, double) { return 0.4 + 0.1 * p[0] + 0.05 * p[1] * p[1]; }
double phi_before(const mfem::Vector& p) { return 0.35 + 0.05 * std::sin(3. * p[0]) * p[1]; }
/// On the right side, da/dx = y - 0.3: inflow (v.n < 0) for y < 0.3, outflow above (alpha > 0)
double a_now(const mfem::Vector& p, double) { return p[0] * (p[1] - 0.5) + 0.1 * p[0] * p[0]; }
double a_before(const mfem::Vector& p) { return 0.5 * p[0] * p[1]; }
/// Temperature T (symbol "T"): above the melting temperature 1100 for x > 0.5
double T_now(const mfem::Vector& p, double) { return 1000. + 200. * p[0] + 10. * p[1]; }
double T_before(const mfem::Vector& p) { return 1000. + 150. * p[0]; }

std::vector<AuxCase> aux_cases() {
  const auto latent_heat = [](std::vector<Coefficients> c, const std::string& name) {
    const int nb = static_cast<int>(c.size());
    return AuxCase{
        name, nb, aux_maker<LatentHeatNLFormIntegrator>(c),
        aux_variants_maker<physics::LatentHeatLinear, physics::LatentHeatDissipative>(c)};
  };
  const auto implicit = [](const GlossaryQuantity& type, auto f) {
    return Coefficient(type, Scheme::Implicit, std::move(f));
  };
  const auto melting = [](const Coefficient& mobility) {
    return Coefficients(mobility,
                        Coefficient(Glossary::InterpolationFunction, Scheme::Implicit, H()));
  };
  const Coefficient mobility_phi = implicit(Glossary::Mobility, MobilityPhi());
  const Coefficient mobility_cross = implicit(Glossary::Mobility, MobilityCross());
  // First auxiliary variable: phi
  const Coefficient alpha_phi = implicit(Glossary::VelocityPrefactor, FirstAuxiliary());
  Coefficients with_inflow(Coefficient(Glossary::VelocityPrefactor, 1.5));
  with_inflow.add(on_right(Coefficient(Glossary::Inflow, 0.3)));
  return {
      // Latent heat
      latent_heat({Coefficients(Coefficient(Glossary::Mobility, 2.))},
                  "LatentHeat, dissipative, M constant"),
      latent_heat({Coefficients(implicit(Glossary::Mobility, MobilityPhi()))},
                  "LatentHeat, dissipative, M(T)"),
      latent_heat({Coefficients(Coefficient(Glossary::LatentHeat, 3.)),
                   Coefficients(Coefficient(Glossary::LatentHeat, 2.))},
                  "LatentHeat, linear, 2 blocks, L constant"),
      latent_heat({Coefficients(implicit(Glossary::LatentHeat, MobilityPhi()))},
                  "LatentHeat, linear, L(T)"),
      latent_heat({Coefficients(implicit(Glossary::LatentHeat, FirstAuxiliary()))},
                  "LatentHeat, linear, L(phi) of the auxiliary phase field"),
      // Melting: parameters "melting_factor", "melting_temperature", "melting_enthalpy"
      AuxCase{"MeltingConstant, M constant", 1,
              aux_maker<MeltingConstantNLFormIntegrator>(
                  {melting(Coefficient(Glossary::Mobility, 3.))}),
              aux_maker<physics::MeltingConstantIntegrator>(
                  {melting(Coefficient(Glossary::Mobility, 3.))})},
      AuxCase{"MeltingConstant, M(u)", 1,
              aux_maker<MeltingConstantNLFormIntegrator>({melting(mobility_phi)}),
              aux_maker<physics::MeltingConstantIntegrator>({melting(mobility_phi)})},
      AuxCase{"MeltingConstant, 2 blocks, M(u0, u1)", 2,
              aux_maker<MeltingConstantNLFormIntegrator>(
                  {melting(mobility_cross), melting(mobility_cross)}),
              aux_maker<physics::MeltingConstantIntegrator>(
                  {melting(mobility_cross), melting(mobility_cross)})},
      AuxCase{"MeltingTemperature, M constant", 1,
              aux_maker<MeltingTemperatureNLFormIntegrator>(
                  {melting(Coefficient(Glossary::Mobility, 3.))}),
              aux_maker<physics::MeltingTemperatureIntegrator>(
                  {melting(Coefficient(Glossary::Mobility, 3.))})},
      AuxCase{"MeltingTemperature, M(u)", 1,
              aux_maker<MeltingTemperatureNLFormIntegrator>({melting(mobility_phi)}),
              aux_maker<physics::MeltingTemperatureIntegrator>({melting(mobility_phi)})},
      AuxCase{"MeltingTemperature, 2 blocks, M(u0, u1)", 2,
              aux_maker<MeltingTemperatureNLFormIntegrator>(
                  {melting(mobility_cross), melting(mobility_cross)}),
              aux_maker<physics::MeltingTemperatureIntegrator>(
                  {melting(mobility_cross), melting(mobility_cross)})},
      // Gradient velocities v = alpha grad(a)
      AuxCase{"Advection, v = alpha grad(a), alpha constant", 1,
              aux_maker<AdvectionNLFormIntegrator>(
                  {Coefficients(Coefficient(Glossary::VelocityPrefactor, 1.5))}),
              aux_maker<physics::AdvectionIntegrator>(
                  {Coefficients(Coefficient(Glossary::VelocityPrefactor, 1.5))}),
              true},
      AuxCase{"Advection, v = alpha(phi) grad(a)", 1,
              aux_maker<AdvectionNLFormIntegrator>({Coefficients(alpha_phi)}),
              aux_maker<physics::AdvectionIntegrator>({Coefficients(alpha_phi)}), true},
      AuxCase{"AdvectionBoundary, v = alpha grad(a), inflow and outflow", 1,
              aux_boundary_maker<AdvectionBoundaryNLFormIntegrator>({with_inflow}, 0),
              aux_boundary_maker<physics::AdvectionBoundaryIntegrator>({with_inflow}, 0), true,
              kRight},
  };
}

/// @brief Cases with the auxiliary variables of data, for theta = 1 (and 1/2 if accepted), forms
/// of check_all_cases
void check_cases_with(const AuxSquare& sq, AuxData& data, const std::vector<AuxCase>& cases,
                      const int order) {
  for (const AuxCase& c : cases) {
    for (const double theta : {1., 0.5}) {
      if (theta != 1. && !c.theta_scheme) continue;
      INFO(c.name << ", Q" << order << ", theta = " << theta);
      data.u_old.clear();
      for (int b = 0; b < c.nb_blocks; ++b) {
        data.u_old.push_back(sq.project(b % 2 ? u1_old : u0_old));
      }
      mfem::Array<mfem::ParFiniteElementSpace*> spaces(c.nb_blocks);
      for (int b = 0; b < c.nb_blocks; ++b) spaces[b] = sq.fes();
      const auto reference = [&]() { return c.reference(data, theta); };
      const auto generic = [&]() { return c.generic(data, theta); };
      check_same_assembly<mfem::ParBlockNonlinearForm>(spaces, reference, generic, c.bdr);
      check_same_assembly<SlothParBlockNonlinearForm<VARS2D>>(spaces, reference, generic, c.bdr);
    }
  }
}

/// @brief All the cases with the auxiliary variables phi, a and T, on the space of order 'order'
void check_aux_cases(const int order) {
  const AuxSquare sq(order);
  auto phi = sq.aux_variable("phi", Glossary::PhaseField, phi_now);
  auto a = sq.aux_variable("a", Glossary::Default, a_now);
  auto T = sq.aux_variable("T", Glossary::Temperature, T_now);
  AuxData data;
  data.auxvars = {&phi, &a, &T};
  data.aux_old = {sq.project(phi_before), sq.project(a_before), sq.project(T_before)};
  data.params = Parameters(Parameter("velocity_gradient", std::string("a")),
                           Parameter("melting_factor", 2.), Parameter("melting_temperature", 1100.),
                           Parameter("melting_enthalpy", 5.));
  check_cases_with(sq, data, aux_cases(), order);
}

/// CALPHAD outputs of the phases LIQUID (primary) and FCC_A1 (secondary): driving forces "dgm"
/// (zero for x <= 1/2 for the liquid: no phase change there) and nuclei "nucleus"
double dgm_liquid_now(const mfem::Vector& p, double) {
  return p[0] > 0.5 ? 300. * (p[0] - 0.5) : 0.;
}
double dgm_fcc_now(const mfem::Vector& p, double) { return -100. + 50. * p[1]; }
double nucleus_liquid_now(const mfem::Vector& p, double) { return 0.01 * p[0] * p[1]; }
double nucleus_fcc_now(const mfem::Vector& p, double) { return 0.02 * (1. - p[0]); }
double dgm_liquid_before(const mfem::Vector& p) { return 0.5 * dgm_liquid_now(p, 0.); }
double dgm_fcc_before(const mfem::Vector& p) { return -90. + 40. * p[1]; }
double nucleus_before(const mfem::Vector&) { return 0.; }

/// @brief MeltingCalphad, whose reference integrator accepts only auxiliary variables named by
/// CALPHAD outputs, on the space of order 'order'
void check_calphad_cases(const int order) {
  const AuxSquare sq(order);
  // Order of the auxiliary variables different from the order of the declaration
  auto nucleus_fcc = sq.phase_variable("FCC_A1", "nucleus", nucleus_fcc_now);
  auto dgm_liquid = sq.phase_variable("LIQUID", "dgm", dgm_liquid_now);
  auto nucleus_liquid = sq.phase_variable("LIQUID", "nucleus", nucleus_liquid_now);
  auto dgm_fcc = sq.phase_variable("FCC_A1", "dgm", dgm_fcc_now);
  AuxData data;
  data.auxvars = {&nucleus_fcc, &dgm_liquid, &nucleus_liquid, &dgm_fcc};
  data.aux_old = {sq.project(nucleus_before), sq.project(dgm_liquid_before),
                  sq.project(nucleus_before), sq.project(dgm_fcc_before)};
  data.params = Parameters(Parameter("melting_factor", 2.),
                           Parameter("primary_phase", std::string("LIQUID")),
                           Parameter("secondary_phase", std::string("FCC_A1")));
  const auto melting = [](const Coefficient& mobility) {
    return Coefficients(mobility,
                        Coefficient(Glossary::InterpolationFunction, Scheme::Implicit, H()));
  };
  const auto calphad = [](std::vector<Coefficients> c, const std::string& name) {
    return AuxCase{name, static_cast<int>(c.size()),
                   aux_maker<MeltingCalphadNLFormIntegrator>(c),
                   aux_maker<physics::MeltingCalphadIntegrator>(c)};
  };
  const Coefficient mobility_phi(Glossary::Mobility, Scheme::Implicit, MobilityPhi());
  const Coefficient mobility_cross(Glossary::Mobility, Scheme::Implicit, MobilityCross());
  check_cases_with(sq, data,
                   {calphad({melting(Coefficient(Glossary::Mobility, 3.))},
                            "MeltingCalphad, M constant"),
                    calphad({melting(mobility_phi)}, "MeltingCalphad, M(u)"),
                    calphad({melting(mobility_cross), melting(mobility_cross)},
                            "MeltingCalphad, 2 blocks, M(u0, u1)")},
                   order);
}

/// Chemical potentials "mu", diffusion chemical potentials "dmu" and mobilities "inter_mob" of
/// the constituents NI and CR (upper case: the reference compares the names of the potentials
/// with the names of the mobilities in upper case)
double mu_ni_now(const mfem::Vector& p, double) {
  return -2000. + 500. * p[0] + 300. * p[1] * p[1];
}
double mu_cr_now(const mfem::Vector& p, double) { return -3000. + 800. * p[0] * p[1]; }
double dmu_ni_now(const mfem::Vector& p, double) { return 100. * std::sin(2. * p[0]) + 50. * p[1]; }
double dmu_cr_now(const mfem::Vector& p, double) { return 200. * p[0] - 80. * p[1]; }
double mob_ni_now(const mfem::Vector& p, double) { return 1.e-3 * (1. + p[0]); }
double mob_cr_now(const mfem::Vector& p, double) { return 2.e-3 * (1. + p[0] * p[1]); }
double zero_before(const mfem::Vector&) { return 0.; }

/// @brief MassDiffusionFlux for each combination of its parameters, on the space of order 'order'
void check_mass_flux_cases(const int order) {
  const AuxSquare sq(order);
  // Constituents declared in an order different from the order of their names
  auto mu_ni = sq.phase_variable("NI", "mu", mu_ni_now);
  auto mob_cr = sq.phase_variable("CR", "inter_mob", mob_cr_now);
  auto mu_cr = sq.phase_variable("CR", "mu", mu_cr_now);
  auto dmu_cr = sq.phase_variable("CR", "dmu", dmu_cr_now);
  auto mob_ni = sq.phase_variable("NI", "inter_mob", mob_ni_now);
  auto dmu_ni = sq.phase_variable("NI", "dmu", dmu_ni_now);
  auto T = sq.aux_variable("T", Glossary::Temperature, T_now);
  AuxData data;
  data.auxvars = {&mu_ni, &mob_cr, &mu_cr, &dmu_cr, &mob_ni, &dmu_ni, &T};
  for (int k = 0; k < 6; ++k) data.aux_old.push_back(sq.project(zero_before));
  data.aux_old.push_back(sq.project(T_before));
  const auto flux = [](const Coefficient& d, const std::string& name) {
    return AuxCase{name, 1, aux_maker<MassDiffusionFluxNLFormIntegrator>({Coefficients(d)}),
                   aux_maker<physics::MassDiffusionFluxIntegrator>({Coefficients(d)})};
  };
  struct Flags {
    bool scale_variables;
    bool scale_coefficients;
    bool diffusion_potentials;
    std::string name;
  };
  const std::vector<Flags> all_flags = {
      {false, false, false, "MassDiffusionFlux, mu"},
      {false, false, true, "MassDiffusionFlux, dmu"},
      {true, false, false, "MassDiffusionFlux, mu, variables scaled by T"},
      {false, true, false, "MassDiffusionFlux, mu, mobilities scaled by RT"},
      {true, true, true, "MassDiffusionFlux, dmu, variables and mobilities scaled"}};
  const Coefficient d_phi(Glossary::Diffusivity, Scheme::Implicit, MobilityPhi());
  for (const Flags& f : all_flags) {
    data.params =
        Parameters(Parameter("ScaleVariablesByTemperature", f.scale_variables),
                   Parameter("ScaleCoefficientsByTemperature", f.scale_coefficients),
                   Parameter("EnableDiffusionChemicalPotentials", f.diffusion_potentials));
    check_cases_with(sq, data,
                     {flux(Coefficient(Glossary::Diffusivity, 0.5), f.name + ", D constant"),
                      flux(d_phi, f.name + ", D(u)")},
                     order);
  }
}
}  // namespace

TEST_CASE("PointIntegrator: same assembly with auxiliary variables, Q1",
          "[Integrators][PointIntegrator]") {
  check_aux_cases(1);
}

TEST_CASE("PointIntegrator: same assembly with auxiliary variables, Q2",
          "[Integrators][PointIntegrator]") {
  check_aux_cases(2);
}

TEST_CASE("PointIntegrator: same assembly with CALPHAD auxiliary variables, Q1 and Q2",
          "[Integrators][PointIntegrator]") {
  check_calphad_cases(1);
  check_calphad_cases(2);
}

TEST_CASE("PointIntegrator: same assembly of the mass diffusion flux, Q1 and Q2",
          "[Integrators][PointIntegrator]") {
  check_mass_flux_cases(1);
  check_mass_flux_cases(2);
}

namespace {
/// Displacement components "ux" and "uy": eigenvalues of the strain of both signs and trace
/// changing sign on the square (spectral split)
double ux_now(const mfem::Vector& p, double) { return 0.2 * p[0] * p[0] - 0.1 * p[0] * p[1]; }
double uy_now(const mfem::Vector& p, double) {
  return -0.15 * p[1] * p[1] + 0.05 * p[0] * p[1] + 0.02 * p[0];
}

/// @brief ElasticEnergy (lumped projection) for each split and quantity, on the space of order
/// 'order'
void check_elastic_energy_cases(const int order) {
  const AuxSquare sq(order);
  auto ux = sq.aux_variable("ux", Glossary::Displacement_X, ux_now);
  auto uy = sq.aux_variable("uy", Glossary::Displacement_Y, uy_now);
  AuxData data;
  data.auxvars = {&ux, &uy};
  data.aux_old = {sq.project(zero_before), sq.project(zero_before)};
  const Coefficients constant(Coefficient(Glossary::LameFirstParameter, 2.),
                              Coefficient(Glossary::ShearModulus, 1.5));
  const Coefficients varying(
      Coefficient(Glossary::LameFirstParameter, Scheme::Implicit, MobilityPhi()),
      Coefficient(Glossary::ShearModulus, 1.5));
  const auto projection = [](const Coefficients& c, const std::string& name) {
    return AuxCase{name, 1, aux_maker<ElasticEnergyNLFormIntegrator>({c}),
                   aux_maker<physics::ElasticEnergyIntegrator>({c})};
  };
  struct Mode {
    std::string split;
    std::string quantity;
    std::string name;
  };
  const std::vector<Mode> modes = {
      {"none", "energy", "ElasticEnergy, energy"},
      {"spectral", "energy", "ElasticEnergy, spectral split"},
      {"none", "hydrostatic_stress", "ElasticEnergy, hydrostatic stress"}};
  for (const Mode& m : modes) {
    data.params =
        Parameters(Parameter("elastic_split", m.split), Parameter("quantity", m.quantity));
    check_cases_with(sq, data,
                     {projection(constant, m.name + ", lambda and mu constant"),
                      projection(varying, m.name + ", lambda(u), not derived")},
                     order);
  }
}
}  // namespace

TEST_CASE("PointIntegrator: same assembly of the elastic energy projection, Q1 and Q2",
          "[Integrators][PointIntegrator]") {
  check_elastic_energy_cases(1);
  check_elastic_energy_cases(2);
}

namespace {
//////////////////////////////////////////////////////////////////////////////
// Measure of the assembly times (hidden tests [benchmark], to run in Release)
//////////////////////////////////////////////////////////////////////////////
// Names of the measures: "<case> | Q<order> | <n>x<n> | <generic|reference> | <residual|Jacobian>"
// (read by tests/Unit/Integrators/benchmark_ratios.py). Coefficients evaluated by batch
// (generated from the JSON file).

const auto implicit_energy = [](auto f) {
  return Coefficient(Glossary::FreeEnergy, Scheme::Implicit, std::move(f));
};

/// @brief Two blocks with the variational energy VariationalTwoPhases and M(u_0, u_1)
std::vector<Coefficients> two_phases_variational() {
  const Coefficients c = variational_coefficients(
      implicit_energy(VariationalTwoPhases()),
      Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityCross()));
  return {c, c};
}

std::vector<Case> fick_benchmark_cases() {
  const auto fick = [](std::vector<Coefficients> c, const std::string& name) {
    const int nb = static_cast<int>(c.size());
    return Case{name, nb, maker<FickNLFormIntegrator>(c), maker<physics::FickIntegrator>(c)};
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

std::vector<Case> cahn_hilliard_benchmark_cases() {
  const auto ch = [](std::vector<Coefficients> c, const std::string& name) {
    const int nb = static_cast<int>(c.size());
    return Case{name, nb, maker<CahnHilliardNLFormIntegrator>(c),
                variants_maker<physics::CahnHilliardVariational, physics::CahnHilliard>(c)};
  };
  const std::vector<Coefficients> two = two_phases_variational();
  return {
      ch({phase_field_coefficients(Coefficient(Glossary::Mobility, 1.)),
          phase_field_coefficients(
              Coefficient(Glossary::Mobility, Scheme::Implicit, MobilityPhi()))},
         "CahnHilliard, M(phi)"),
      ch({variational_coefficients(implicit_energy(VariationalDoubleWell())),
          variational_coefficients(implicit_energy(VariationalDoubleWell()))},
         "CahnHilliard variational, isotropic"),
      ch({variational_coefficients(implicit_energy(VariationalTwoPhases())),
          variational_coefficients(implicit_energy(VariationalTwoPhases())), two[0], two[1]},
         "CahnHilliard variational, 2 concentrations"),
  };
}

std::vector<Case> allen_cahn_benchmark_cases() {
  const auto ac = [](std::vector<Coefficients> c, const std::string& name) {
    const int nb = static_cast<int>(c.size());
    return Case{name, nb, maker<AllenCahnNLFormIntegrator>(c),
                variants_maker<physics::AllenCahnVariational, physics::AllenCahn>(c)};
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
      ac({variational_coefficients(implicit_energy(VariationalDoubleWell()))},
         "AllenCahn variational, isotropic"),
      ac(two_phases_variational(), "AllenCahn variational, 2 phases"),
  };
}

/**
 * @brief Assembly times of the reference and generic integrators of the cases with
 * SlothParBlockNonlinearForm (coefficients prepared on the local mesh): residual (Mult) and
 * Jacobian (GetGradient, which includes the parallel assembly of the matrix, same for both), on
 * Q1 and Q2 unit squares of 32^2, 64^2 and 128^2 elements. The generic integrator is measured
 * first.
 */
void measure_assembly_times(const std::vector<Case>& cases) {
  for (const int order : {1, 2}) {
    for (const int n : {32, 64, 128}) {
      const sloth_unit::UnitSquare sq(n, order);
      for (const Case& c : cases) {
        std::vector<mfem::ParGridFunction> u_old;
        for (int b = 0; b < c.nb_blocks; ++b) {
          u_old.push_back(sq.project(b % 2 ? u1_old : u0_old));
        }
        mfem::Array<mfem::ParFiniteElementSpace*> spaces(c.nb_blocks);
        for (int b = 0; b < c.nb_blocks; ++b) spaces[b] = sq.fes.get();
        int size = 0;
        for (int b = 0; b < c.nb_blocks; ++b) size += spaces[b]->GetTrueVSize();
        mfem::Vector x(size), y(size);
        x.Randomize(5);
        x *= 0.6;
        x += 0.2;

        for (const auto& [label, make] :
             {std::pair{"generic", c.generic}, std::pair{"reference", c.reference}}) {
          SlothParBlockNonlinearForm<VARS2D> form(spaces);
          form.AddDomainIntegrator(make(u_old, 1.));
          const std::string name = c.name + " | Q" + std::to_string(order) + " | " +
                                   std::to_string(n) + "x" + std::to_string(n) + " | " + label;
          BENCHMARK(name + " | residual") {
            form.Mult(x, y);
            return y(0);
          };
          BENCHMARK(name + " | Jacobian") { return &form.GetGradient(x); };
        }
      }
    }
  }
}
}  // namespace

// Hidden tests, to run in Release, e.g. (all, or one physics):
//   ./Unit_PointIntegrator "[benchmark]" --benchmark-samples 10 -r xml -o times.xml
//   ./Unit_PointIntegrator "[benchmark][AllenCahn]" --benchmark-samples 10 -r xml -o times.xml
//   python3 benchmark_ratios.py times.xml
TEST_CASE("PointIntegrator: assembly times, Fick", "[.][benchmark][Fick]") {
  measure_assembly_times(fick_benchmark_cases());
}

TEST_CASE("PointIntegrator: assembly times, Cahn-Hilliard", "[.][benchmark][CahnHilliard]") {
  measure_assembly_times(cahn_hilliard_benchmark_cases());
}

TEST_CASE("PointIntegrator: assembly times, Allen-Cahn", "[.][benchmark][AllenCahn]") {
  measure_assembly_times(allen_cahn_benchmark_cases());
}
