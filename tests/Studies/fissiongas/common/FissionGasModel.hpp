/**
 * @file FissionGasModel.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @author Tommaso Barani (tommaso.barani@cea.fr)
 * @brief Coefficients and solvers of the staggered fission-gas model shared by test2, test3 and
 *        test3sym
 * @version 0.1
 * @date 2026-12-09
 *
 * Copyright CEA (c) 2026
 *
 * Uses the classes generated for the case (FissionGasCoefficients.hpp, see
 * ../generate_coefficients.py, found in the build directory of the case): FgFreeEnergy,
 * FgFreeEnergySI, FgGradEnergy, FgSusceptibility, FgDensityVac, FgDensityGas, FgMatrixFraction
 * and SwitchingFunctionBubble. The values of the model (kappa, mobility, diffusivity, production
 * rates) are given by the case.
 */
#pragma once

#include "FissionGasCoefficients.hpp"  // generated in the build directory of the case
#include "FissionGasRun.hpp"
#include "Sloth/sloth.hpp"

/**
 * @brief Coefficients of one order parameter (the same for every grain and for the bubble):
 *        multi-well free energy (semi-implicit or fully implicit), gradient energy, kappa and the
 *        Allen-Cahn mobility.
 */
inline Coefficients order_parameter_coefficients(const bool semi_implicit, const double kappa,
                                                 const double mobility) {
  Coefficient energy = semi_implicit
                           ? Coefficient(Glossary::FreeEnergy, Scheme::SemiImplicit,
                                         FgFreeEnergySI())
                           : Coefficient(Glossary::FreeEnergy, Scheme::Implicit, FgFreeEnergy());
  return Coefficients(energy, Coefficient(Glossary::Capillary, kappa),
                      Coefficient(Glossary::Mobility, mobility),
                      Coefficient(Glossary::GradEnergy, Scheme::Implicit, FgGradEnergy()));
}

/**
 * @brief Coefficients of the chemical-potential problem of one species, solved with the
 *        integrators {"Fick", "PhaseChangeSource", "SourceTerm"} and the time derivative
 *        "MassTimeDerivative":
 *        - susceptibility chi (capacity of the time derivative) and diffusivity D chi;
 *        - density rho (explicit: exact conservation, see PhaseChangeSource);
 *        - production rate source h_m, restricted to the matrix (explicit: h_m does not depend
 *          on mu, so its Jacobian is zero and SourceTerm does not assemble it);
 *        - FreeEnergy = rho, so that the energy column of the outputs is the species inventory.
 *
 * @tparam Density Generated class of the density of the species (FgDensityVac or FgDensityGas).
 */
template <class Density>
Coefficients species_coefficients(const double diffusivity, const double source) {
  return Coefficients(
      Coefficient(Glossary::Susceptibility, Scheme::Implicit, FgSusceptibility()),
      Coefficient(Glossary::Diffusivity, Scheme::Implicit, FgSusceptibility(diffusivity)),
      Coefficient(Glossary::Density, Scheme::Explicit, Density()),
      Coefficient(Glossary::SourceTerm, Scheme::Explicit, FgMatrixFraction(source)),
      Coefficient(Glossary::FreeEnergy, Scheme::Implicit, Density()));
}

/**
 * @brief Output coefficients: matrix fraction h_m and bubble fraction h_b.
 */
inline std::vector<Coefficient> phase_fraction_outputs() {
  Coefficient h_m(Glossary::PhaseField, Scheme::Implicit, FgMatrixFraction());
  h_m.set_name("h_m");
  Coefficient h_b(Glossary::PhaseField, Scheme::Implicit, SwitchingFunctionBubble());
  h_b.set_name("h_b");
  return {h_m, h_b};
}

/**
 * @brief Solvers of every problem: Newton, GMRES preconditioned by ILU (Hypre).
 */
template <class OPE>
void set_solvers(OPE& oper, const FissionGasRunParameters& p) {
  const auto newton = Parameters(Parameter("description", "Newton solver "),
                                 Parameter("print_level", p.control_verbose ? 1 : -1),
                                 Parameter("iter_max", p.control_newton_iter),
                                 Parameter("rel_tol", p.control_newton_rtol),
                                 Parameter("abs_tol", 1.e-14));
  const auto linear = Parameters(Parameter("print_level", p.control_verbose ? 3 : -1),
                                 Parameter("iter_max", 10000));
  oper.overload_nl_solver(NLSolverType::NEWTON, newton);
  oper.overload_solver(HypreSolverType::HYPRE_GMRES, linear);
  oper.overload_preconditioner(HyprePreconditionerType::HYPRE_ILU);
}
