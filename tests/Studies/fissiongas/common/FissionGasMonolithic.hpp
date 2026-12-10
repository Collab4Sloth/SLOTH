/**
 * @file FissionGasMonolithic.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Coefficients and solvers of the monolithic grand-potential scheme of the fission-gas
 *        cases (order parameters and chemical potentials in one Newton)
 * @version 0.1
 * @date 2026-12-10
 *
 * Copyright CEA (c) 2026
 *
 * Uses the classes generated with --monolithic (FissionGasCoefficients.hpp, see
 * ../generate_coefficients.py): FgGrandPotential, FgGradEnergy, FgSusceptibilityMono,
 * FgDensityVacMono, FgDensityGasMono, FgMatrixFractionMono and SwitchingFunctionBubbleMono.
 * Their variables are all the unknowns of the monolithic problem, in the order of its blocks:
 * eta1 .. eta(N+1) (the bubble last), mu_v, mu_g.
 *
 * Operator: {"AllenCahn", "SourceTerm"} + "GrandPotentialTimeDerivative" (parameter
 * species_number = 2), implicit Euler.
 * - AllenCahn on every block: L (kappa grad eta . grad psi + d omega/d eta psi) for the order
 *   parameters; M_s grad mu_s . grad psi for mu_v and mu_g (Capillary 1, FreeEnergy 0,
 *   Mobility M_s = D chi);
 * - SourceTerm: production s_s^0 h_m (explicit) for mu_v and mu_g, zero for the order parameters;
 * - GrandPotentialTimeDerivative: d eta/dt for the order parameters,
 *   (rho_s(u) - rho_s(u_old)) / dt for mu_v and mu_g, rho_s = -d omega/d mu_s (omega:
 *   "GrandPotential" of block 0), exact discrete conservation of the species up to the source.
 */
#pragma once

#include <vector>

#include "FissionGasCoefficients.hpp"  // generated in the build directory of the case
#include "FissionGasRun.hpp"
#include "Sloth/sloth.hpp"

/**
 * @brief Coefficients of one order parameter in the monolithic scheme: fully implicit grand
 *        potential, gradient energy, kappa, the Allen-Cahn mobility and no source.
 *
 * @param with_grand_potential true for block 0 only: it also carries omega as the named
 *        coefficient "GrandPotential" read by GrandPotentialTimeDerivative.
 */
inline Coefficients monolithic_order_parameter_coefficients(const double kappa,
                                                            const double mobility,
                                                            const bool with_grand_potential) {
  Coefficients c(Coefficient(Glossary::FreeEnergy, Scheme::Implicit, FgGrandPotential()),
                 Coefficient(Glossary::Capillary, kappa), Coefficient(Glossary::Mobility, mobility),
                 Coefficient(Glossary::GradEnergy, Scheme::Implicit, FgGradEnergy()),
                 Coefficient(Glossary::SourceTerm, 0.));
  if (with_grand_potential) {
    c.add(Coefficient(CustomQuantity("GrandPotential"), Scheme::Implicit, FgGrandPotential()));
  }
  return c;
}

/**
 * @brief Coefficients of one chemical potential in the monolithic scheme: mobility D chi and
 *        production rate source h_m (explicit).
 */
inline Coefficients monolithic_species_coefficients(const double diffusivity,
                                                    const double source) {
  return Coefficients(
      Coefficient(Glossary::FreeEnergy, 0.), Coefficient(Glossary::Capillary, 1.),
      Coefficient(Glossary::Mobility, Scheme::Implicit, FgSusceptibilityMono(diffusivity)),
      Coefficient(Glossary::SourceTerm, Scheme::Explicit, FgMatrixFractionMono(source)));
}

/**
 * @brief Phase fractions h_m and h_b written in the VTK outputs of the monolithic problem.
 */
inline std::vector<Coefficient> monolithic_phase_fraction_outputs() {
  Coefficient h_m(Glossary::PhaseField, Scheme::Implicit, FgMatrixFractionMono());
  h_m.set_name("h_m");
  Coefficient h_b(Glossary::PhaseField, Scheme::Implicit, SwitchingFunctionBubbleMono());
  h_b.set_name("h_b");
  return {h_m, h_b};
}

/**
 * @brief Inventories of the species, integrated at the integration points of the assembly
 *        (columns rho_v_integral and rho_g_integral of the time_specialized.csv file).
 */
inline std::vector<Coefficient> monolithic_inventories() {
  Coefficient rho_v(Glossary::Density, Scheme::Implicit, FgDensityVacMono());
  rho_v.set_name("rho_v");
  Coefficient rho_g(Glossary::Density, Scheme::Implicit, FgDensityGasMono());
  rho_g.set_name("rho_g");
  return {rho_v, rho_g};
}

/**
 * @brief Solvers of the monolithic problem: Newton stopped at the round-off floor of the species
 *        rows (round_off_control, see NewtonRoundOffController), GMRES preconditioned by
 *        BoomerAMG (indefinite system: convex in eta, concave in mu).
 */
template <class OPE>
void set_monolithic_solvers(OPE& oper, const FissionGasRunParameters& p) {
  const auto newton = Parameters(Parameter("description", "Newton solver "),
                                 Parameter("print_level", p.control_verbose ? 1 : -1),
                                 Parameter("iter_max", p.control_newton_iter),
                                 Parameter("rel_tol", p.control_newton_rtol),
                                 Parameter("abs_tol", 1.e-14),
                                 Parameter("round_off_control", true));
  const auto linear = Parameters(Parameter("print_level", p.control_verbose ? 3 : -1),
                                 Parameter("iter_max", 10000));
  oper.overload_nl_solver(NLSolverType::NEWTON, newton);
  oper.overload_solver(HypreSolverType::HYPRE_GMRES, linear);
  oper.overload_preconditioner(HyprePreconditionerType::HYPRE_BOOMER_AMG);
}
