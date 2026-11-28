/**
 * @file main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Spreading of a liquid lens between two stratified phases: three-component Cahn-Hilliard
 * model of Boyer and Minjeaud (partial spreading), with AMR
 * @version 0.1
 * @date 2026-11-28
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
 * F. Boyer, S. Minjeaud, Numerical schemes for a three component Cahn-Hilliard model, M2AN 45
 * (2011) 697-738, section 5.2.1 (partial spreading, Table 2):
 *   eps = 1e-2, M0 = 1e-4, sigma_12 = 1, sigma_13 = 0.8, sigma_23 = 1.4,
 *   Sigma_i = sigma_ij + sigma_ik - sigma_jk: Sigma_1 = 0.4, Sigma_2 = 1.6, Sigma_3 = 1.2,
 *   Lambda = 0.
 *
 * Model (formulation with three order parameters, Problem 2.2 of the paper), i = 1, 2, 3:
 *   dc_i/dt = div( M0 / Sigma_i grad mu_i ),
 *   mu_i    = D_i(c) - 3/4 eps Sigma_i lap(c_i),
 *   D_i     = 4 Sigma_T / eps sum_{j != i} (dF/dc_i - dF/dc_j) / Sigma_j,
 *   3 / Sigma_T = 1 / Sigma_1 + 1 / Sigma_2 + 1 / Sigma_3,
 *   F(c) = sum_i Sigma_i / 2 c_i^2 (1 - c_i)^2 + 3 Lambda c_1^2 c_2^2 c_3^2.
 * D_i is the derivative of f(c) = 12 / eps F(pi(c)), pi being the oblique projection on the plane
 * c_1 + c_2 + c_3 = 1 along w = (1 / Sigma_1, 1 / Sigma_2, 1 / Sigma_3) (see coefficients.json):
 * the model is the variational Cahn-Hilliard integrator with three concentrations, free energy
 *   f(c, grad c) = 12 / eps F(pi(c)) + 3/8 eps sum_i Sigma_i |grad c_i|^2,
 * mobility M0 / Sigma_i for mu_i. Since w . grad f = 0 for all c, s = c_1 + c_2 + c_3 satisfies a
 * linear Cahn-Hilliard equation without bulk term: s = 1 is preserved, up to the solver
 * tolerances.
 *
 * Time scheme: theta-scheme with theta = 0.6 on the gradient term (scheme SImpl.(0.6) of the
 * paper, first step with implicit Euler by default) and average vector field of the bulk energy
 * (AverageCoefficient, Gauss rule exact for the derivative of degree 5 of f).
 *
 * Domain [-0.3, 0.3] x [-0.15, 0.15] of the paper shifted to [0, 0.6] x [0, 0.3]. Initial data
 * (paper, (x, y) centred):
 *   c_1 = (1 + tanh(2 / eps min(|x| - 0.1, y))) / 2,
 *   c_2 = (1 - tanh(2 / eps max(-|x| + 0.1, y))) / 2,
 *   c_3 = 1 - c_1 - c_2.
 * Saved: integral of each c_i (conservation of the volume of each phase), energy of the system
 * (non-increasing). Non-regression test: 10 time steps. The equilibrium shape of the lens (Young
 * relations) is reached much later than t = 5: see lens_postprocessing.py (dihedral angles and
 * shape of the lens compared with the equilibrium).
 */
#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "./TernaryCoefficients.hpp"
#include "Sloth/sloth.hpp"
#include "Sloth/tests.hpp"

///---------------
/// Main program
///---------------
int main(int argc, char* argv[]) {
  setVerbosity(Verbosity::Verbose);
  mfem::Mpi::Init(argc, argv);
  mfem::Hypre::Init();
  Profiling::getInstance().enable();
  using namespace Sloth2D;

  // ##############################
  //     Physical parameters
  // ##############################
  const double eps = 1.e-2;
  const double M0 = 1.e-4;
  const double Sigma1 = 0.4;
  const double Sigma2 = 1.6;
  const double Sigma3 = 1.2;
  const double theta = 0.6;  // theta-scheme on the gradient term (SImpl.(0.6))

  // ##############################
  //     Spatial discretization
  // ##############################
  const double lx = 0.6;
  const double ly = 0.6;
  const int nx = 20;  // coarse mesh, refined by the AMR around the interfaces
  const int ny = 20;
  const int order_fe = 1;
  const int refinement_level = 0;
  SPA spatial("InlineSquareWithQuadrangles", order_fe, refinement_level,
              std::make_tuple(nx, ny, lx, ly), true);

  // ##############################
  //     Boundary conditions
  // ##############################
  auto boundaries = {Boundary("lower", 0, "Neumann"), Boundary("right", 1, "Neumann"),
                     Boundary("upper", 2, "Neumann"), Boundary("left", 3, "Neumann")};
  auto bcs_c1 = BCS(&spatial, boundaries);
  auto bcs_c2 = BCS(&spatial, boundaries);
  auto bcs_c3 = BCS(&spatial, boundaries);
  auto bcs_mu1 = BCS(&spatial, boundaries);
  auto bcs_mu2 = BCS(&spatial, boundaries);
  auto bcs_mu3 = BCS(&spatial, boundaries);

  // ##############################
  //     Initial conditions
  // ##############################
  const double xc = 0.5 * lx;
  const double yc = 0.5 * ly;
  auto c1_0 = [=](const mfem::Vector& x) {
    const double xx = (x[0] - xc);
    const double yy = (x[1] - yc);
    const double rr = std::sqrt(xx * xx + yy * yy);
    return 0.5 * (1. + std::tanh(2. / eps * std::min(rr - 0.1, yy)));
  };
  auto c2_0 = [=](const mfem::Vector& x) {
    const double xx = (x[0] - xc);
    const double yy = (x[1] - yc);
    const double rr = std::sqrt(xx * xx + yy * yy);
    return 0.5 * (1. - std::tanh(2. / eps * std::max(-rr + 0.1, yy)));
  };
  auto ic_c1 = AnalyticalFunctions<DIM>(std::function<double(const mfem::Vector&, double)>(
      [=](const mfem::Vector& x, double) { return c1_0(x); }));
  auto ic_c2 = AnalyticalFunctions<DIM>(std::function<double(const mfem::Vector&, double)>(
      [=](const mfem::Vector& x, double) { return c2_0(x); }));
  // c_3 = 1 - c_1 - c_2: the nodal interpolation satisfies c_1 + c_2 + c_3 = 1 exactly
  auto ic_c3 = AnalyticalFunctions<DIM>(std::function<double(const mfem::Vector&, double)>(
      [=](const mfem::Vector& x, double) { return 1. - c1_0(x) - c2_0(x); }));

  // ##############################
  //     Variables
  // ##############################
  // Blocks: concentrations c_1, c_2, c_3, then chemical potentials mu_1, mu_2, mu_3
  auto v_c1 = VAR(&spatial, bcs_c1, "c1", Glossary::PhaseField, 2, ic_c1);
  auto v_c2 = VAR(&spatial, bcs_c2, "c2", Glossary::PhaseField, 2, ic_c2);
  auto v_c3 = VAR(&spatial, bcs_c3, "c3", Glossary::PhaseField, 2, ic_c3);
  auto v_mu1 = VAR(&spatial, bcs_mu1, "mu1", Glossary::ChemicalPotential, 2, 0.);
  auto v_mu2 = VAR(&spatial, bcs_mu2, "mu2", Glossary::ChemicalPotential, 2, 0.);
  auto v_mu3 = VAR(&spatial, bcs_mu3, "mu3", Glossary::ChemicalPotential, 2, 0.);
  auto vars = VARS(v_c1, v_c2, v_c3, v_mu1, v_mu2, v_mu3);

  // ##############################
  //     Coefficients
  // ##############################
  // Free energy: gradient terms (variational, isotropic: kappa_i = 3/4 eps Sigma_i) + average
  // vector field of the bulk energy 12 / eps F(pi(c)) over [c^n, c^{n+1}] (derivative of degree
  // 5: Gauss rule of order 5)
  TernaryGradientEnergy gradient_energy;
  TernaryBulkEnergy bulk_energy;
  AverageCoefficient bulk_avf(&bulk_energy, QuadRule::gauss(5), Average::Gradient);
  Coefficient free_energy(
      Glossary::FreeEnergy, Scheme::SemiImplicit,
      SumCoefficient({{&gradient_energy, Scheme::Implicit}, {&bulk_avf, Scheme::Implicit}}));
  // Mobility of mu_i: M0 / Sigma_i (same M0 for the three phases: c_1 + c_2 + c_3 preserved)
  Coefficient mobility1(Glossary::Mobility, M0 / Sigma1);
  Coefficient mobility2(Glossary::Mobility, M0 / Sigma2);
  Coefficient mobility3(Glossary::Mobility, M0 / Sigma3);
  Coefficients coefs1(free_energy, mobility1);
  Coefficients coefs2(free_energy, mobility2);
  Coefficients coefs3(free_energy, mobility3);

  // ##############################
  //     Post-processing
  // ##############################
  std::map<std::string, std::tuple<double, double>> map_threshold_integral = {
      {"c1", {-10., 10.}}, {"c2", {-10., 10.}}, {"c3", {-10., 10.}}};
  auto p_pst = Parameters(Parameter("main_folder_path", std::string("Saves")),
                          Parameter("calculation_path", std::string("TernaryCahnHilliard")),
                          Parameter("frequency", 5), Parameter("level_of_detail", 1),
                          Parameter("integral_to_compute", map_threshold_integral),
                          Parameter("enable_save_specialized_at_iter", true));
  auto pst = PST(&spatial, p_pst);

  // ##############################
  //     Operator and problem
  // ##############################
  std::vector<SPA*> spatials(6, &spatial);
  TransientOPE oper(spatials, {"CahnHilliard"}, Parameters(Parameter("CahnHilliard.theta", theta)),
                    TimeScheme::EulerImplicit, "SplitTimeDerivative");
  oper.overload_nl_solver(
      NLSolverType::NEWTON,
      Parameters(Parameter("description", "Newton solver "), Parameter("print_level", 1),
                 Parameter("rel_tol", 1.e-8), Parameter("abs_tol", 1.e-10)));
  oper.overload_solver(HypreSolverType::HYPRE_GMRES,
                       Parameters(Parameter("tol", 1.e-12), Parameter("kDim", 100)));
  oper.overload_preconditioner(HyprePreconditionerType::HYPRE_ILU,
                               Parameters(Parameter("type", 1)));

  TransientPB problem(oper, vars, {coefs1, coefs2, coefs3, coefs1, coefs2, coefs3}, pst);

  // ##############################
  //     AMR (pilot variables: the three concentrations)
  // ##############################
  mfem::ConstantCoefficient amr_coef{1.0};
  mfem::DiffusionIntegrator amr_integ{amr_coef};
  SlothErrorEstimators estimator(ErrorEstimatorType::KELLY, &amr_integ);
  MultiVariableMaxAMR<VARS> amr(*spatial.get_mesh(), spatial.is_nc_simplices(),
                                std::vector<std::string>{"c1", "c2", "c3"});
  auto amr_params = Parameters(Parameter("max_elem_error", 1.e-5), Parameter("amr_max_level", 3),
                               Parameter("nc_limit", 0), Parameter("max_preref_cycles", 3));
  amr.SetCriteria(&estimator, amr_params);
  problem.set_amr(&amr);

  auto cc = Coupling("Ternary Cahn-Hilliard coupling", problem);

  // ##############################
  //     Time integration
  // ##############################
  const double dt = 1.e-2;
  // Non-regression test: 10 time steps. Study of the equilibrium (Young relations, shape of the
  // lens, see lens_postprocessing.py): much longer times (not reached at t = 5)
  const double t_final = 0.1;
  auto time_params = Parameters(Parameter("initial_time", 0.), Parameter("final_time", t_final),
                                Parameter("time_step", dt));
  auto time = TimeDiscretization(time_params, cc);
  time.solve();

  Profiling::getInstance().print();
  MPI_Finalize();
  return 0;
}
