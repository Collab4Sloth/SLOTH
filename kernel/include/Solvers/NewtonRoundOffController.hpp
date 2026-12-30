/**
 * @file NewtonRoundOffController.hpp
 * @brief Stopping criterion of the Newton solver at the round-off floor of u = u_old + dt k.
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
#include <cmath>
#include <iomanip>
#include <limits>
#include <vector>

#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Controller of mfem::NewtonSolver (mfem::IterativeSolverController) for time-dependent
 *        operators whose Newton unknown is k = du/dt, with u = u_old + dt k.
 *
 * @details u = u_old + dt k is rounded at eps |u|: the residual cannot decrease below the error
 * induced by this rounding, which may be larger than the absolute tolerance of the solver (for
 * instance, rows of a conservative time derivative (rho(u) - rho(u_old)) / dt). The iterations
 * then stagnate up to iter_max.
 *
 * At iteration l >= 1, convergence is declared if ||r_l|| <= residual_ratio * ||r_0|| (guard) and
 * one of the following holds:
 *   - stagnation: ||r_l|| >= stagnation * ||r_{l-1}|| (a Newton iteration converging
 *     quadratically below the guard reduces the residual by far more);
 *   - increment: for each block b, dt ||k_l - k_{l-1}||_b <= factor * eps * ||u_old + dt k_l||_b,
 *     i.e. the last Newton correction of u is at the level of the rounding of u.
 * The increment test alone is not sufficient in general: the rounding of a block (e.g. order
 * parameters) induces corrections of another block (e.g. chemical potentials) much larger than
 * the rounding of the latter.
 *
 * This controller can only add an early stop: the tolerances of the solver are unchanged. Without
 * step data (SetStep not called, e.g. steady operator), it does nothing.
 *
 * Norms are global (communicator of the solver).
 */
class NewtonRoundOffController : public mfem::IterativeSolverController {
 public:
  NewtonRoundOffController(const mfem::Array<int>& block_offsets, const double factor,
                           const double residual_ratio, const double stagnation,
                           const bool print = false)
      : factor_(factor), residual_ratio_(residual_ratio), stagnation_(stagnation), print_(print) {
    block_offsets.Copy(this->block_offsets_);
  }

  /// Data of the implicit solve: time-step of the stage and u_old (u = u_old + dt k)
  void SetStep(const double dt, const mfem::Vector& u_old) {
    this->dt_ = dt;
    copy_on_host(u_old, this->u_old_);
  }

  /// True if the last solve was stopped by this controller
  bool StoppedOnRoundOff() const { return this->stopped_; }

  void Reset() override {
    mfem::IterativeSolverController::Reset();
    this->stopped_ = false;
  }

  bool RequiresUpdatedSolution() const override { return true; }

  void MonitorSolution(int it, mfem::real_t norm, const mfem::Vector& x, bool final) override {
    if (final || this->dt_ <= 0. || this->u_old_.Size() != x.Size() ||
        this->block_offsets_.Last() != x.Size()) {
      return;
    }
    if (it == 0) {
      this->r0_ = norm;
      this->r_prev_ = norm;
      copy_on_host(x, this->x_prev_);
      return;
    }
    // norm is a global value: the branches below are identical on all ranks (collective
    // reduction in round_off_reached)
    if (norm <= this->residual_ratio_ * this->r0_) {
      const bool increment = this->round_off_reached(x);
      const bool stagnated = norm >= this->stagnation_ * this->r_prev_;
      if (increment || stagnated) {
        converged = true;
        this->stopped_ = true;
      }
    }
    this->r_prev_ = norm;
    copy_on_host(x, this->x_prev_);
  }

 private:
  mfem::Array<int> block_offsets_;
  double factor_;
  double residual_ratio_;
  double stagnation_;
  bool print_;
  double dt_{-1.};
  mfem::Vector u_old_;
  mfem::Vector x_prev_;
  double r0_{0.};
  double r_prev_{0.};
  bool stopped_{false};

  /// Copy on the host, where the vectors of the controller are used (see round_off_reached).
  /// HostRead is needed: the blocks of u_old have been read on the device through other vectors
  /// (MakeRef), which u_old does not know.
  static void copy_on_host(const mfem::Vector& from, mfem::Vector& to) {
    to.SetSize(from.Size());
    std::copy_n(from.HostRead(), from.Size(), to.HostWrite());
  }

  /// Per block: dt ||x - x_prev|| <= factor * eps * ||u_old + dt x|| (global norms)
  bool round_off_reached(const mfem::Vector& x) const {
    const int nb = this->block_offsets_.Size() - 1;
    // local sums: [||x - x_prev||^2, ||u_old + dt x||^2] per block
    std::vector<double> loc(2 * static_cast<size_t>(nb), 0.);
    const double* xd = x.HostRead();
    const double* xp = this->x_prev_.HostRead();
    const double* uo = this->u_old_.HostRead();
    for (int b = 0; b < nb; ++b) {
      double dd = 0.;
      double uu = 0.;
      for (int i = this->block_offsets_[b]; i < this->block_offsets_[b + 1]; ++i) {
        const double d = xd[i] - xp[i];
        const double ue = uo[i] + this->dt_ * xd[i];
        dd += d * d;
        uu += ue * ue;
      }
      loc[2 * static_cast<size_t>(b)] = dd;
      loc[2 * static_cast<size_t>(b) + 1] = uu;
    }
    std::vector<double> glb(loc);
    const MPI_Comm comm =
        this->iter_solver != nullptr ? this->iter_solver->GetComm() : MPI_COMM_NULL;
    if (comm != MPI_COMM_NULL) {
      MPI_Allreduce(loc.data(), glb.data(), 2 * nb, MPI_DOUBLE, MPI_SUM, comm);
    }
    const double eps = std::numeric_limits<double>::epsilon();
    bool reached = true;
    int rank = 0;
    if (comm != MPI_COMM_NULL) {
      MPI_Comm_rank(comm, &rank);
    }
    if (this->print_ && rank == 0) {
      mfem::out << "   round-off control: dt |dk| / (eps |u|) per block =";
    }
    for (int b = 0; b < nb; ++b) {
      const double dk = std::sqrt(glb[2 * static_cast<size_t>(b)]);
      const double ue = std::sqrt(glb[2 * static_cast<size_t>(b) + 1]);
      if (this->print_ && rank == 0) {
        mfem::out << " " << std::setprecision(3) << this->dt_ * dk / (eps * ue) << " (|u| " << ue
                  << ")";
      }
      if (this->dt_ * dk > this->factor_ * eps * ue) {
        reached = false;
      }
    }
    if (this->print_ && rank == 0) {
      mfem::out << std::setprecision(6) << "\n";
    }
    return reached;
  }
};
