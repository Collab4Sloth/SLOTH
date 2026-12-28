/**
 * @file sloth_unit_main.cpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Common main for all SLOTH unit tests (Catch2 v3 + MPI)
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
 * What this main does:
 *  1. initialises MPI, Hypre and the device through Sloth::Init, as the other
 *     SLOTH tests do: the device is given by the environment variable
 *     SLOTH_DEVICE ("cpu" by default, "debug", "cuda");
 *  2. if MFEM is built with MFEM_USE_EXCEPTIONS, makes mfem_error throw
 *     mfem::ErrorException instead of stopping the program, so that error
 *     paths can be tested (see SLOTH_CHECK_MFEM_ERROR in sloth_unit.hpp);
 *  3. initialises the MATools timers used by the kernel (Catch_Time_Section),
 *     with no timetable printed and no profiling file written;
 *  4. runs Catch2 on every rank, with the usual Catch2 command-line options,
 *     and the same test order on every rank (same random seed);
 *  5. returns the same non-zero code on every rank if any rank failed, so that
 *     mpirun and ctest see a failure even when only rank 1 fails.
 */
#include <catch2/catch_session.hpp>

#include "MAToolsProfiling/MATimersAPI.hxx"
#include "Utils/SlothInit.hpp"
#include "mfem.hpp"

int main(int argc, char* argv[]) {
  // 1. MPI + Hypre + device (SLOTH_DEVICE)
  Sloth::Init(argc, argv);

  // 2. SLOTH/MFEM errors: exception instead of MPI_Abort (when available)
#ifdef MFEM_USE_EXCEPTIONS
  mfem::set_error_action(mfem::MFEM_ERROR_THROW);
#endif

  // 3. Kernel timers: initialised by the first call to getInstance(), silent
  Profiling::getInstance().disable();

  // 4. Catch2 session (same behaviour as Catch2::Catch2WithMain)
  Catch::Session session;
  const int cli_status = session.applyCommandLine(argc, argv);
  if (cli_status != 0) {
    return cli_status;  // invalid command line
  }
  // Same test order on every rank. Catch2 runs the tests in a random order,
  // with a random seed drawn independently on each process: with collective
  // MPI operations in the tests (ParMesh, ComputeL2Error...), the ranks would
  // run different tests at the same time and wait for each other forever.
  // The seed of rank 0 (random, or given by --rng-seed) is sent to all ranks.
  auto seed = static_cast<unsigned int>(session.configData().rngSeed);
  MPI_Bcast(&seed, 1, MPI_UNSIGNED, 0, MPI_COMM_WORLD);
  session.configData().rngSeed = seed;
  // Number of failed test cases on this rank (0 if all passed)
  const int local_failures = session.run();

  // 5. Global result: the worst result over all ranks
  int global_failures = 0;
  MPI_Allreduce(&local_failures, &global_failures, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);

  if (mfem::Mpi::Root() && global_failures != 0 && local_failures == 0) {
    std::cerr << "[SLOTH unit tests] failure(s) on other MPI rank(s)" << std::endl;
  }
  return global_failures;
}
