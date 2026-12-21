execute_process(COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r  -f  ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
# Spinodal decomposition (PFHub 1b), uniform mesh 100 x 100 (main.cpp shared with test2_amr)
# Three time schemes: implicit Euler and BDF2 with adaptive time-step, explicit Euler.
# CI: runs truncated at t = 1 with a constant time-step (the adaptive time-step depends on the
# number of Newton iterations, which may differ between platforms). The adaptive time-step is
# used in the long runs. Long runs up to t = 10000 (comparison with the PFHub references
# of ref/pfhub_references.json): option SPINODAL_LONG_TESTS=ON, then ctest -L LONG.

# Implicit Euler (constant time-step in CI)
create_test("CahnHilliard2Dtest2" "CahnHilliard2Dtest2" FALSE "2D EXE CH" 1 -s EulerImplicit -dt 0.1 -t 1)
create_col_comparison("CompareCahnHilliard2Dtest2" "time_specialized.csv" "Saves/CahnHilliard/time_specialized.csv" -1 relativeEpsilon 1e-8 FALSE "CahnHilliard2Dtest2" "2D CH")

# Other time schemes, same executable: <name> <reference file in ref/> <options>
function(spinodal_run name reference)
  add_test(NAME CahnHilliard2Dtest2${name}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 $<TARGET_FILE:CahnHilliard2Dtest2>
                   ${ARGN} -o Saves_${name})
  set_tests_properties(CahnHilliard2Dtest2${name} PROPERTIES LABELS "2D EXE CH")
  # Comparison only once the reference has been generated
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ref/${reference})
    create_col_comparison("CompareCahnHilliard2Dtest2${name}" "${reference}" "Saves_${name}/CahnHilliard/time_specialized.csv" -1 relativeEpsilon 1e-8 FALSE "CahnHilliard2Dtest2${name}" "2D CH")
  endif()
endfunction()
# BDF2 (constant time-step in CI; adaptive in the long runs, as the MOOSE references)
spinodal_run(BDF2 time_specialized_bdf2.csv -s BDF2 -dt 0.1 -t 1)
# Explicit Euler (constant time-step, below the stability limit ~ h^4 / (M kappa))
spinodal_run(Explicit time_specialized_explicit.csv -s EulerExplicit -dt 0.01 -t 1 -sf 10)

# Long runs (t = 10000, 4 MPI processes each, several hours): not registered by default.
# Each run has its own working directory, so that MATimers.4.perf is not overwritten. Then:
#   python3 compare_runs.py --run Implicit=Long_Implicit/Saves/CahnHilliard/time_specialized.csv,Long_Implicit/MATimers.4.perf
#     --run BDF2=... --run Explicit=... --refs ref/pfhub_references.json --plot spinodal_long.png --logx
option(SPINODAL_LONG_TESTS "Register the long spinodal decomposition runs (t = 10000) with CTest" OFF)
if(SPINODAL_LONG_TESTS)
  function(spinodal_long_run name)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Long_${name})
    add_test(NAME CahnHilliard2Dtest2Long${name}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 $<TARGET_FILE:CahnHilliard2Dtest2>
                     ${ARGN} -t 10000 -f 100000
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Long_${name})
    set_tests_properties(CahnHilliard2Dtest2Long${name} PROPERTIES LABELS "2D EXE CH LONG" TIMEOUT 86400 PROCESSORS 4)
  endfunction()
  spinodal_long_run(Implicit -s EulerImplicit --adaptive_dt -dt 0.1)
  spinodal_long_run(BDF2 -s BDF2 --adaptive_dt -dt 0.1)
  spinodal_long_run(Explicit -s EulerExplicit -dt 0.01 -sf 1000)
endif()

configure_file(${CMAKE_SOURCE_DIR}/tests/tools/compare_runs.py ${CMAKE_CURRENT_BINARY_DIR}/compare_runs.py COPYONLY)
# PFHub references: not stored in the repository, downloaded on demand with
#   python3 fetch_references.py -m ref/pfhub_references.json
configure_file(${CMAKE_SOURCE_DIR}/tests/tools/fetch_references.py ${CMAKE_CURRENT_BINARY_DIR}/fetch_references.py COPYONLY)
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/ref/pfhub_references.json ${CMAKE_CURRENT_BINARY_DIR}/ref/pfhub_references.json COPYONLY)
