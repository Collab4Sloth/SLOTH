execute_process(COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r  -f  ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
# Ostwald ripening (PFHub 2a), uniform mesh 200 x 200, BDF2 + adaptive time-step as the MOOSE
# references of ref/pfhub_references.json (main.cpp shared with test2_amr). Short run for the CI
# with a constant time-step (the adaptive time-step depends on the number of Newton iterations,
# which may differ between platforms);
# the long run compared with MOOSE is described in tests/tools/compare_runs.py.
create_test("Ostwald2Dtest2" "Ostwald2Dtest2" FALSE "2D EXE CHAC" 2 --no-adaptive_dt -t 0.1)
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ref/time_specialized.csv)
  create_col_comparison("CompareOstwald2Dtest2" "time_specialized.csv" "Saves/CahnHilliard/time_specialized.csv" -1 relativeEpsilon 5e-4 FALSE "Ostwald2Dtest2" "2D CHAC")
endif()
configure_file(${CMAKE_SOURCE_DIR}/tests/tools/compare_runs.py ${CMAKE_CURRENT_BINARY_DIR}/compare_runs.py COPYONLY)
# PFHub references: not stored in the repository, downloaded on demand with
#   python3 fetch_references.py -m ref/pfhub_references.json
configure_file(${CMAKE_SOURCE_DIR}/tests/tools/fetch_references.py ${CMAKE_CURRENT_BINARY_DIR}/fetch_references.py COPYONLY)
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/ref/pfhub_references.json ${CMAKE_CURRENT_BINARY_DIR}/ref/pfhub_references.json COPYONLY)

# Long runs as in PFHub 2a / MOOSE (Jokisaari et al. 2017: BDF2 + adaptive time-step) up to
# t = 10000, 4 MPI processes, each in its own working directory: not registered by default.
# Time-step growth limited to 5 % per step (as MOOSE IterationAdaptive) and maximum time-step
# 10, 20 and 40 (check of the convergence in time). Option OSTWALD_LONG_TESTS=ON, then ctest -L LONG.
# Comparison with the MOOSE references:
#   python3 fetch_references.py -m ref/pfhub_references.json
#   python3 compare_runs.py --run dtmax10=Long_dtmax10/Saves/CahnHilliard/time_specialized.csv,Long_dtmax10/MATimers.4.perf
#     --run dtmax20=... --run dtmax40=... --refs ref/pfhub_references.json --plot ostwald_long.png --logx
option(OSTWALD_LONG_TESTS "Register the long Ostwald ripening runs (PFHub 2a, t = 10000) with CTest" OFF)
if(OSTWALD_LONG_TESTS)
  foreach(dtmax 10 20 40)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Long_dtmax${dtmax})
    add_test(NAME Ostwald2Dtest2Long_dtmax${dtmax}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 $<TARGET_FILE:Ostwald2Dtest2>
                     -gf 1.05 -nl 4 -dtmax ${dtmax} -t 10000 -f 100000
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Long_dtmax${dtmax})
    set_tests_properties(Ostwald2Dtest2Long_dtmax${dtmax} PROPERTIES LABELS "2D EXE CHAC LONG" TIMEOUT 172800 PROCESSORS 4)
  endforeach()
endif()
