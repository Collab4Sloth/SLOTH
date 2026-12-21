execute_process(COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r  -f  ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
# AMR: 50 x 50 elements + 2 levels of refinement, i.e. the finest mesh of test2 (same main.cpp)
create_test("Ostwald2Dtest2AMR" "Ostwald2Dtest2AMR" FALSE "2D EXE CHAC AMR" 2
            MAIN ../test2/main.cpp --amr -n 50 -al 2 --no-adaptive_dt -t 0.1)
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ref/time_specialized.csv)
  create_col_comparison("CompareOstwald2Dtest2AMR" "time_specialized.csv" "Saves/CahnHilliard/time_specialized.csv" -1 relativeEpsilon 5e-4 FALSE "Ostwald2Dtest2AMR" "2D CHAC AMR")
endif()

# Long run as in PFHub 2a / MOOSE (Jokisaari et al. 2017: BDF2 + adaptive time-step) up to
# t = 10000, 4 MPI processes, own working directory Long: not registered by default.
# Option OSTWALD_LONG_TESTS=ON, then ctest -L LONG. Comparison with the MOOSE references:
#   python3 fetch_references.py -m ref/pfhub_references.json
#   python3 compare_runs.py --run AMR=Long/Saves/CahnHilliard/time_specialized.csv,Long/MATimers.4.perf
#     --refs ref/pfhub_references.json --plot ostwald_long.png --logx
option(OSTWALD_LONG_TESTS "Register the long Ostwald ripening runs (PFHub 2a, t = 10000) with CTest" OFF)
if(OSTWALD_LONG_TESTS)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Long)
  add_test(NAME Ostwald2Dtest2AMRLong
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 $<TARGET_FILE:Ostwald2Dtest2AMR>
                   --amr -n 50 -al 2 -gf 1.05 -nl 4 -dtmax 10 -t 10000 -f 100000
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Long)
  set_tests_properties(Ostwald2Dtest2AMRLong PROPERTIES LABELS "2D EXE CHAC LONG" TIMEOUT 172800 PROCESSORS 4)
endif()
