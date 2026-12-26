execute_process(COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r  -f  ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
# Uniform mesh: 200 x 200 elements (main.cpp shared with test1_amr)
create_test("Sintering2Dtest1" "Sintering2Dtest1" FALSE "2D EXE CHAC" 2)

create_col_comparison("CompareSintering1" "time_specialized.csv" "Saves/CahnHilliard_AllenCahn/Cahn_Hilliard_time_specialized.csv" -1 relativeEpsilon 5e-4 FALSE "Sintering2Dtest1" "2D CHAC")
configure_file(${CMAKE_SOURCE_DIR}/tests/tools/compare_runs.py ${CMAKE_CURRENT_BINARY_DIR}/compare_runs.py COPYONLY)

# Long run in the conditions of Biner (Fig. 4.12: dt = 1e-4, 20000 steps, t = 2),
# 4 MPI processes, own working directory Long: not registered by default.
# Option SINTERING_LONG_TESTS=ON, then ctest -L LONG. VTK output every 100 steps (steps 100, 5000, 12500, 20000 of Biner) for the visual
# comparison with the figures of Biner.
option(SINTERING_LONG_TESTS "Register the long sintering runs (Biner conditions, t = 2) with CTest" OFF)
if(SINTERING_LONG_TESTS)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Long)
  add_test(NAME Sintering2Dtest1Long
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 $<TARGET_FILE:Sintering2Dtest1>
                   -t 2 -dt 1e-4 -f 100 -sf 20
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Long)
  set_tests_properties(Sintering2Dtest1Long PROPERTIES LABELS "2D EXE CHAC LONG" TIMEOUT 86400 PROCESSORS 4)
endif()
