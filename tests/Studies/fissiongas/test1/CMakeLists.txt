execute_process(COMMAND python3 ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r  -f  ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

set(CURRENT_EXE FissionGas2Dtest1)
add_executable(${CURRENT_EXE} main.cpp)
target_link_libraries(${CURRENT_EXE} Sloth)
set_compile_options(${CURRENT_EXE})
add_dependencies(tests ${CURRENT_EXE})

# Short smoke run of the two-bubble geometry and coupled transport.
add_test(
    NAME FissionGas2Dtest1
    COMMAND bash -c "rm -rf Saves && mpirun -np 2 $<TARGET_FILE:${CURRENT_EXE}> -t 100 -dtmin 10 -dtmax 10"
)
set_tests_properties(FissionGas2Dtest1 PROPERTIES LABELS "2D FISSIONGAS")

# Order parameters: bubble integral and average.
create_col_comparison("CompareFissionGas2Dtest1" "op_time_specialized.csv"
    "Saves/Bubbles/OrderParameters_time_specialized.csv" "3;4" relativeEpsilon 1e-6 FALSE
    "FissionGas2Dtest1" "2D FISSIONGAS")

# Gas chemical potential: the transport equation, the production term confined to the matrix by the
# switching function (MassSource integrator), and the partitioning of the species between the
# phases (PhaseChangeSource integrator). The last column is the gas inventory of the domain.
create_col_comparison("CompareFissionGas2Dtest1Gas" "mug_time_specialized.csv"
    "Saves/Bubbles/MuGas_time_specialized.csv" "5" relativeEpsilon 1e-6 FALSE
    "FissionGas2Dtest1" "2D FISSIONGAS")
