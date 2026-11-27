# AMR variant of test2: same Voro++ Kim polycrystal, Kelly AMR on the Allen-Cahn problem only.
execute_process(COMMAND python3 ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

set(CURRENT_EXE FissionGas2Dtest2amr)
add_executable(${CURRENT_EXE} main.cpp)
target_link_libraries(${CURRENT_EXE} Sloth)
set_compile_options(${CURRENT_EXE})
add_dependencies(tests ${CURRENT_EXE})

# Short AMR smoke run in a clean output directory. AMR is attached only to the
# OrderParameters/Allen-Cahn problem in main.cpp; MuVac and MuGas are not AMR-driven.
add_test(
    NAME FissionGas2Dtest2amr
    COMMAND bash -c "rm -rf Saves && mpirun -np 6 $<TARGET_FILE:${CURRENT_EXE}> -amr -elm_amr 1 -erm_amr 1e-3 -t 10 -dtmin 5 -dtmax 5"
)
set_tests_properties(FissionGas2Dtest2amr PROPERTIES LABELS "2D FISSIONGAS")

# Order parameters: bubble integral and average. AMR makes the mesh non-bit-reproducible,
# so compare at a looser tolerance than the fixed-mesh references.
create_col_comparison("Compare${CURRENT_EXE}" "op_time_specialized.csv"
    "Saves/KimVoroAMR/OrderParameters_time_specialized.csv" "3;4" relativeEpsilon 1e-4 FALSE
    "${CURRENT_EXE}" "2D FISSIONGAS")

# Gas chemical potential and inventory: iterative solves are not bit-reproducible under AMR.
create_col_comparison("Compare${CURRENT_EXE}Gas" "mug_time_specialized.csv"
    "Saves/KimVoroAMR/MuGas_time_specialized.csv" "3;5" relativeEpsilon 1e-2 FALSE
    "${CURRENT_EXE}" "2D FISSIONGAS")
