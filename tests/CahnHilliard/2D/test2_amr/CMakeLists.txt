execute_process(COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r  -f  ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
# AMR: 25 x 25 elements + 2 levels of refinement, i.e. the finest mesh of test2 (same main.cpp)
create_test("CahnHilliard2Dtest2AMR" "CahnHilliard2Dtest2AMR" FALSE "2D EXE CH AMR" 1
            MAIN ../test2/main.cpp --amr -n 25 -al 2 -t 3)
create_col_comparison("CompareCahnHilliard2Dtest2AMR" "time_specialized.csv" "Saves/CahnHilliard/time_specialized.csv" -1 relativeEpsilon 1e-12 FALSE "CahnHilliard2Dtest2AMR" "2D CH AMR")
