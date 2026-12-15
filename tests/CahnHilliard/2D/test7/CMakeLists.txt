execute_process(COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f  ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

# Spreading of a liquid lens (three-component Cahn-Hilliard model of Boyer and Minjeaud, AMR)
create_test("CahnHilliard2Dtest7" "CahnHilliard2Dtest7" FALSE "2D EXE CH AMR" 1)
create_col_comparison("CompareCahnHilliard2Dtest7" "time_specialized.csv"
                      "Saves/TernaryCahnHilliard/time_specialized.csv" -1 relativeEpsilon 1e-12
                      FALSE "CahnHilliard2Dtest7" "2D CH AMR")
