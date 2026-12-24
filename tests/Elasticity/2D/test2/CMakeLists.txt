execute_process(COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

create_test("Elasticity2Dtest2" "Elasticity2Dtest2" FALSE "2D EXE ELAS" 1)
create_col_comparison("CompareElasticity2Dtest2" "time_specialized.csv" "Saves/Solute/time_specialized.csv" -1 relativeEpsilon 1e-12 FALSE "Elasticity2Dtest2" "2D ELAS")
