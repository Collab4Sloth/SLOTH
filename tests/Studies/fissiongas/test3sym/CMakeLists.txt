set(CURRENT_EXE FissionGas3Dtest3sym)
find_program(TEST3SYM_GMSH gmsh)
if(NOT TEST3SYM_GMSH)
    message(STATUS "${CURRENT_EXE}: gmsh is required to generate the half-cell mesh")
    return()
endif()

add_custom_command(
    OUTPUT hex_sym.msh
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/make_hex_geo.py
    COMMAND ${TEST3SYM_GMSH} hex_sym.geo -2 -format msh2 -setnumber Mesh.SaveAll 1 -o hex_sym_raw.msh
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/finalize_mesh.py
    DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/make_hex_geo.py ${CMAKE_CURRENT_SOURCE_DIR}/finalize_mesh.py
    BYPRODUCTS hex_sym.geo hex_sym_raw.msh
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    VERBATIM
)
add_custom_target(${CURRENT_EXE}Mesh DEPENDS hex_sym.msh)

execute_process(
    COMMAND python3 ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    RESULT_VARIABLE coefficient_generation_result
)
if(NOT coefficient_generation_result STREQUAL "0")
    message(FATAL_ERROR "Failed to generate the test3sym coefficients")
endif()

add_executable(${CURRENT_EXE} main.cpp)
target_link_libraries(${CURRENT_EXE} Sloth)
set_compile_options(${CURRENT_EXE})
add_dependencies(${CURRENT_EXE} ${CURRENT_EXE}Mesh)
add_dependencies(tests ${CURRENT_EXE})

add_test(
    NAME ${CURRENT_EXE}
    COMMAND bash -c "rm -rf Saves/Hex3DSym && mpirun -np 2 $<TARGET_FILE:${CURRENT_EXE}> -noamr -t 1 -dtmin 1 -dtmax 1"
)
set_tests_properties(${CURRENT_EXE} PROPERTIES LABELS "3D FISSIONGAS")
