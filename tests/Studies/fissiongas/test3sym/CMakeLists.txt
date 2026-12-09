# Half cell of test3 with reflection-symmetric initial bubbles (see README.md).
set(CURRENT_EXE FissionGas3Dtest3sym)
find_program(TEST3SYM_GMSH gmsh)
if(NOT TEST3SYM_GMSH)
    message(STATUS "${CURRENT_EXE}: gmsh is required to generate the half-cell mesh")
    return()
endif()

add_custom_command(
    OUTPUT hex_sym.msh
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/make_hex_geo.py
    COMMAND ${TEST3SYM_GMSH} hex_sym.geo -2 -format msh2 -setnumber Mesh.SaveAll 1 -o hex_sym_raw.msh
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/finalize_mesh.py
    DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/make_hex_geo.py ${CMAKE_CURRENT_SOURCE_DIR}/finalize_mesh.py
            ${FISSIONGAS_DIR}/hex_cell.py
    BYPRODUCTS hex_sym.geo hex_sym_raw.msh
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    VERBATIM
)
add_custom_target(${CURRENT_EXE}Mesh DEPENDS hex_sym.msh)

fissiongas_coefficients(4 aagesen)

# One fixed-mesh time step.
create_test("${CURRENT_EXE}" "${CURRENT_EXE}" FALSE "3D FISSIONGAS" 2 -noamr -t 1 -dtmin 1 -dtmax 1)
add_dependencies(${CURRENT_EXE} ${CURRENT_EXE}Mesh)
fissiongas_clean_saves("${CURRENT_EXE}")
