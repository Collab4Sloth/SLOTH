# Random 3D periodic Voronoi polycrystal with the model of Aagesen et al., Comput. Mater. Sci. 161
# (2019): eight-grain coefficients.json with the parameters of test3.
fissiongas_coefficients(8 aagesen --monolithic)

# The mesh is a periodic cube of hexahedra built by SLOTH; the microstructure comes from the
# kernel generator (Voro++ for the grain faces, triple lines and corners, see main.cpp).

# Short run: 1 step on 2 ranks on a coarse mesh (AMR off). Registered with CTest only with
# FISSIONGAS_3D_TESTS=ON (no reference yet: smoke test); the executable is built in any case.
set(CURRENT_EXE FissionGas3Dtest4)
if(FISSIONGAS_3D_TESTS)
    create_test("${CURRENT_EXE}" "${CURRENT_EXE}" FALSE "3D FISSIONGAS" 2
        -noamr -dx 80 -t 5 -dtmin 5 -dtmax 5)
    fissiongas_clean_saves("${CURRENT_EXE}")

    # Same run with the monolithic scheme (outputs in SavesMono).
    add_test(NAME ${CURRENT_EXE}mono
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:${CURRENT_EXE}> ${MPIEXEC_POSTFLAGS} -mono -fi -noamr -dx 80
                     -t 5 -dtmin 5 -dtmax 5)
    set_tests_properties(${CURRENT_EXE}mono PROPERTIES LABELS "3D FISSIONGAS")
    add_test(NAME ${CURRENT_EXE}monoClean COMMAND ${CMAKE_COMMAND} -E remove_directory SavesMono)
    set_tests_properties(${CURRENT_EXE}monoClean PROPERTIES FIXTURES_SETUP ${CURRENT_EXE}monoSaves)
    set_tests_properties(${CURRENT_EXE}mono PROPERTIES FIXTURES_REQUIRED ${CURRENT_EXE}monoSaves)
else()
    message(STATUS "${CURRENT_EXE}: built, not registered with CTest (FISSIONGAS_3D_TESTS=OFF)")
    add_executable(${CURRENT_EXE} main.cpp)
    target_link_libraries(${CURRENT_EXE} Sloth)
    target_include_directories(${CURRENT_EXE} PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
    set_compile_options(${CURRENT_EXE})
    add_dependencies(tests ${CURRENT_EXE})
endif()
