# Half cell of test3 with reflection-symmetric initial bubbles (see README.md).
set(CURRENT_EXE FissionGas3Dtest3sym)
# Box of hexahedra built by SLOTH, periodic in y and z (no mesh file).
fissiongas_coefficients(4 aagesen --monolithic)

# One fixed-mesh time step. Registered with CTest only with FISSIONGAS_3D_TESTS=ON; the executable
# is built in any case.
if(FISSIONGAS_3D_TESTS)
    create_test("${CURRENT_EXE}" "${CURRENT_EXE}" FALSE "3D FISSIONGAS" 2 -noamr -t 1 -dtmin 1 -dtmax 1)
    fissiongas_clean_saves("${CURRENT_EXE}")

    # Same run with the monolithic scheme (fully implicit free energy, outputs in SavesMono, no
    # reference): inventories in the columns rho_v_integral and rho_g_integral of
    # SavesMono/Hex3DSym/time_specialized.csv.
    add_test(NAME ${CURRENT_EXE}mono
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:${CURRENT_EXE}> ${MPIEXEC_POSTFLAGS} -mono -fi -noamr -t 1 -dtmin 1 -dtmax 1)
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
