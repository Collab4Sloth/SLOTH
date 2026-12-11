# 3D hexagonal polycrystal of Aagesen et al., Comput. Mater. Sci. 161 (2019): four-grain
# coefficients.json with Table 1 parameters and a common free-energy curvature of 2.57e9 J/m3.
fissiongas_coefficients(4 aagesen --monolithic)

# The mesh is a periodic box of hexahedra built by SLOTH (no mesh file); the grains are initial
# fields of the ideal honeycomb (see main.cpp).

# Short run: 2 steps of dt=5 on 2 ranks (AMR off, the estimator dominates the cost; use -amr for
# production runs). Registered with CTest only with FISSIONGAS_3D_TESTS=ON; the executable is built
# in any case.
set(CURRENT_EXE FissionGas3Dtest3)
if(FISSIONGAS_3D_TESTS)
    create_test("${CURRENT_EXE}" "${CURRENT_EXE}" FALSE "3D FISSIONGAS" 2
        -noamr -t 10 -dtmin 5 -dtmax 5)
    fissiongas_clean_saves("${CURRENT_EXE}")

    # Same run with the monolithic scheme (fully implicit free energy, outputs in SavesMono, no
    # reference): inventories in the columns rho_v_integral and rho_g_integral of
    # SavesMono/Hex3D/time_specialized.csv.
    add_test(NAME ${CURRENT_EXE}mono
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:${CURRENT_EXE}> ${MPIEXEC_POSTFLAGS} -mono -fi -noamr -t 10 -dtmin 5 -dtmax 5)
    set_tests_properties(${CURRENT_EXE}mono PROPERTIES LABELS "3D FISSIONGAS")
    add_test(NAME ${CURRENT_EXE}monoClean COMMAND ${CMAKE_COMMAND} -E remove_directory SavesMono)
    set_tests_properties(${CURRENT_EXE}monoClean PROPERTIES FIXTURES_SETUP ${CURRENT_EXE}monoSaves)
    set_tests_properties(${CURRENT_EXE}mono PROPERTIES FIXTURES_REQUIRED ${CURRENT_EXE}monoSaves)

    # Compare the bubble fraction with a relative tolerance of 0.01%.
    create_col_comparison("Compare${CURRENT_EXE}" "op_time_specialized.csv"
        "Saves/Hex3D/OrderParameters_time_specialized.csv" "2;3;4" relativeEpsilon 1e-4 FALSE
        "${CURRENT_EXE}" "3D FISSIONGAS")

    create_col_comparison("Compare${CURRENT_EXE}Gas" "mug_time_specialized.csv"
        "Saves/Hex3D/MuGas_time_specialized.csv" "2;5" relativeEpsilon 1e-2 FALSE
        "${CURRENT_EXE}" "3D FISSIONGAS")
else()
    message(STATUS "${CURRENT_EXE}: built, not registered with CTest (FISSIONGAS_3D_TESTS=OFF)")
    add_executable(${CURRENT_EXE} main.cpp)
    target_link_libraries(${CURRENT_EXE} Sloth)
    target_include_directories(${CURRENT_EXE} PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
    set_compile_options(${CURRENT_EXE})
    add_dependencies(tests ${CURRENT_EXE})
endif()
