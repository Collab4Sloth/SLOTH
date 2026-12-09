# 3D hexagonal polycrystal of Aagesen et al., Comput. Mater. Sci. 161 (2019): four-grain
# coefficients.json with Table 1 parameters and a common free-energy curvature of 2.57e9 J/m3.
fissiongas_coefficients(4 aagesen)

# The hexagonal 3D mesh comes from generate_mesh.sh (make_hex_geo.py + gmsh -3 + finalize_mesh.py):
# see README.md in this directory. hex.msh has one physical volume "grain_1..4" per grain, a
# physical surface "box" on the outer faces, and a $Periodic section (after $Elements) pairing
# the opposite box faces in x, y and z; box size passed to the run with the -lx/-ly/-lz defaults.
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/hex.msh ${CMAKE_CURRENT_BINARY_DIR}/hex.msh COPYONLY)

# Short run: 10 steps of dt=5 (AMR off, the estimator dominates the cost; use -amr for production
# runs). Registered only when the machine has enough cores for the 12-rank run; the executable is
# built in any case.
set(CURRENT_EXE FissionGas3Dtest3)
cmake_host_system_information(RESULT NB_CORES QUERY NUMBER_OF_LOGICAL_CORES)
if(NB_CORES GREATER_EQUAL 12)
    create_test("${CURRENT_EXE}" "${CURRENT_EXE}" FALSE "3D FISSIONGAS" 12
        -noamr -t 50 -dtmin 5 -dtmax 5)
    fissiongas_clean_saves("${CURRENT_EXE}")

    # Compare the bubble fraction with a relative tolerance of 0.01%.
    create_col_comparison("Compare${CURRENT_EXE}" "op_time_specialized.csv"
        "Saves/Hex3D/OrderParameters_time_specialized.csv" "2;3;4" relativeEpsilon 1e-4 FALSE
        "${CURRENT_EXE}" "3D FISSIONGAS")

    create_col_comparison("Compare${CURRENT_EXE}Gas" "mug_time_specialized.csv"
        "Saves/Hex3D/MuGas_time_specialized.csv" "2;5" relativeEpsilon 1e-2 FALSE
        "${CURRENT_EXE}" "3D FISSIONGAS")
else()
    message(STATUS "${CURRENT_EXE}: run skipped (needs >= 12 cores; this machine has ${NB_CORES})")
    add_executable(${CURRENT_EXE} main.cpp)
    target_link_libraries(${CURRENT_EXE} Sloth)
    target_include_directories(${CURRENT_EXE} PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
    set_compile_options(${CURRENT_EXE})
    add_dependencies(tests ${CURRENT_EXE})
endif()
