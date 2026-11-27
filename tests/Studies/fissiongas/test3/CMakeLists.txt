# Generate C++ from the four-grain coefficients.json. This case uses Aagesen et al.
# (2019), Table 1, with a common free-energy curvature of 2.57e9 J/m3.
execute_process(COMMAND python3 ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r  -f  ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

set(CURRENT_EXE FissionGas3Dtest3)
add_executable(${CURRENT_EXE} main.cpp)
target_link_libraries(${CURRENT_EXE} Sloth)
set_compile_options(${CURRENT_EXE})
add_dependencies(tests ${CURRENT_EXE})

# The hexagonal 3D mesh comes from generate_mesh.sh (make_hex_geo.py + gmsh -3 + finalize_mesh.py):
# see README.md in this directory. hex.msh has one physical volume "grain_1..4" per grain, a
# physical surface "box" on the outer faces, and a $Periodic section (after $Elements) pairing
# the opposite box faces in x, y and z; box size passed to the run with the -lx/-ly/-lz defaults.
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/hex.msh ${CMAKE_CURRENT_BINARY_DIR}/hex.msh COPYONLY)

# Short smoke run: 10 steps of dt=5 (AMR off, the estimator dominates the cost; use -amr for
# production runs). The specialized time files are appended to, not truncated, so a dirty
# Saves directory would corrupt the comparison. Register the run only when the machine has
# enough cores for the 12-rank smoke run.
cmake_host_system_information(RESULT NB_CORES QUERY NUMBER_OF_LOGICAL_CORES)
if(NB_CORES GREATER_EQUAL 12)
    add_test(
        NAME ${CURRENT_EXE}
        COMMAND bash -c "rm -rf Saves && mpirun -np 12 $<TARGET_FILE:${CURRENT_EXE}> -noamr -t 50 -dtmin 5 -dtmax 5"
    )
    set_tests_properties(${CURRENT_EXE} PROPERTIES LABELS "3D FISSIONGAS")

    # Compare the bubble fraction with a relative tolerance of 0.01%.
    create_col_comparison("Compare${CURRENT_EXE}" "op_time_specialized.csv"
        "Saves/Hex3D/OrderParameters_time_specialized.csv" "3;4" relativeEpsilon 1e-4 FALSE
        "${CURRENT_EXE}" "3D FISSIONGAS")

    create_col_comparison("Compare${CURRENT_EXE}Gas" "mug_time_specialized.csv"
        "Saves/Hex3D/MuGas_time_specialized.csv" "3;5" relativeEpsilon 1e-2 FALSE
        "${CURRENT_EXE}" "3D FISSIONGAS")
else()
    message(STATUS "${CURRENT_EXE}: smoke test skipped (needs >= 12 cores; this machine has ${NB_CORES})")
endif()
