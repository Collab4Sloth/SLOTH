# Aagesen et al., Phys. Rev. E 98, 023309 (2018), Sec. III.C kinetics verification: 1D growth of a
# beta plate into a supersaturated alpha matrix.
execute_process(
    COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f
            ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

# Short run of the monolithic scheme (default), Newton at the round-off floor. Far from the
# parabolic regime: the growth constant is checked by plate_growth.py after the default run
# (t = 1e6).
create_test("FissionGas1Dtest0plate" "FissionGas1Dtest0plate" FALSE "1D FISSIONGAS" 1
    -t 1e3 -dtmax 100)
fissiongas_clean_saves("FissionGas1Dtest0plate")

# Same short run with the conservative BDF2 scheme (-mbdf2, outputs in SavesBDF2).
fissiongas_bdf2_test("FissionGas1Dtest0plate" 1 -t 1e3 -dtmax 100)

# Half-thickness of the plate (integral of eta_b) and integral of the chemical potential, for both
# schemes.
create_col_comparison("CompareFissionGas1Dtest0plate" "time_specialized.csv"
    "Saves/PlateMono/time_specialized.csv" "2;3;5" relativeEpsilon 1e-6 FALSE
    "FissionGas1Dtest0plate" "1D FISSIONGAS")
create_col_comparison("CompareFissionGas1Dtest0plateBDF2" "bdf2_time_specialized.csv"
    "SavesBDF2/PlateMono/time_specialized.csv" "2;3;5" relativeEpsilon 1e-6 FALSE
    "FissionGas1Dtest0plateBDF2" "1D FISSIONGAS")

# Conservation of the species (column rho_integral), without reference.
fissiongas_inventory_check("FissionGas1Dtest0plateInventory" "FissionGas1Dtest0plate"
    "Saves/PlateMono/time_specialized.csv" rho_integral 1e-11)
fissiongas_inventory_check("FissionGas1Dtest0plateBDF2Inventory" "FissionGas1Dtest0plateBDF2"
    "SavesBDF2/PlateMono/time_specialized.csv" rho_integral 1e-11)

# Growth constant: python3 plate_growth.py Saves/PlateMono/time_specialized.csv in the build
# directory, after the default run (not registered with CTest).
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/plate_growth.py
               ${CMAKE_CURRENT_BINARY_DIR}/plate_growth.py COPYONLY)

# Long run (FISSIONGAS_LONG_TESTS): default run (t = 1e6, adaptive time step) of the monolithic
# scheme with the conservative BDF2 scheme, as in the paper (BDF2 and adaptive time stepping), in
# the subdirectory long (outputs long/SavesBDF2, apart from the short runs). Then plate_growth.py:
# growth constant compared with the exact solution (--check: relative error) and inventory of the
# species (--check-inventory: relative drift). Measured (dx = 1, 1027 steps): relative error on
# alpha1 -2.6e-5 (implicit Euler: +1.4e-4), inventory drift 1.5e-13.
if(FISSIONGAS_LONG_TESTS)
    set(long_dir ${CMAKE_CURRENT_BINARY_DIR}/long)
    file(MAKE_DIRECTORY ${long_dir})
    set(long_test FissionGas1Dtest0plateBDF2Long)
    add_test(NAME ${long_test}Clean COMMAND ${CMAKE_COMMAND} -E remove_directory SavesBDF2
             WORKING_DIRECTORY ${long_dir})
    add_test(NAME ${long_test}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:FissionGas1Dtest0plate> ${MPIEXEC_POSTFLAGS} -mbdf2
             WORKING_DIRECTORY ${long_dir})
    add_test(NAME ${long_test}Check
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_BINARY_DIR}/plate_growth.py
                     --check 1e-4 --check-inventory 1e-11
                     SavesBDF2/PlateMono/time_specialized.csv
             WORKING_DIRECTORY ${long_dir})
    set_tests_properties(${long_test}Clean PROPERTIES FIXTURES_SETUP ${long_test}Saves)
    set_tests_properties(${long_test} PROPERTIES FIXTURES_REQUIRED ${long_test}Saves
                         FIXTURES_SETUP ${long_test}Run)
    set_tests_properties(${long_test}Check PROPERTIES FIXTURES_REQUIRED ${long_test}Run)
    set_tests_properties(${long_test} ${long_test}Check PROPERTIES LABELS "1D FISSIONGAS LONG")
endif()
