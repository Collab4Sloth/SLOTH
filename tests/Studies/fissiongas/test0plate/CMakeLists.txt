# Aagesen et al., Phys. Rev. E 98, 023309 (2018), Sec. III.C kinetics verification: 1D growth of a
# beta plate into a supersaturated alpha matrix.
execute_process(COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

# Short run of the monolithic scheme (default): conservation of the species (column rho_integral of
# Saves/PlateMono/time_specialized.csv) and Newton at the round-off floor. Far from the parabolic
# regime: the growth constant is checked by plate_growth.py after the default run (t = 1e6).
create_test("FissionGas1Dtest0plate" "FissionGas1Dtest0plate" FALSE "1D FISSIONGAS" 1
    -t 1e4 -dtmax 100)
fissiongas_clean_saves("FissionGas1Dtest0plate")

# Growth constant: python3 plate_growth.py Saves/PlateMono/time_specialized.csv in the build
# directory, after the default run (not registered with CTest).
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/plate_growth.py ${CMAKE_CURRENT_BINARY_DIR}/plate_growth.py
    COPYONLY)
