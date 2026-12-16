# Aagesen et al., Phys. Rev. E 98, 023309 (2018), Sec. III.A morphology verification.
execute_process(
    COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f
            ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

# Short run. The 2018 case uses model units: r = 10, 40 x 40 domain, dx = 0.5, kappa = m = 1,
# gamma_ab = 4.5, gamma_bb = 1.5.
create_test("FissionGas2Dtest0gp" "FissionGas2Dtest0gp" FALSE "2D FISSIONGAS" 2 -t 3 -dt 1)
fissiongas_clean_saves("FissionGas2Dtest0gp")

# Same short run with the conservative BDF2 scheme of the monolithic scheme (-mbdf2): first step
# with implicit Euler, then BDF2. Outputs in SavesBDF2.
fissiongas_bdf2_test("FissionGas2Dtest0gp" 2 -t 3 -dt 1)

# Integral of eta_a and of the chemical potential, for both schemes.
create_col_comparison("CompareFissionGas2Dtest0gp" "time_specialized.csv"
    "Saves/Morphology/time_specialized.csv" "2;3;5" relativeEpsilon 1e-6 FALSE
    "FissionGas2Dtest0gp" "2D FISSIONGAS")
create_col_comparison("CompareFissionGas2Dtest0gpBDF2" "bdf2_time_specialized.csv"
    "SavesBDF2/Morphology/time_specialized.csv" "2;3;5" relativeEpsilon 1e-6 FALSE
    "FissionGas2Dtest0gpBDF2" "2D FISSIONGAS")

# Conservation of the species (column rho_integral), without reference.
fissiongas_inventory_check("FissionGas2Dtest0gpInventory" "FissionGas2Dtest0gp"
    "Saves/Morphology/time_specialized.csv" rho_integral 1e-11)
fissiongas_inventory_check("FissionGas2Dtest0gpBDF2Inventory" "FissionGas2Dtest0gpBDF2"
    "SavesBDF2/Morphology/time_specialized.csv" rho_integral 1e-11)

# Dihedral angle and Young relations (python3 dihedral_angle.py in the build directory, after a
# run long enough to reach equilibrium, e.g. the default -t 100): not registered with CTest, the
# short run above is far from equilibrium.
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/dihedral_angle.py
               ${CMAKE_CURRENT_BINARY_DIR}/dihedral_angle.py COPYONLY)
