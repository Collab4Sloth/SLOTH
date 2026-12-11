# Voro++ polycrystal at the scale of Kim et al. (2022), five grains; Kelly AMR on the Allen-Cahn
# problem (-amr, default) or fixed mesh (-noamr).
fissiongas_coefficients(5 kim --grain-fractions --monolithic)

# Short AMR run for the coverage: one step of dt=5. AMR is attached only to the OrderParameters/Allen-Cahn problem in main.cpp;
# MuVac and MuGas share the mesh and are transferred when it changes.
set(CURRENT_EXE FissionGas2Dtest2)
create_test("${CURRENT_EXE}" "${CURRENT_EXE}" FALSE "2D FISSIONGAS" 2
    -amr -elm_amr 1 -erm_amr 1e-3 -t 5 -dtmin 5 -dtmax 5)
fissiongas_clean_saves("${CURRENT_EXE}")

# Same run with the monolithic scheme (fully implicit free energy, outputs in SavesMono, no
# reference yet): the AMR is driven by the order parameters, the chemical potentials are
# transferred; the inventories of the species are in the columns rho_v_integral and
# rho_g_integral of SavesMono/KimVoroAMR/time_specialized.csv.
add_test(NAME ${CURRENT_EXE}mono
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                 $<TARGET_FILE:${CURRENT_EXE}> ${MPIEXEC_POSTFLAGS} -mono -fi -amr -elm_amr 1
                 -erm_amr 1e-3 -t 5 -dtmin 5 -dtmax 5)
set_tests_properties(${CURRENT_EXE}mono PROPERTIES LABELS "2D FISSIONGAS")
add_test(NAME ${CURRENT_EXE}monoClean COMMAND ${CMAKE_COMMAND} -E remove_directory SavesMono)
set_tests_properties(${CURRENT_EXE}monoClean PROPERTIES FIXTURES_SETUP ${CURRENT_EXE}monoSaves)
set_tests_properties(${CURRENT_EXE}mono PROPERTIES FIXTURES_REQUIRED ${CURRENT_EXE}monoSaves)

# Monolithic scheme with the conservative BDF2 scheme (-mbdf2, implicit production rates): two
# steps (implicit Euler, then BDF2 with the history transferred by the AMR). Outputs in
# SavesMonoBDF2.
add_test(NAME ${CURRENT_EXE}monoBDF2
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                 $<TARGET_FILE:${CURRENT_EXE}> ${MPIEXEC_POSTFLAGS} -mono -mbdf2 -fi -amr
                 -elm_amr 1 -erm_amr 1e-3 -t 10 -dtmin 5 -dtmax 5)
set_tests_properties(${CURRENT_EXE}monoBDF2 PROPERTIES LABELS "2D FISSIONGAS")
add_test(NAME ${CURRENT_EXE}monoBDF2Clean
         COMMAND ${CMAKE_COMMAND} -E remove_directory SavesMonoBDF2)
set_tests_properties(${CURRENT_EXE}monoBDF2Clean PROPERTIES
                     FIXTURES_SETUP ${CURRENT_EXE}monoBDF2Saves)
set_tests_properties(${CURRENT_EXE}monoBDF2 PROPERTIES
                     FIXTURES_REQUIRED ${CURRENT_EXE}monoBDF2Saves)

# Order parameters: bubble integral and average. AMR makes the mesh non-bit-reproducible,
# so compare at a looser tolerance than the fixed-mesh references.
create_col_comparison("Compare${CURRENT_EXE}" "op_time_specialized.csv"
    "Saves/KimVoroAMR/OrderParameters_time_specialized.csv" "2;3;4" relativeEpsilon 1e-4 FALSE
    "${CURRENT_EXE}" "2D FISSIONGAS")

# Gas chemical potential and inventory: iterative solves are not bit-reproducible under AMR.
create_col_comparison("Compare${CURRENT_EXE}Gas" "mug_time_specialized.csv"
    "Saves/KimVoroAMR/MuGas_time_specialized.csv" "2;5" relativeEpsilon 1e-2 FALSE
    "${CURRENT_EXE}" "2D FISSIONGAS")
