# Minimal case: conservation of a diffusion in a periodic 3D box, in parallel (see main.cpp).
execute_process(
    COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f
            ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

# Short run on 2 ranks on a coarse mesh (4 steps), registered with CTest only with
# FISSIONGAS_3D_TESTS=ON; the executable is built in any case. The integral of c (column
# c_integral of Saves/Periodic3D/time_specialized.csv) is checked without reference: it is
# constant up to the rounding errors whatever the number of ranks.
set(CURRENT_EXE FissionGas3Dperiodic3d)
fissiongas_3d_case(${CURRENT_EXE} 2 -dx 60)
if(FISSIONGAS_3D_TESTS)
    fissiongas_inventory_check("${CURRENT_EXE}Inventory" "${CURRENT_EXE}"
        "Saves/Periodic3D/time_specialized.csv" c_integral 1e-12)
endif()
