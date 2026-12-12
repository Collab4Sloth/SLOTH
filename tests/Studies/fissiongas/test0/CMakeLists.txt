# Aagesen et al., Phys. Rev. E 98, 023309 (2018), Sec. III.A morphology verification.
# FissionGasCoefficients.hpp is generated in the build directory of the case (included by
# create_test), never in the source tree.
execute_process(
    COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f
            ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

# Short smoke run in a clean output directory. The 2018 case uses model units:
# r = 10, 40 x 40 domain, dx = 0.5, kappa = m = 1, gamma_ab = 4.5, gamma_bb = 1.5.
create_test("FissionGas2Dtest0" "FissionGas2Dtest0" FALSE "2D FISSIONGAS" 2 -t 3 -dt 1)
fissiongas_clean_saves("FissionGas2Dtest0")
