# Aagesen et al., Phys. Rev. E 98, 023309 (2018), Sec. III.A morphology verification.
execute_process(COMMAND python3 ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

set(CURRENT_EXE FissionGas2Dtest0)
add_executable(${CURRENT_EXE} main.cpp)
target_link_libraries(${CURRENT_EXE} Sloth)
set_compile_options(${CURRENT_EXE})
add_dependencies(tests ${CURRENT_EXE})

# Short smoke run in a clean output directory. The 2018 case uses model units:
# r = 10, 40 x 40 domain, dx = 0.5, kappa = m = 1, gamma_ab = 4.5, gamma_bb = 1.5.
add_test(
    NAME FissionGas2Dtest0
    COMMAND bash -c "rm -rf Saves && mpirun -np 2 $<TARGET_FILE:${CURRENT_EXE}> -t 10 -dt 1"
)
set_tests_properties(FissionGas2Dtest0 PROPERTIES LABELS "2D FISSIONGAS")
