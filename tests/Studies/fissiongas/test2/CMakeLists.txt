# Kim et al. 1800 K thermodynamics for five grains; no mesh file is stored.
execute_process(COMMAND python3 ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

set(CURRENT_EXE FissionGas2Dtest2)
add_executable(${CURRENT_EXE} main.cpp)
target_link_libraries(${CURRENT_EXE} Sloth)
set_compile_options(${CURRENT_EXE})
add_dependencies(tests ${CURRENT_EXE})

# The non-AMR run is built but not registered with CTest: it is expensive, and
# FissionGas2Dtest2amr is the registered smoke case for this geometry.

