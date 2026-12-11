# Minimal case: conservation of a diffusion in a periodic 3D box, in parallel (see main.cpp).
# Built only, not registered with CTest: run it at several numbers of ranks and compare the
# column c_integral of Saves/Periodic3D/time_specialized.csv.
execute_process(COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f ${CMAKE_CURRENT_SOURCE_DIR}/coefficients.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
add_executable(FissionGas3Dperiodic3d main.cpp)
target_link_libraries(FissionGas3Dperiodic3d Sloth)
target_include_directories(FissionGas3Dperiodic3d PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
set_compile_options(FissionGas3Dperiodic3d)
add_dependencies(tests FissionGas3Dperiodic3d)
