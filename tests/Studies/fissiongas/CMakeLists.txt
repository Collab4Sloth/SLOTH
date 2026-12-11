# Fission gas studies (UO2): see the README.md of each case.

# Coefficients of the cases test1 to test3sym: coefficients.json written in the build directory
# of the case by generate_coefficients.py (nb_grains grain order parameters + the bubble, named
# parameter set preset, other options of the script in the remaining arguments), then the C++
# classes generated from it.
set(FISSIONGAS_DIR ${CMAKE_CURRENT_SOURCE_DIR})
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
             ${FISSIONGAS_DIR}/generate_coefficients.py)
function(fissiongas_coefficients nb_grains preset)
    set(json ${CMAKE_CURRENT_BINARY_DIR}/coefficients.json)
    execute_process(
        COMMAND ${Python3_EXECUTABLE} ${FISSIONGAS_DIR}/generate_coefficients.py
                -ng ${nb_grains} --preset ${preset} ${ARGN} -o ${json}
        RESULT_VARIABLE generation_result)
    if(NOT generation_result EQUAL 0)
        message(FATAL_ERROR "generate_coefficients.py failed in ${CMAKE_CURRENT_SOURCE_DIR}")
    endif()
    execute_process(COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f ${json}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endfunction()

# The *_time_specialized.csv files are appended to, so a previous run would corrupt the
# comparisons: the Saves directory of the test test_name is removed before it runs.
function(fissiongas_clean_saves test_name)
    add_test(NAME ${test_name}Clean COMMAND ${CMAKE_COMMAND} -E remove_directory Saves)
    set_tests_properties(${test_name}Clean PROPERTIES FIXTURES_SETUP ${test_name}Saves)
    set_tests_properties(${test_name} PROPERTIES FIXTURES_REQUIRED ${test_name}Saves)
endfunction()

add_subdirectory(test0)
add_subdirectory(test0gp)
add_subdirectory(test0plate)
add_subdirectory(test1)
if(SLOTH_USE_VORO)
    add_subdirectory(test2)
else()
    message(STATUS "FissionGas2Dtest2: enable SLOTH_USE_VORO to build the Voro++ case")
endif()
# The 3D cases share the code of the 2D ones (templates on the dimension): they are built in any
# case, and registered with CTest only on request (long runs).
option(FISSIONGAS_3D_TESTS "Register the 3D fission-gas cases test3 and test3sym with CTest" OFF)
add_subdirectory(test3)
add_subdirectory(test3sym)
add_subdirectory(periodic3d)
