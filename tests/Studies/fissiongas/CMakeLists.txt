# Fission gas studies (UO2): see the README.md of each case.

# Coefficients of the cases test1 to test4: coefficients.json written in the build directory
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
    execute_process(
        COMMAND ${Python3_EXECUTABLE} ${BUILD_SCRIPT_DIR}/GenerateCoefficient.py -r -f ${json}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endfunction()

# The *_time_specialized.csv files are appended to, so a previous run would corrupt the
# comparisons: the Saves directory of the test test_name is removed before it runs.
function(fissiongas_clean_saves test_name)
    add_test(NAME ${test_name}Clean COMMAND ${CMAKE_COMMAND} -E remove_directory Saves)
    set_tests_properties(${test_name}Clean PROPERTIES FIXTURES_SETUP ${test_name}Saves)
    set_tests_properties(${test_name} PROPERTIES FIXTURES_REQUIRED ${test_name}Saves)
endfunction()

# Long runs compared with the reference solutions (e.g. growth constant of test0plate): registered
# with CTest only on request.
option(FISSIONGAS_LONG_TESTS "Register the long fission-gas runs compared with references" OFF)

# Run test_name with the executable exe_name on nb_procs processes, the outputs being written in
# the directory saves (removed before the run), the remaining arguments being the options of the
# run (e.g. -mono, -mbdf2). The test has the labels of the test exe_name.
function(fissiongas_variant_test test_name exe_name nb_procs saves)
    add_test(NAME ${test_name}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nb_procs} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:${exe_name}> ${MPIEXEC_POSTFLAGS} ${ARGN})
    get_test_property(${exe_name} LABELS labels)
    set_tests_properties(${test_name} PROPERTIES LABELS "${labels}")
    add_test(NAME ${test_name}Clean COMMAND ${CMAKE_COMMAND} -E remove_directory ${saves})
    set_tests_properties(${test_name}Clean PROPERTIES FIXTURES_SETUP ${test_name}Saves)
    set_tests_properties(${test_name} PROPERTIES FIXTURES_REQUIRED ${test_name}Saves)
endfunction()

# Run exe_name<BDF2> on nb_procs processes with the conservative BDF2 scheme of the monolithic
# scheme (-mbdf2, outputs in SavesBDF2), the remaining arguments being the options of the run.
function(fissiongas_bdf2_test exe_name nb_procs)
    fissiongas_variant_test(${exe_name}BDF2 ${exe_name} ${nb_procs} SavesBDF2 -mbdf2 ${ARGN})
endfunction()

# Conservation check test_name, run after the test test_depend: the relative drift of the inventory
# (first column of results_file whose name starts with column) stays below tolerance
# (check_inventory.py). No reference file.
function(fissiongas_inventory_check test_name test_depend results_file column tolerance)
    add_test(NAME ${test_name}
             COMMAND ${Python3_EXECUTABLE} ${FISSIONGAS_DIR}/check_inventory.py
                     --column ${column} --tolerance ${tolerance} ${results_file})
    get_test_property(${test_depend} LABELS labels)
    set_tests_properties(${test_name} PROPERTIES DEPENDS ${test_depend} LABELS "${labels}")
endfunction()

# 3D case exe_name: registered with CTest (create_test on nb_procs processes, the remaining
# arguments being the options of the run, Saves removed before the run) with
# FISSIONGAS_3D_TESTS=ON, built only otherwise. The other tests of the case are added by the
# caller under if(FISSIONGAS_3D_TESTS).
function(fissiongas_3d_case exe_name nb_procs)
    if(FISSIONGAS_3D_TESTS)
        create_test("${exe_name}" "${exe_name}" FALSE "3D FISSIONGAS" ${nb_procs} ${ARGN})
        fissiongas_clean_saves("${exe_name}")
    else()
        message(STATUS "${exe_name}: built, not registered with CTest (FISSIONGAS_3D_TESTS=OFF)")
        add_executable(${exe_name} main.cpp)
        target_link_libraries(${exe_name} Sloth)
        target_include_directories(${exe_name} PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
        set_compile_options(${exe_name})
        add_dependencies(tests ${exe_name})
    endif()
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
option(FISSIONGAS_3D_TESTS
       "Register the 3D fission-gas cases test3, test3sym, test4 and periodic3d with CTest" OFF)
add_subdirectory(test3)
add_subdirectory(test3sym)
if(SLOTH_USE_VORO)
    add_subdirectory(test4)
else()
    message(STATUS "FissionGas3Dtest4: enable SLOTH_USE_VORO to build the random Voronoi case")
endif()
add_subdirectory(periodic3d)
