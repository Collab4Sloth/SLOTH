add_custom_target(tests
    COMMENT "Build all tests " DEPENDS Sloth
)

# MPI launcher used by the tests.
# MPIEXEC_EXECUTABLE / MPIEXEC_NUMPROC_FLAG are normally provided by
# find_package(MPI) (SLOTHMFEM4SLOTH.cmake). They can be overridden on the command
# line, e.g. -DMPIEXEC_EXECUTABLE=/path/to/mpirun.
# Fallback (MFEM without MPI): look for mpiexec/mpirun as before.
if(NOT MPIEXEC_EXECUTABLE)
  find_program(MPIEXEC_EXECUTABLE NAMES mpiexec mpirun)
endif()
if(NOT MPIEXEC_NUMPROC_FLAG)
  set(MPIEXEC_NUMPROC_FLAG "-np")
endif()
# COMPARISON test
# cols: columns of col_compare.py separated by ";", the first one being the iteration or time
# column, which is not compared (e.g. "2;3;4" compares the columns 3 and 4 at the times of the
# column 2), or -1 for all the columns. The numbers of rows of the results and of the reference
# must be equal.
function(create_col_comparison test_name reference_file results_file cols criterion threshold test_will_fail test_depend test_label)
  set(DEST_DIR ${CMAKE_CURRENT_BINARY_DIR}/ref_${test_name})
  file(GLOB_RECURSE REF_FILE ${CMAKE_CURRENT_SOURCE_DIR}/ref/${reference_file})
  file(MAKE_DIRECTORY ${DEST_DIR})
  configure_file(${REF_FILE} ${DEST_DIR}/${reference_file} COPYONLY)
  configure_file(${CMAKE_SOURCE_DIR}/tests/tools/col_compare.py ${CMAKE_CURRENT_BINARY_DIR}/col_compare.py COPYONLY)

  add_test(NAME ${test_name} COMMAND ${Python3_EXECUTABLE} col_compare.py -f ${results_file} ${DEST_DIR}/${reference_file} -c ${cols} -e ${criterion} -k ${threshold} -w 1)
  set_tests_properties(${test_name} PROPERTIES WILL_FAIL ${test_will_fail})
  set_tests_properties(${test_name} PROPERTIES DEPENDS ${test_depend})
  set_tests_properties(${test_name} PROPERTIES LABELS ${test_label})
endfunction() # COMPARISON test

# COMPARISON test for convergence study
function(create_col_comparison_convergence test_name reference_file results_file cols criterion threshold test_will_fail test_depend test_label domaine_size time_step_to_study)
  set(DEST_DIR ${CMAKE_CURRENT_BINARY_DIR}/ref_${test_name})
  file(GLOB_RECURSE REF_FILE ${CMAKE_CURRENT_SOURCE_DIR}/ref/${reference_file})
  file(MAKE_DIRECTORY ${DEST_DIR})
  configure_file(${REF_FILE} ${DEST_DIR}/${reference_file} COPYONLY)
  configure_file(${CMAKE_SOURCE_DIR}/tests/tools/col_compare.py ${CMAKE_CURRENT_BINARY_DIR}/col_compare.py COPYONLY)

  add_test(NAME ${test_name} COMMAND bash -c "\"${Python3_EXECUTABLE}\" convergence_study.py -l ${domaine_size} -t ${time_step_to_study} && \"${Python3_EXECUTABLE}\" col_compare.py -f ${results_file} ${DEST_DIR}/${reference_file} -c ${cols} -e ${criterion} -k ${threshold} -w 1" )
  set_tests_properties(${test_name} PROPERTIES WILL_FAIL ${test_will_fail})
  set_tests_properties(${test_name} PROPERTIES DEPENDS ${test_depend})
  set_tests_properties(${test_name} PROPERTIES LABELS ${test_label})
endfunction() # COMPARISON test

# CREATION  test
# Optional arguments after test_cpu: options of the executable for the test run.
# Optional keyword MAIN <file>: source of the executable (main.cpp of the current directory by
# default), e.g. MAIN ../test1/main.cpp to share the same main.cpp between two tests that only
# differ by their options (uniform mesh / AMR, time scheme...):
#   create_test("Sintering2Dtest1AMR" "Sintering2Dtest1AMR" FALSE "2D EXE CHAC AMR" 2
#               MAIN ../test1/main.cpp --amr -n 50 -al 2)
function(create_test exe_name test_name test_will_fail test_label test_cpu)
  cmake_parse_arguments(PARSE_ARGV 5 CREATE_TEST "" "MAIN" "")
  if(CREATE_TEST_MAIN)
    get_filename_component(MAIN_SOURCE ${CREATE_TEST_MAIN} ABSOLUTE BASE_DIR ${CMAKE_CURRENT_SOURCE_DIR})
  else()
    set(MAIN_SOURCE main.cpp)
  endif()
  set(CURRENT_EXE ${exe_name})

  add_executable(${CURRENT_EXE} ${MAIN_SOURCE})
  target_link_libraries(${CURRENT_EXE} Sloth)

  target_include_directories(${CURRENT_EXE}
      PUBLIC
          $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/tests>
          $<INSTALL_INTERFACE:tests>
  )
  # Headers generated at configure time (GenerateCoefficient.py) are written
  # in the build directory of the test, not in the source tree.
  target_include_directories(${CURRENT_EXE} PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
  # RPATH depending on OS
  if(APPLE)
      set_target_properties(${CURRENT_EXE} PROPERTIES
          INSTALL_RPATH "@loader_path/../lib"
      )
  elseif(UNIX)
      set_target_properties(${CURRENT_EXE} PROPERTIES
          INSTALL_RPATH "$ORIGIN/../lib"
      )
  endif()

  add_test(NAME ${test_name} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${test_cpu} ${MPIEXEC_PREFLAGS} ${CMAKE_CURRENT_BINARY_DIR}/${CURRENT_EXE} ${MPIEXEC_POSTFLAGS} ${CREATE_TEST_UNPARSED_ARGUMENTS})
  set_tests_properties(${test_name} PROPERTIES WILL_FAIL ${test_will_fail})
  set_tests_properties(${test_name} PROPERTIES LABELS ${test_label})

  set_compile_options(${CURRENT_EXE})
  # TODO(CCI): uncomment? 
  # install(TARGETS ${CURRENT_EXE} DESTINATION tests)
  add_dependencies(tests ${CURRENT_EXE})

endfunction(create_test)

# COEFFICIENTS generated from a JSON file
# The SLOTH generator (Sloth_COEFFICIENT_SCRIPT, run with Python3_EXECUTABLE) writes the classes
# of json_file, with their first and second derivatives, in
# <build dir of the test>/<header_name>.hpp (header_name: "outputfile" of the JSON file).
# The header is regenerated at build time whenever the JSON file changes.
function(add_generated_coefficients target json_file header_name)
  set(header ${CMAKE_CURRENT_BINARY_DIR}/${header_name}.hpp)
  add_custom_command(
    OUTPUT ${header}
    COMMAND ${Python3_EXECUTABLE} ${Sloth_COEFFICIENT_SCRIPT} -r -f ${json_file}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    DEPENDS ${json_file}
    COMMENT "Generating ${header_name}.hpp from ${json_file}")
  target_sources(${target} PRIVATE ${header})
endfunction(add_generated_coefficients)
