# Regression tests

file(STRINGS simple_tests simple_tests)

foreach(test ${simple_tests})
  nrg_symmetry_compiled(compiled ${CMAKE_CURRENT_SOURCE_DIR}/${test}/param)
  if(NOT compiled)
    continue()
  endif()
  configure_file(${test}/param ${test}/param COPYONLY)
  configure_file(${test}/data ${test}/data COPYONLY)
  add_test(NAME ${test} COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/runtest ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/${test}
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})
endforeach()

if(Mathematica_FOUND)
  set(test supercurrent_SDS_0.5Pi)
  set(source ${CMAKE_CURRENT_SOURCE_DIR}/${test})
  foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
    add_chain_test(${test}_prepare ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND ${PERL_EXECUTABLE} ${source}/prepare.pl ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR}
              ${source} ${Mathematica_KERNEL_EXECUTABLE}
      LABELS chain-preparation)
  endforeach()
endif()
