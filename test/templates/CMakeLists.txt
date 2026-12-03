# Regression tests

file(STRINGS simple_tests simple_tests)
file(STRINGS template50_inputs TEMPLATE50_INPUTS)
set(profile_tests)

foreach(test ${simple_tests})
  if(test STREQUAL "template49_ref")
    # Prepared data is backend-neutral; no reconstruction takes place.
    configure_file(${test}/param ${test}/param COPYONLY)
    configure_file(${test}/data ${test}/data COPYONLY)
    add_test(NAME ${test} COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/runtest ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/${test}
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})
    set_tests_properties(${test} PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}")
    list(APPEND profile_tests ${test})
  else()
    foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
      set(source ${CMAKE_CURRENT_SOURCE_DIR}/${test})
      add_chain_test(nrginit_cpp_${test} ${backend} MODE initializer SOURCE ${source} INPUTS param ${TEMPLATE50_INPUTS}
        COMMAND bash ${PROJECT_SOURCE_DIR}/test/nrginit++/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR}
                     ${source} $<TARGET_FILE:instantiate> cached-template-solve
        LABELS nrginit-cpp)
      list(APPEND profile_tests nrginit_cpp_${test}_${backend})
      if(test STREQUAL "template50_template")
        add_chain_test(nrginit_cpp_template50_generate ${backend} MODE initializer SOURCE ${source}
          INPUTS param model.m modeloperators.m
          COMMAND bash ${PROJECT_SOURCE_DIR}/test/nrginit++/paired-template ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR}
                       ${source} $<TARGET_FILE:nrginit++> $<TARGET_FILE:instantiate>
          LABELS nrginit-cpp)
        list(APPEND profile_tests nrginit_cpp_template50_generate_${backend})
      endif()
      if(Mathematica_FOUND AND SYM_ALL)
        add_chain_test(${test} ${backend} MODE initializer SOURCE ${source} INPUTS param ${TEMPLATE50_INPUTS}
          COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/runtest ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} ${Mathematica_KERNEL_EXECUTABLE})
        list(APPEND profile_tests ${test}_${backend})
      endif()
    endforeach()
  endif()
endforeach()

if(GPROF)
  gprof("${profile_tests}" ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
endif()
