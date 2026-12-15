file(STRINGS simple_tests simple_tests)
if(NOT SYM_ALL)
  # These templates instantiate U1, which belongs to the ALL set in c++/symmetries.def.
  list(REMOVE_ITEM simple_tests instantiate1_u1_perchannel instantiate1_u1_perchannel_temporaries instantiate1_current_template)
endif()

foreach(test ${simple_tests})
  set(inputs param)
  foreach(file template data.in ham_0)
    if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${test}/${file})
      list(APPEND inputs ${file})
    endif()
  endforeach()
  foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
    add_chain_test(${test} ${backend} MODE tool SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/${test}
      INPUTS ${inputs}
      COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/${test}/run ${PROJECT_BINARY_DIR}/tools ${PROJECT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/${test})
  endforeach()
endforeach()
