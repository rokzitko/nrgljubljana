foreach(help_option IN ITEMS -h --help)
  execute_process(
    COMMAND "${TOOL}" "${help_option}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${TOOL_NAME} ${help_option} exited with ${result}: ${error}")
  endif()
  if(NOT output MATCHES "Usage")
    message(FATAL_ERROR "${TOOL_NAME} ${help_option} does not describe the usage: [${output}]")
  endif()
endforeach()
