include(${CMAKE_CURRENT_SOURCE_DIR}/ChainBackendTests.cmake)

# The test scripts invoke h5dump by name, so check the same search path.
find_program(H5DUMP_EXECUTABLE NAMES h5dump PATHS ENV PATH NO_DEFAULT_PATH NO_CACHE)
if(NOT H5DUMP_EXECUTABLE)
  message(FATAL_ERROR "The test suite requires h5dump in PATH. On Debian or Ubuntu, install hdf5-tools.")
endif()

execute_process(
  COMMAND "${PERL_EXECUTABLE}" -MTest::More -MJSON::PP -e 1
  RESULT_VARIABLE perl_modules_status
  ERROR_VARIABLE perl_modules_error
  ERROR_STRIP_TRAILING_WHITESPACE)
if(NOT perl_modules_status STREQUAL "0")
  message(FATAL_ERROR
    "The test suite requires Perl with Test::More and JSON::PP. "
    "Install the modules for ${PERL_EXECUTABLE} or set -DPERL_EXECUTABLE to a Perl that provides them.\n"
    "${perl_modules_error}")
endif()

if(GPROF)
  message(STATUS "*** gprof instrumentalization enabled")
  find_program(GPROF_EXECUTABLE gprof REQUIRED)
  set(NRGLJUBLJANA_GPROF_SUM_SCRIPT ${CMAKE_CURRENT_LIST_DIR}/gprof_sum.cmake)
  set(NRGLJUBLJANA_GPROF_REPORT_SCRIPT ${CMAKE_CURRENT_LIST_DIR}/gprof_report.cmake)
  set(GPROF_DEPEND)
  add_custom_target(gprof_start
                    COMMAND ${CMAKE_COMMAND} -E echo "gprof start"
                    COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR}
                    COMMAND ${CMAKE_COMMAND} -E rm -f ${CMAKE_BINARY_DIR}/gmon.sum
                    WORKING_DIRECTORY ${CMAKE_BINARY_DIR} )

  macro(gprof simple_tests current_source_dir current_binary_dir)
    get_filename_component(dir ${current_source_dir} NAME_WE)
    add_custom_target(gprof_${dir}
                      COMMAND ${CMAKE_COMMAND} -E echo "gprof_${dir} start"
                      COMMAND ${CMAKE_CTEST_COMMAND}
                      WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
    set(GPROF_DEPEND ${GPROF_DEPEND} "gprof_${dir}" PARENT_SCOPE)
    add_custom_command(TARGET gprof_${dir} POST_BUILD
                       COMMAND ${CMAKE_COMMAND}
                         "-DSIMPLE_TESTS=${simple_tests}"
                        "-DCURRENT_BINARY_DIR=${current_binary_dir}"
                        "-DBINARY_DIR=${CMAKE_BINARY_DIR}"
                        "-DNRG_EXECUTABLE=$<TARGET_FILE:nrg>"
                        "-DGMON_SUM=${CMAKE_BINARY_DIR}/gmon.sum"
                        "-DGPROF_EXECUTABLE=${GPROF_EXECUTABLE}"
                        -P ${NRGLJUBLJANA_GPROF_SUM_SCRIPT}
                      WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
  endmacro()
endif()

add_subdirectory(unit)

# Native C++ SDK acceptance: build from the installed headers and run the
# standalone examples plus real/complex, replay and MPI lifecycle checks.
find_package(Python3 REQUIRED COMPONENTS Interpreter)
add_test(NAME installed_hooks COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hooks/contract.py
  ${PROJECT_BINARY_DIR} ${PROJECT_SOURCE_DIR} ${CMAKE_INSTALL_BINDIR} ${CMAKE_INSTALL_LIBDIR} ${CMAKE_INSTALL_DATADIR} $<CONFIG>
  ${MPIEXEC_EXECUTABLE} ${MPIEXEC_PREFLAGS} ${MPIEXEC_NUMPROC_FLAG} 2)
set_tests_properties(installed_hooks PROPERTIES TIMEOUT 600 PROCESSORS 2 ENVIRONMENT "${TEST_BUILD_ENV}")

if(SYM_ALL)
  set(autotune_suites spinless auto entropy spectral)
  if(SYM_MORE)
    list(APPEND autotune_suites splitting)
  endif()
  foreach(suite ${autotune_suites})
    add_test(NAME autotune_${suite} COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/autotune/test_driver.py ${suite}
      ${PROJECT_BINARY_DIR}/tools/autotune $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg> ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(autotune_${suite} PROPERTIES TIMEOUT 120 LABELS diagnostics ENVIRONMENT "${TEST_BUILD_ENV}")
  endforeach()
  # The multi-axis study launches over 100 solver processes, each with its own sanitizer startup.
  if(ASAN OR UBSAN)
    set_tests_properties(autotune_auto PROPERTIES TIMEOUT 1200)
  else()
    set_tests_properties(autotune_auto PROPERTIES TIMEOUT 300)
  endif()
endif()

# paramupdate: the text of the updated files, and its rules against those of the programs
set(paramupdate_test ${PROJECT_SOURCE_DIR}/tools/paramupdate/test_paramupdate.py)
add_test(NAME paramupdate_text COMMAND ${Python3_EXECUTABLE} ${paramupdate_test} text ${PROJECT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR}/paramupdate_text)
set_tests_properties(paramupdate_text PROPERTIES TIMEOUT 120)
if(SYM_ALL)
  add_test(NAME paramupdate_programs COMMAND ${Python3_EXECUTABLE} ${paramupdate_test} programs ${PROJECT_SOURCE_DIR}
    ${CMAKE_CURRENT_BINARY_DIR}/paramupdate_programs $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg> $<TARGET_FILE:nrgchain>)
  set_tests_properties(paramupdate_programs PROPERTIES TIMEOUT 600 ENVIRONMENT "${TEST_BUILD_ENV}")
endif()

# RG flow viewer: the solver's dumpflow output, the viewer model (needs Node.js), the nrgflow server and the
# matplotlib renderer (skipped without matplotlib).
set(flowviewer_test "${PROJECT_SOURCE_DIR}/tools/flowviewer/test")
add_test(NAME flowviewer_dumpflow COMMAND ${Python3_EXECUTABLE} ${flowviewer_test}/check_dumpflow.py $<TARGET_FILE:nrg>
  ${CMAKE_CURRENT_SOURCE_DIR}/c++/test65_algorithms_mats ${CMAKE_CURRENT_BINARY_DIR}/flowviewer_dumpflow)
set_tests_properties(flowviewer_dumpflow PROPERTIES TIMEOUT 300 LABELS flowviewer ENVIRONMENT "${TEST_BUILD_ENV}")
find_program(NODE_EXECUTABLE node)
if(NODE_EXECUTABLE)
  # The host that runs the tests may lack the Node.js found here, as on a cluster whose nodes share the build
  # directory. run_node.py then exits with 77 and flowviewer_python skips rendering.
  set(flowviewer_node ${Python3_EXECUTABLE} ${flowviewer_test}/run_node.py ${NODE_EXECUTABLE})
  add_test(NAME flowviewer_model COMMAND ${flowviewer_node} ${flowviewer_test}/test_model.js)
  set_tests_properties(flowviewer_model PROPERTIES TIMEOUT 120 LABELS flowviewer SKIP_RETURN_CODE 77)
  add_test(NAME flowviewer_tdavg COMMAND ${flowviewer_node} ${flowviewer_test}/check_tdavg.js $<TARGET_FILE:tdavg>
    ${CMAKE_CURRENT_SOURCE_DIR}/tools/tdavg/tdavg1 ${CMAKE_CURRENT_BINARY_DIR}/flowviewer_tdavg)
  set_tests_properties(flowviewer_tdavg PROPERTIES TIMEOUT 120 LABELS flowviewer SKIP_RETURN_CODE 77)
  add_test(NAME flowviewer_analysis COMMAND ${flowviewer_node} ${flowviewer_test}/check_analysis.js $<TARGET_FILE:nrginit++>
    $<TARGET_FILE:nrg> ${CMAKE_CURRENT_BINARY_DIR}/flowviewer_analysis)
  set_tests_properties(flowviewer_analysis PROPERTIES TIMEOUT 600 LABELS flowviewer SKIP_RETURN_CODE 77 ENVIRONMENT "${TEST_BUILD_ENV}")
  add_test(NAME flowviewer_python COMMAND ${Python3_EXECUTABLE} ${flowviewer_test}/test_python.py ${NODE_EXECUTABLE})
else()
  message(STATUS "Node.js not found: flowviewer_model is not registered and flowviewer_python skips rendering")
  add_test(NAME flowviewer_python COMMAND ${Python3_EXECUTABLE} ${flowviewer_test}/test_python.py)
endif()
set_tests_properties(flowviewer_python PROPERTIES TIMEOUT 300 LABELS flowviewer)

# Discarded-weight diagnostic (diagnostics/discarded_weight): truncation-error estimate written by nrg.
add_test(NAME diagnostics_discarded_weight COMMAND ${Python3_EXECUTABLE}
  ${PROJECT_SOURCE_DIR}/diagnostics/discarded_weight/test/check_discarded_weight.py $<TARGET_FILE:nrg>
  $<TARGET_FILE:nrginit++> ${CMAKE_CURRENT_BINARY_DIR}/diagnostics_discarded_weight)
set_tests_properties(diagnostics_discarded_weight PROPERTIES TIMEOUT 300 LABELS diagnostics ENVIRONMENT "${TEST_BUILD_ENV}")
# Ground-space partial trace in a full Fock basis, including complex pairing if compiled.
add_test(NAME impurity_entanglement_ed COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/impurity_entanglement/check.py $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg>
  ${CMAKE_CURRENT_BINARY_DIR}/impurity_entanglement_ed ${SYM_MORE})
set_tests_properties(impurity_entanglement_ed PROPERTIES TIMEOUT 300 SKIP_RETURN_CODE 77 ENVIRONMENT "${TEST_BUILD_ENV}")
add_test(NAME fdm_identity COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/c++/check_fdm_identity.py $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg>)
set_tests_properties(fdm_identity PROPERTIES TIMEOUT 120 ENVIRONMENT "${TEST_BUILD_ENV}")
add_test(NAME diagnostics_td_truncation COMMAND ${Python3_EXECUTABLE}
  ${PROJECT_SOURCE_DIR}/diagnostics/td_truncation/test/check_td_truncation.py $<TARGET_FILE:nrg>
  $<TARGET_FILE:nrginit++> ${CMAKE_CURRENT_BINARY_DIR}/diagnostics_td_truncation)
set_tests_properties(diagnostics_td_truncation PROPERTIES TIMEOUT 300 LABELS diagnostics ENVIRONMENT "${TEST_BUILD_ENV}")
add_test(NAME diagnostics_tdavg_errors COMMAND ${Python3_EXECUTABLE}
  ${PROJECT_SOURCE_DIR}/diagnostics/z_spread/test/check_tdavg_errors.py $<TARGET_FILE:tdavg>
  ${CMAKE_CURRENT_BINARY_DIR}/diagnostics_tdavg_errors)
set_tests_properties(diagnostics_tdavg_errors PROPERTIES TIMEOUT 120 LABELS diagnostics)
# Needs numpy in the Python used by CTest; skipped (exit code 77) otherwise.
add_test(NAME diagnostics_chaincheck COMMAND ${Python3_EXECUTABLE}
  ${PROJECT_SOURCE_DIR}/diagnostics/chain_quality/test/check_chaincheck.py $<TARGET_FILE:nrginit++>
  $<TARGET_FILE:adapt> $<TARGET_FILE:nrg> ${CMAKE_CURRENT_BINARY_DIR}/diagnostics_chaincheck)
set_tests_properties(diagnostics_chaincheck PROPERTIES TIMEOUT 300 LABELS diagnostics SKIP_RETURN_CODE 77
  ENVIRONMENT "${TEST_BUILD_ENV}")
# Templates of the built-in SIAM for all supported symmetry types against direct generation (solver results).
if(SYM_ALL AND SYM_MORE)
  add_test(NAME templates_symmetries COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/templates/check_templates.py $<TARGET_FILE:nrginit++> $<TARGET_FILE:instantiate> $<TARGET_FILE:nrg>
    ${CMAKE_CURRENT_BINARY_DIR}/templates_symmetries)
  set_tests_properties(templates_symmetries PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77 ENVIRONMENT "${TEST_BUILD_ENV}")
endif()
# Uniform superconducting gaps (bcsgap, bcsgap1, bcsgap2, ...) on every Wilson-chain site: untruncated NRG against exact
# diagonalization, for nrginit++ and (with Mathematica) nrginit; SDS needs opposite gaps; ambiguous gaps are refused.
set(pairing_mathematica)
if(Mathematica_FOUND)
  set(pairing_mathematica ${PROJECT_SOURCE_DIR}/test/nrginit/run ${Mathematica_KERNEL_EXECUTABLE})
endif()
if(SYM_ALL AND SYM_MORE)
  add_test(NAME pairing_uniform_gaps COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/pairing/check_pairing.py $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg>
    ${CMAKE_CURRENT_BINARY_DIR}/pairing_uniform_gaps ${pairing_mathematica})
  set_tests_properties(pairing_uniform_gaps PROPERTIES TIMEOUT 600 SKIP_RETURN_CODE 77 ENVIRONMENT "${TEST_BUILD_ENV}")
endif()
# QSZ templates of the built-in SIAM (with and without the local field) against direct generation.
add_test(NAME templates_qsz COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/templates_qsz/check_qsz_template.py $<TARGET_FILE:nrginit++> $<TARGET_FILE:instantiate>
  ${CMAKE_CURRENT_SOURCE_DIR}/mycomp-ignoresigns.pl ${CMAKE_CURRENT_BINARY_DIR}/templates_qsz)
set_tests_properties(templates_qsz PROPERTIES TIMEOUT 300 ENVIRONMENT "${TEST_BUILD_ENV}")
# Eigensolver fallback (diag_fallback): a block on which Accelerate's dsyevd fails to converge.
add_test(NAME diag_fallback COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/diag_fallback/check_fallback.py $<TARGET_FILE:nrg> ${CMAKE_CURRENT_BINARY_DIR}/diag_fallback)
set_tests_properties(diag_fallback PROPERTIES TIMEOUT 300 ENVIRONMENT "${TEST_BUILD_ENV}")
if(ASAN OR UBSAN)
  # Both runs of the 2000-state calculation check the eigenvectors in Debug builds.
  set_tests_properties(diag_fallback PROPERTIES TIMEOUT 600)
endif()
# Time-dependent NRG (docs/docs/tdnrg.md): seed eigenvectors for the overlap recursion.
add_test(NAME tdnrg_seed_vectors COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/tdnrg/check_seed_vectors.py $<TARGET_FILE:nrginit++>
  $<TARGET_FILE:instantiate> ${CMAKE_CURRENT_BINARY_DIR}/tdnrg_seed_vectors)
set_tests_properties(tdnrg_seed_vectors PROPERTIES TIMEOUT 120 LABELS tdnrg SKIP_RETURN_CODE 77 ENVIRONMENT "${TEST_BUILD_ENV}")
add_test(NAME tdnrg_quench COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/tdnrg/check_quench.py $<TARGET_FILE:nrg> $<TARGET_FILE:nrginit++>
  $<TARGET_FILE:instantiate> ${CMAKE_CURRENT_BINARY_DIR}/tdnrg_quench)
set_tests_properties(tdnrg_quench PROPERTIES TIMEOUT 600 LABELS tdnrg SKIP_RETURN_CODE 77 ENVIRONMENT "${TEST_BUILD_ENV}")
add_test(NAME tdnrg_local COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/tdnrg/check_local.py $<TARGET_FILE:nrg> $<TARGET_FILE:nrginit++> ${CMAKE_CURRENT_BINARY_DIR}/tdnrg_local)
set_tests_properties(tdnrg_local PROPERTIES TIMEOUT 300 LABELS tdnrg SKIP_RETURN_CODE 77 ENVIRONMENT "${TEST_BUILD_ENV}")
add_test(NAME tdnrg_work COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/tdnrg/check_work.py $<TARGET_FILE:nrg> $<TARGET_FILE:nrginit++>
  $<TARGET_FILE:instantiate> ${CMAKE_CURRENT_BINARY_DIR}/tdnrg_work)
set_tests_properties(tdnrg_work PROPERTIES TIMEOUT 300 LABELS tdnrg SKIP_RETURN_CODE 77 ENVIRONMENT "${TEST_BUILD_ENV}")
add_test(NAME tdnrg_spectral COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/tdnrg/check_spectral.py $<TARGET_FILE:nrg> $<TARGET_FILE:nrginit++>
  $<TARGET_FILE:instantiate> ${CMAKE_CURRENT_BINARY_DIR}/tdnrg_spectral)
set_tests_properties(tdnrg_spectral PROPERTIES TIMEOUT 300 LABELS tdnrg SKIP_RETURN_CODE 77 ENVIRONMENT "${TEST_BUILD_ENV}")
add_test(NAME tdnrg_avg COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/tdnrg/check_tdnrgavg.py ${CMAKE_CURRENT_BINARY_DIR}/tdnrg_avg)
set_tests_properties(tdnrg_avg PROPERTIES TIMEOUT 120 LABELS tdnrg SKIP_RETURN_CODE 77)
add_test(NAME tdnrg_driver COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/tdnrg/check_quench_driver.py ${PROJECT_BINARY_DIR} ${CMAKE_CURRENT_BINARY_DIR}/tdnrg_driver)
set_tests_properties(tdnrg_driver PROPERTIES TIMEOUT 900 LABELS tdnrg SKIP_RETURN_CODE 77 ENVIRONMENT "${TEST_BUILD_ENV}")

add_subdirectory(c++)
add_subdirectory(nrginit++)
add_subdirectory(c++sym_basic)

if(SYM_MORE)
  add_subdirectory(c++sym_more)
  add_subdirectory(c++sym_spsu2)
  add_subdirectory(templates)
endif()

if(SYM_ALL)
  add_subdirectory(c++sym_all)
  add_subdirectory(c++sym_conventions)
  add_subdirectory(complex)
endif()

if(TEST_LONG AND SYM_ALL)
  add_subdirectory(test_long)
endif()

add_subdirectory(tools)
add_subdirectory(scripts)
add_subdirectory(nrgspawn)
add_subdirectory(mixchain+nrgrun)

if(TEST_SCIENTIFIC)
  add_subdirectory(scientific)
endif()

if(Mathematica_FOUND)
  add_test(NAME nrginit_module_isolation
           COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/nrginit/test_module_isolation ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE})
endif()

if(Mathematica_FOUND AND SYM_ALL)
  add_subdirectory(nrginit)
  add_subdirectory(nrginit_spsu2)
  add_subdirectory(nrginit+nrgrun)
  if (TEST_LONG)
    add_subdirectory(nrginit+nrgrun_long)
  endif()
  if (SYM_ALL)
      add_subdirectory(models)
      if (TEST_LONG)
        add_subdirectory(models_long)
      endif()
  endif()
endif()

if(GPROF)
  add_custom_target(gprof DEPENDS ${GPROF_DEPEND}
                    COMMAND ${CMAKE_COMMAND} -E echo "gprof end"
                    COMMAND ${CMAKE_COMMAND}
                      "-DNRG_EXECUTABLE=$<TARGET_FILE:nrg>"
                      "-DGMON_SUM=${CMAKE_BINARY_DIR}/gmon.sum"
                      "-DOUTPUT_FILE=${CMAKE_BINARY_DIR}/gprof.result"
                      "-DGPROF_EXECUTABLE=${GPROF_EXECUTABLE}"
                      -P ${NRGLJUBLJANA_GPROF_REPORT_SCRIPT}
                    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
  )
endif()
