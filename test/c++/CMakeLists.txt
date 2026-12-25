# Regression tests

file(STRINGS simple_tests simple_tests)
set(registered_tests)

set(chain_runtime_tests
  test40_tri test41_tri_mMAX40 test42_model_1orb test43_model_2orb
  test44_model_2orb_U test45_model_2orb_JU test46_adapt
  legacy_discretization_dmft_asym_qs legacy_discretization_ferromagnetic1
  legacy_spectral_gtls-qsz-T1e-10)

foreach(test ${simple_tests})
  nrg_symmetry_compiled(compiled ${CMAKE_CURRENT_SOURCE_DIR}/${test}/param)
  if(NOT compiled)
    continue()
  endif()
  if(test IN_LIST chain_runtime_tests)
    foreach(backend ${CHAIN_TEST_BACKENDS})
      add_chain_test(${test} ${backend} MODE runtime SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/${test}
        INPUTS param data PARAM_FILES param
        COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/runtest ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/${test}
        LABELS chain-fixed-seed)
      list(APPEND registered_tests ${test}_${backend})
    endforeach()
    continue()
  endif()
  configure_file(${test}/param ${test}/param COPYONLY)
  if(test STREQUAL "floquet_spu1_runtime")
    configure_file(${PROJECT_SOURCE_DIR}/test/nrginit+nrgrun/floquet_spu1/data ${test}/data COPYONLY)
  else()
    configure_file(${test}/data ${test}/data COPYONLY)
  endif()
  add_test(NAME ${test} COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/runtest ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/${test}
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test} )
  set_tests_properties(${test} PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}")
  list(APPEND registered_tests ${test})
endforeach()

foreach(test IN ITEMS dumpenergiesunscaled keepall_even keepall_odd h5ops)
  set(work test_${test})
  if(test STREQUAL "h5ops")
    set(seed test0_minimal_Nmax1)
    foreach(output IN ITEMS custom td)
      configure_file(${seed}/ref/${output} ${work}/ref/${output} COPYONLY)
    endforeach()
    configure_file(test_h5ops/ref/.physical-outputs ${work}/ref/.physical-outputs COPYONLY)
    set(reference ${CMAKE_CURRENT_BINARY_DIR}/${work}/ref)
  else()
    set(seed test0_minimal_Nmax3)
    set(reference ${CMAKE_CURRENT_SOURCE_DIR}/${seed}/ref)
  endif()
  configure_file(${seed}/param ${work}/param COPYONLY)
  configure_file(${seed}/data ${work}/data COPYONLY)
  add_test(NAME ${work} COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/solver-options.pl ${test}
           ${PROJECT_SOURCE_DIR} $<TARGET_FILE:nrg> ${reference}
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${work})
  set_tests_properties(${work} PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}")
endforeach()

set(archive ${CMAKE_CURRENT_SOURCE_DIR}/test49_template1)
file(GLOB archive_matrices RELATIVE ${archive} ${archive}/ham.SIAM..QS_* ${archive}/op.SIAM..QS.*)
foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
  add_chain_test(test49_template1_archived ${backend} MODE tool SOURCE ${archive}
    INPUTS param data.in Delta.dat FSOL.dat FSOLNEG.dat ${archive_matrices}
    COMMAND bash ${PROJECT_SOURCE_DIR}/test/nrginit++/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR}
                 ${archive} $<TARGET_FILE:instantiate> cached-template-solve)
endforeach()

# Regenerate the inputs independently of the fixed-seed runtime tests above.
if(Mathematica_FOUND)
  set(chain_prepare_tests
    test46_adapt test47_nrgchain test48_adapt_tri=old test49_template1
    test50_ref1 test51_template2 test52_ref2 test53_template3 test54_ref3)
  foreach(test ${chain_prepare_tests})
    set(mode initializer)
    set(inputs param Delta.dat prep)
    if(test MATCHES "^test(47|49|51|53)_")
      set(mode tool)
    endif()
    foreach(backend ${CHAIN_TEST_BACKENDS})
      add_chain_test(${test}_prepare ${backend} MODE ${mode} SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/${test}
        INPUTS ${inputs} PARAM_FILES param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/runprepare ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR}
          ${CMAKE_CURRENT_SOURCE_DIR}/${test} ${Mathematica_KERNEL_EXECUTABLE}
        LABELS chain-preparation)
      list(APPEND registered_tests ${test}_prepare_${backend})
    endforeach()
  endforeach()
endif()

configure_file(test_resume/param test_resume/param COPYONLY)
configure_file(test0_minimal_Nmax3/data test_resume/data COPYONLY)
add_test(NAME test_resume COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/resume_test $<TARGET_FILE:nrg> 2
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/test_resume)
set_tests_properties(test_resume PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}")

configure_file(test_resume_fdm/param test_resume_fdm/param COPYONLY)
configure_file(test_fdm_only/data test_resume_fdm/data COPYONLY)
add_test(NAME test_resume_fdm COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/resume_test $<TARGET_FILE:nrg> 3 density
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/test_resume_fdm)
set_tests_properties(test_resume_fdm PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}")

configure_file(test2_algorithms_dmnrg/param test_resume_generation/param COPYONLY)
configure_file(test2_algorithms_dmnrg/data test_resume_generation/data COPYONLY)
add_test(NAME test_resume_generation COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/resume_generation_test $<TARGET_FILE:nrg>
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/test_resume_generation)
set_tests_properties(test_resume_generation PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}")

if(GPROF)
  gprof("${registered_tests}" ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
endif()

if(NRG_MPI)
  file(STRINGS mpi_tests mpi_tests)

  macro(add_mpi_tests NumProc)
    foreach(test ${mpi_tests})
      configure_file(${test}/param ${test}_np${NumProc}/param COPYONLY)
      configure_file(${test}/data ${test}_np${NumProc}/data COPYONLY)
      add_test(NAME ${test}_np${NumProc}
              COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/runmpitest
                ${PROJECT_SOURCE_DIR}
                ${CMAKE_CURRENT_SOURCE_DIR}/${test}
                ${MPIEXEC_EXECUTABLE}
                ${MPIEXEC_PREFLAGS}
                ${MPIEXEC_NUMPROC_FLAG}
                ${NumProc}
                $<TARGET_FILE:nrg>
                ${MPIEXEC_POSTFLAGS}
              WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}_np${NumProc})
      set_tests_properties(${test}_np${NumProc} PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}" PROCESSORS ${NumProc})
    endforeach()
  endmacro()

  add_mpi_tests(1)
  add_mpi_tests(2)
  add_mpi_tests(3)
  add_mpi_tests(4)
endif()
