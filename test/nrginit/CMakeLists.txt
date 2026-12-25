find_package(Perl REQUIRED)

# Regression tests

file(STRINGS simple_tests simple_tests)

foreach(test ${simple_tests})
  file(GLOB inputs RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}/${test} ${test}/*.m)
  if(test MATCHES "_(generate_template|GENERATE_TEMPLATE)($|_)")
    # These generate symbolic templates, not numerical Wilson chains.
    foreach(input IN ITEMS param ${inputs})
      configure_file(${test}/${input} ${test}/${input} COPYONLY)
    endforeach()
    add_test(NAME ${test} COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/runtest ${PROJECT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/${test} ${Mathematica_KERNEL_EXECUTABLE}
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})
    set_tests_properties(${test} PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}")
  else()
    set(compare_args)
    if(test MATCHES "^nrginit(107_QSZTZ_A_d|108_QSTZ_A_d|109_QSZTZ_indexed_orbital)$")
      set(compare_args --degenerate-data)
    endif()
    foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
      add_chain_test(${test} ${backend} MODE initializer SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/${test}
                     INPUTS param ${inputs}
                     COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/runtest ${PROJECT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/${test}
                             ${Mathematica_KERNEL_EXECUTABLE} ${compare_args})
    endforeach()
  endif()
endforeach()

foreach(test IN ITEMS legacy_lrspin legacy_hook_basis legacy_manual_v_scalar legacy_manual_v_spin_mixing)
  file(GLOB inputs RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}/${test} ${test}/*.m ${test}/*.dat)
  set(mode initializer)
  if(test MATCHES "^legacy_manual_v_")
    # These cases import the same manual coefficients with either selector.
    set(mode tool)
  endif()
  foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
    add_chain_test(${test} ${backend} MODE ${mode} SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/${test}
                   INPUTS param ${inputs}
                   COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/check-seed ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE} ${test})
  endforeach()
endforeach()

add_test(NAME nrginit_retired_settings
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/retired-settings ${PROJECT_SOURCE_DIR}/test/nrginit/run ${Mathematica_KERNEL_EXECUTABLE})
add_test(NAME nrginit_requested_operators
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/requested-operators ${PROJECT_SOURCE_DIR}/test/nrginit/run ${Mathematica_KERNEL_EXECUTABLE})
add_test(NAME nrginit_model_definitions
         COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/model-definitions.pl ${PROJECT_SOURCE_DIR}/test/nrginit/run ${Mathematica_KERNEL_EXECUTABLE})
set_tests_properties(nrginit_model_definitions PROPERTIES TIMEOUT 600)
add_test(NAME nrginit_operator_symmetry
         COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/operator-symmetry.pl ${PROJECT_SOURCE_DIR}/test/nrginit/run ${Mathematica_KERNEL_EXECUTABLE})
set_tests_properties(nrginit_operator_symmetry PROPERTIES TIMEOUT 600)
# The checks of bandrescale for nrginit++, applied to the Mathematica initializer (about 50 initializations)
add_test(NAME nrginit_bandrescale
         COMMAND ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit++/bandrescale.pl $<TARGET_FILE:nrginit++> $<TARGET_FILE:adapt>
                 $<TARGET_FILE:nrgchain> $<TARGET_FILE:instantiate> $<BOOL:${SYM_MORE}> ${Mathematica_KERNEL_EXECUTABLE})
set_tests_properties(nrginit_bandrescale PROPERTIES TIMEOUT 900 ENVIRONMENT "${TEST_BUILD_ENV}")

# MIXING is a legacy SU4 variant.
foreach(su4_case IN ITEMS polarized unpolarized polarized_mixing)
  add_test(NAME nrginit_su4_${su4_case}
    COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/su4-polarized.pl ${su4_case}
            ${CMAKE_CURRENT_SOURCE_DIR}/run ${Mathematica_KERNEL_EXECUTABLE})
  set_tests_properties(nrginit_su4_${su4_case} PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}")
endforeach()

add_test(NAME nrginit_bool_parser
         COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_bool_parser ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE})

add_test(NAME nrginit_spin_recoupling
         COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_spin_recoupling ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE})

add_test(NAME nrginit_sneg_numeric_zeros
         COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_sneg_numeric_zeros ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE})

add_test(NAME nrginit_sneg_primitives
         COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_sneg_primitives ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE})

add_test(NAME nrginit_qstz_basis
         COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_qstz_basis ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE})

add_test(NAME nrginit_qsztz_basis
         COMMAND ${Mathematica_KERNEL_EXECUTABLE} -noinit -noprompt -script ${CMAKE_CURRENT_SOURCE_DIR}/qsztz_basis.m)
set_tests_properties(nrginit_qsztz_basis PROPERTIES ENVIRONMENT "NRG_INIT_DIR=${PROJECT_SOURCE_DIR}/nrginit"
                     PASS_REGULAR_EXPRESSION "PASS QSZTZ basis" TIMEOUT 120)

if(NRGLJUBLJANA_INSTALL_NRGINIT)
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  add_test(NAME nrginit_qsztz_one_step
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/qsztz_one_step.py
                   ${CMAKE_COMMAND} ${PROJECT_BINARY_DIR}/nrginit ${NRGLJUBLJANA_INSTALL_NRGINIT_DIR}
                   ${Mathematica_KERNEL_EXECUTABLE} $<TARGET_FILE:nrg>)
  set_tests_properties(nrginit_qsztz_one_step PROPERTIES TIMEOUT 180
    ENVIRONMENT "${TEST_BUILD_ENV};MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:nrgljubljana_c>;DYLD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:nrgljubljana_c>")

  add_test(NAME nrginit_qj_installed_seed
           COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/test_qj_installed_seed
                   ${CMAKE_COMMAND} ${PROJECT_BINARY_DIR}/nrginit ${NRGLJUBLJANA_INSTALL_NRGINIT_DIR}
                   ${Mathematica_KERNEL_EXECUTABLE} ${PERL_EXECUTABLE})
  set_tests_properties(nrginit_qj_installed_seed PROPERTIES TIMEOUT 180)
endif()

add_test(NAME nrginit_floquet_primitives
         COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_floquet_primitives ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE})

add_test(NAME nrginit_chain_defaults
         COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_rkpw ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE} chain_defaults)

foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
  add_test(NAME nrginit_mapping_${backend}
           COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_rkpw ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE} chain_mapping)
  set_tests_properties(nrginit_mapping_${backend} PROPERTIES
    ENVIRONMENT "${TEST_BUILD_ENV};CHAIN_TEST_BACKEND=${backend}" LABELS chain-${backend})
  foreach(suite dmft_empty hardgap_mapping)
    add_test(NAME nrginit_${suite}_${backend}
             COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_rkpw ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE} ${suite})
    set_tests_properties(nrginit_${suite}_${backend} PROPERTIES
      ENVIRONMENT "${TEST_BUILD_ENV};CHAIN_TEST_BACKEND=${backend}" LABELS chain-${backend})
  endforeach()
  add_test(NAME nrginit_serialization_${backend}
           COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_chain_serialization ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE})
  set_tests_properties(nrginit_serialization_${backend} PROPERTIES
    ENVIRONMENT "${TEST_BUILD_ENV};CHAIN_TEST_BACKEND=${backend}" LABELS chain-${backend})
endforeach()

if(TEST_CHAIN_LEGACY)
  add_test(NAME nrginit_chain_legacy
           COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_rkpw ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE} chain_legacy)
  set_tests_properties(nrginit_chain_legacy PROPERTIES LABELS chain-legacy)
endif()

if(TEST_CHAIN_RKPW)
  add_test(NAME nrginit_rkpw
           COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_rkpw ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE})
  add_test(NAME nrginit_pipeline_rkpw
           COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/test_rkpw_pipeline ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR}
                        ${Mathematica_KERNEL_EXECUTABLE})
  set_tests_properties(nrginit_rkpw nrginit_pipeline_rkpw PROPERTIES LABELS chain-rkpw ENVIRONMENT "${TEST_BUILD_ENV}")
endif()

option(TEST_CHAIN_CROSSCHECK "Compare initializer legacy and RKPW implementations" OFF)
if(TEST_CHAIN_CROSSCHECK AND TEST_CHAIN_LEGACY AND TEST_CHAIN_RKPW)
  add_test(NAME nrginit_chain_crosscheck
           COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_rkpw ${PROJECT_SOURCE_DIR} ${Mathematica_KERNEL_EXECUTABLE} chain_crosscheck)
  set_tests_properties(nrginit_chain_crosscheck PROPERTIES LABELS "chain-crosscheck;chain-uses-legacy;chain-uses-rkpw")
endif()
