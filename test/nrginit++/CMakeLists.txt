add_executable(nrginit_wolfram_test wolfram.cpp)
target_compile_features(nrginit_wolfram_test PRIVATE cxx_std_20)
target_include_directories(nrginit_wolfram_test PRIVATE ${PROJECT_SOURCE_DIR}/nrginit++)
target_link_libraries(nrginit_wolfram_test PRIVATE nrginit_wolfram nrgljubljana_c gtest_main project_warnings)
nrgljubljana_apply_strict_floating_point(nrginit_wolfram_test)
add_test(NAME nrginit_cpp_wolfram COMMAND nrginit_wolfram_test)

add_executable(nrginit_sneg_primitives_test sneg-primitives.cpp)
target_compile_features(nrginit_sneg_primitives_test PRIVATE cxx_std_20)
target_include_directories(nrginit_sneg_primitives_test PRIVATE ${PROJECT_SOURCE_DIR}/nrginit++)
target_link_libraries(nrginit_sneg_primitives_test PRIVATE nrginit_model nrginit_wolfram nrgljubljana_c gsl gtest_main project_warnings)
target_sources(nrginit_sneg_primitives_test PRIVATE $<TARGET_OBJECTS:nrgchain_core>)
nrgljubljana_apply_strict_floating_point(nrginit_sneg_primitives_test)
add_test(NAME nrginit_cpp_sneg_primitives COMMAND nrginit_sneg_primitives_test)

add_test(NAME nrginit_cpp_custom_model
         COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/custom-model.pl $<TARGET_FILE:nrginit++>
                 ${PROJECT_SOURCE_DIR}/test/nrginit/nrginit0_minimal/param $<BOOL:${SYM_ALL}> $<BOOL:${SYM_MORE}>)
add_test(NAME nrginit_cpp_legacy_sneg_hooks
         COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/legacy-sneg-hooks.pl $<TARGET_FILE:nrginit++> $<TARGET_FILE:instantiate>
                 ${PROJECT_SOURCE_DIR}/test/c++/test46_adapt $<BOOL:${SYM_ALL}> $<BOOL:${SYM_MORE}>)
set_tests_properties(nrginit_cpp_wolfram nrginit_cpp_sneg_primitives nrginit_cpp_custom_model nrginit_cpp_legacy_sneg_hooks PROPERTIES
                     ENVIRONMENT "${TEST_BUILD_ENV}" LABELS nrginit-cpp)

add_test(NAME nrginit_cpp_impurity_basis
         COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/impurity-basis.pl $<TARGET_FILE:nrginit++>)
set_tests_properties(nrginit_cpp_impurity_basis PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}" LABELS nrginit-cpp)

add_test(NAME nrginit_cpp_retired_settings
         COMMAND bash ${PROJECT_SOURCE_DIR}/test/nrginit/retired-settings $<TARGET_FILE:nrginit++>)
set_tests_properties(nrginit_cpp_retired_settings PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}" LABELS nrginit-cpp)

# Manual hybridization weights need neither a reconstruction backend nor a kernel.
foreach(su4_case IN ITEMS polarized unpolarized)
  add_test(NAME nrginit_cpp_su4_${su4_case}
    COMMAND ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/su4-polarized.pl ${su4_case} $<TARGET_FILE:nrginit++>)
  set_tests_properties(nrginit_cpp_su4_${su4_case} PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}" LABELS nrginit-cpp)
endforeach()

foreach(fixture IN ITEMS test47_nrgchain test49_template1 test51_template2 test53_template3)
  set(source ${PROJECT_SOURCE_DIR}/test/c++/${fixture})
  set(workdir ${CMAKE_CURRENT_BINARY_DIR}/nrginit_cpp_${fixture})
  file(MAKE_DIRECTORY ${workdir})
  foreach(input IN ITEMS param xi.dat zeta.dat theta.dat)
    configure_file(${source}/${input} ${workdir}/${input} COPYONLY)
  endforeach()
  set(invocation solve)
  if(fixture MATCHES "_template")
    set(invocation template-solve $<TARGET_FILE:instantiate>)
  endif()
  add_test(NAME nrginit_cpp_${fixture}
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> ${invocation}
            ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/data
    WORKING_DIRECTORY ${workdir})
  set_tests_properties(nrginit_cpp_${fixture} PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}" LABELS nrginit-cpp)
endforeach()

if(SYM_MORE)
  set(manual_pairing_fixtures c++sym_spsu2/spsu2_kappa c++sym_spsu2/spsu2_kappa-sign
      c++sym_spsu2/spsu2_kappa+eps c++sym_spsu2/spsu2_kappa+eps-sign
      c++sym_spsu2/spsu2_t-complex c++sym_spsu2/spsu2_kappa+eps+t-complex1 c++sym_spsu2/spsu2_kappa+eps+t-complex2)
  if(SYM_ALL)
    list(APPEND manual_pairing_fixtures c++sym_conventions/conv_pairing_kappa_SPU1 c++sym_conventions/conv_pairing_kappa_SPSU2)
  endif()
  foreach(fixture IN LISTS manual_pairing_fixtures)
    set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
    get_filename_component(name ${fixture} NAME)
    set(workdir ${CMAKE_CURRENT_BINARY_DIR}/nrginit_cpp_${name})
    file(MAKE_DIRECTORY ${workdir})
    add_test(NAME nrginit_cpp_${name}
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/manual-pairing ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++>
      WORKING_DIRECTORY ${workdir})
    set_tests_properties(nrginit_cpp_${name} PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}" LABELS nrginit-cpp)
  endforeach()
endif()

add_test(NAME nrginit_cpp_bandrescale
  COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/bandrescale.pl $<TARGET_FILE:nrginit++> $<TARGET_FILE:adapt>
          $<TARGET_FILE:nrgchain> $<TARGET_FILE:instantiate> $<BOOL:${SYM_MORE}>)
add_test(NAME nrginit_cpp_template_hybridization
  COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/template-hybridization ${PROJECT_SOURCE_DIR} $<TARGET_FILE:nrginit++>
          $<TARGET_FILE:instantiate> $<TARGET_FILE:adapt>)
add_test(NAME nrginit_cpp_total_observables
  COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/total-observables.pl $<TARGET_FILE:nrginit++> $<BOOL:${SYM_MORE}>)
add_test(NAME nrginit_cpp_settings_diagnostics
  COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/settings-diagnostics.pl $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg> $<BOOL:${SYM_MORE}>)
add_test(NAME nrginit_cpp_operator_definitions
  COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/operator-definitions.pl $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg> $<BOOL:${SYM_MORE}>
    $<BOOL:${SYM_ALL}>)
set_tests_properties(nrginit_cpp_bandrescale nrginit_cpp_operator_definitions nrginit_cpp_settings_diagnostics nrginit_cpp_template_hybridization nrginit_cpp_total_observables PROPERTIES LABELS nrginit-cpp ENVIRONMENT "${TEST_BUILD_ENV}")

if(SYM_MORE)
  add_test(NAME nrginit_cpp_sp2k_couplings
    COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/sp2k-couplings.pl $<TARGET_FILE:nrginit++> $<TARGET_FILE:instantiate>)
  add_test(NAME nrginit_cpp_floquet_period
    COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/floquet-period.pl $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg>)
  set_tests_properties(nrginit_cpp_sp2k_couplings nrginit_cpp_floquet_period PROPERTIES LABELS nrginit-cpp ENVIRONMENT "${TEST_BUILD_ENV}")
  add_test(NAME nrginit_cpp_chain_file_seed
    COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/chain-file-seed.pl $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg>)
  set_tests_properties(nrginit_cpp_chain_file_seed PROPERTIES LABELS nrginit-cpp
    ENVIRONMENT "${TEST_BUILD_ENV};MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1")
endif()

if(SYM_ALL)
  foreach(fixture IN ITEMS conv_rungs_2ch_QS conv_rungs_2ch_QSZ conv_rungs_2ch_QSZpol conv_rungs_spinflip_2ch_B conv_rungs_spinflip_2ch_Bflip
      conv_rungs_u0_2ch_aa conv_rungs_u0_2ch_ab conv_rungs_u0_2ch_bb)
    set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/${fixture})
    set(workdir ${CMAKE_CURRENT_BINARY_DIR}/nrginit_cpp_${fixture})
    file(MAKE_DIRECTORY ${workdir})
    file(GLOB coefficients RELATIVE ${source} ${source}/xi*.dat ${source}/zeta*.dat)
    foreach(input IN ITEMS param model.m ${coefficients})
      configure_file(${source}/${input} ${workdir}/${input} COPYONLY)
    endforeach()
    add_test(NAME nrginit_cpp_${fixture}
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/data
      WORKING_DIRECTORY ${workdir})
    set_tests_properties(nrginit_cpp_${fixture} PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}" LABELS nrginit-cpp)
  endforeach()
endif()

if(SYM_ALL AND CHAIN_TEST_BACKENDS)
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
    set(tri ${backend})
    if(backend STREQUAL "legacy")
      set(tri old)
    endif()
    add_test(NAME nrginit_cpp_qsztz_one_step_${backend}
      COMMAND "${Python3_EXECUTABLE}" -B ${PROJECT_SOURCE_DIR}/test/nrginit/qsztz_one_step.py
              --native $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg> ${tri})
    set_tests_properties(nrginit_cpp_qsztz_one_step_${backend} PROPERTIES
      TIMEOUT 180 LABELS "nrginit-cpp;chain-${backend}"
      ENVIRONMENT "${TEST_BUILD_ENV};MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1")
  endforeach()
elseif(SYM_MORE AND CHAIN_TEST_BACKENDS)
  # The short SDS oracle uses only the Python standard library. Do not require
  # Python when building the reduced symmetry suite without that interpreter.
  find_package(Python3 QUIET COMPONENTS Interpreter)
endif()

set(seed_fixtures
    nrginit0_minimal nrginit3_QS_ops nrginit4_QS_ops_more nrginit5_QSZ_ops nrginit14_QS nrginit17_QSZ
    nrginit38_data_has nrginit40_polarized nrginit42_discY nrginit43_discC nrginit44_bandrescale
    nrginit45_Ninit=1 nrginit45_Ninit=2 nrginit46_extra nrginit106_flat_with_bulk_field legacy_parser)
set(cluster_fixtures test28_Ninit1 test29_Ninit2)
set(operator_seed_fixtures nrginit11_calcopq_d3)
if(SYM_MORE)
  list(APPEND operator_seed_fixtures nrginit9_calcopq_d1 nrginit10_calcopq_d2 nrginit12_calcopq_d4 nrginit37_calcopq_d6)
endif()
if(SYM_ALL)
  list(APPEND operator_seed_fixtures nrginit13_calcopq_d5)
endif()
set(two_channel_model_fixtures
    c++sym_conventions/conv_iso_2ch_QS c++sym_conventions/conv_isosz_2ch_QSZ
    c++sym_conventions/conv_iso2_2ch_QS c++sym_conventions/conv_iso2lr_2ch_QS
    c++sym_conventions/conv_lr_2ch_QS c++sym_conventions/conv_lr_field_2ch_QSZ)
if(SYM_MORE)
  list(APPEND two_channel_model_fixtures c++sym_conventions/conv_iso2lr_2ch_ISO2 c++sym_all/legacy_iso2)
endif()
set(solver_fixtures
    test0_minimal test0_clean test1_qs_Nmax=5 test2_algorithms test4_disc_c test5_disc_y test7_z
    legacy_matsubara_test1-qs legacy_total_energy_SIAM legacy_Himp test201_dmnrg_spec test205_flat_with_bulk_field
    test207_nosubsteps_minimal test207_substeps_minimal test208_absolute_minimal
    test209_absolute_truncation test210_absolute_substeps
    legacy_substeps_one_siam_std legacy_substeps_one_siam_ss ${cluster_fixtures}
    test8_keep test9_keepenergy test10_keepmin test11_T test13_strategy_all test14_strategy_kept
    test15_safeguard test16_safeguardmax test17_dumpannotated test18_dumpscaled test19_dumpabs test20_dumpgroups
    test23_DMNRG test24_NN1 test25_NN2avg test26_NN2even test27_NN2odd test27_bins
    test55_gt_ls test56_dsyevr test58_dsyev test67_fixeps legacy_fdmexpv2 legacy_fdmexpv3
    # Short chains, discretization, and energy scales.
    test0_minimal_Nmax1 test0_minimal_Nmax1_td test0_minimal_Nmax2 test0_minimal_Nmax2_td
    test0_minimal_Nmax3 test0_minimal_Nmax3_td test1_qs_Nmax=10 test24_NN1_Nmax=10 test24_NN1_Nmax=11
    test12_Nmax test1_qs_Nmax=100
    test3_disc_z test6_Lambda test31_flat_band legacy_discretization_d1 legacy_simple test200_data_has
    # Solver algorithms and spectral broadening.
    test2_algorithms_cfs test2_algorithms_cfsgtls test2_algorithms_dmnrg test2_algorithms_fdm
    test2_algorithms_fdmexpv test2_algorithms_fdmgtls test2_algorithms_finite test2_algorithms_fdmmats
    test2_algorithms_finitemats test21_mats test65_algorithms_mats test66_fdmexpvn test211_absolute_fdm
    test_cfs_only test_dmnrg_only test_fdm_only test_nrg_only
    test35_betabar test36_broaden_max test37_broaden_min test38_broaden_ratio test39_alpha
    # Diagonalization, truncation, and physical-output contracts.
    test56_dsyevd test57_diagratio test60_discard_immediately test61_discard_trim test62_dumpenergies
    test63_dumpsubspaces test64_emax test68_grouptol test69_specgt
    test70_lastall=false test71_lastall=true test72_lastalloverride=false test73_lastalloverride=true
    test74_dumpEscale test75_reportdiagonal test212_project_trivial test213_project_evenQ test220_hdf5 test221_hdf5_dm)

set(dmft_fixtures
    c++/legacy_discretization_d1dmft c++/legacy_discretization_dmft_asym_qs c++/legacy_discretization_ferromagnetic1
    c++sym_conventions/conv_3ch_QS c++sym_conventions/conv_3ch_QSZ
    c++sym_conventions/conv_unpolarized_1ch_QS c++sym_conventions/conv_substeps_2ch_QS c++sym_conventions/conv_substeps_2ch_QSZ
    c++sym_conventions/conv_polarized_1ch_QSZ c++sym_conventions/conv_polarized_2ch_QSZ
    c++sym_conventions/conv_polarized_symmetric_1ch_QSZ)
set(dmft_local_models
    c++sym_conventions/conv_polarized_substeps_2ch_QSZ c++sym_conventions/conv_polarized_substeps_2ch_QSZref)
if(SYM_MORE)
  list(APPEND dmft_fixtures c++sym_conventions/conv_3ch_SPU1 c++sym_conventions/conv_polarized_1ch_SPU1
       c++sym_conventions/conv_substeps_2ch_SPU1 c++sym_conventions/conv_substeps_2ch_SPSU2
       c++sym_conventions/conv_substeps_sc_2ch_SPU1 c++sym_conventions/conv_substeps_sc_2ch_SPSU2)
  list(APPEND dmft_local_models c++sym_conventions/conv_polarized_substeps_2ch_SPU1)
endif()
if(SYM_ALL)
  list(APPEND dmft_fixtures c++sym_all/legacy_discretization_dmft_asym_U1-polarized
       c++sym_conventions/conv_3ch_P c++sym_conventions/conv_3ch_U1 c++sym_conventions/conv_3ch_QSZ4 c++sym_conventions/conv_3ch_SPZ4
       c++sym_conventions/conv_unpolarized_1ch_P c++sym_conventions/conv_polarized_symmetric_1ch_NONE
       c++sym_conventions/conv_polarized_symmetric_1ch_P
       c++sym_conventions/conv_polarized_1ch_NONE c++sym_conventions/conv_polarized_1ch_P c++sym_conventions/conv_polarized_1ch_U1
       c++sym_conventions/conv_polarized_1ch_QSZ4 c++sym_conventions/conv_polarized_1ch_SPZ4
       c++sym_conventions/conv_polarized_2ch_NONE c++sym_conventions/conv_polarized_2ch_P c++sym_conventions/conv_polarized_2ch_PP
       c++sym_conventions/conv_polarized_2ch_U1 c++sym_conventions/conv_polarized_2ch_QSZ4
       c++sym_conventions/conv_substeps_2ch_NONE c++sym_conventions/conv_substeps_2ch_P c++sym_conventions/conv_substeps_2ch_U1
       c++sym_conventions/conv_substeps_2ch_QSZ4 c++sym_conventions/conv_substeps_2ch_SPZ4)
  list(APPEND dmft_local_models
       c++sym_conventions/conv_polarized_substeps_2ch_NONE c++sym_conventions/conv_polarized_substeps_2ch_P
       c++sym_conventions/conv_polarized_substeps_2ch_U1 c++sym_conventions/conv_polarized_substeps_2ch_QSZ4
       c++sym_conventions/conv_polarized_substeps_2ch_SPZ4)
endif()

set(phase_fixtures complex_siam)
if(SYM_MORE)
  list(APPEND phase_fixtures 1ch_phi0.25 complex_phi_small zheevr1)
  set(complex_pairing_fixtures
      c++sym_conventions/conv_pairing_1ch_SPU1 c++sym_conventions/conv_pairing_1ch_SPSU2
      c++sym_conventions/conv_pairing_2ch_SPU1 c++sym_conventions/conv_pairing_2ch_SPSU2
      c++sym_conventions/conv_pairing_2ch_equal_SPSU2 c++sym_conventions/conv_pairing_3ch_SPU1
      c++sym_conventions/conv_pairing_3ch_SPSU2 c++sym_spsu2/spsu2_delta2-complex)
endif()
if(SYM_ALL)
  list(APPEND complex_pairing_fixtures
       c++sym_conventions/conv_pairing_1ch_NONE c++sym_conventions/conv_pairing_1ch_P c++sym_conventions/conv_pairing_1ch_SPZ4
       c++sym_conventions/conv_pairing_2ch_NONE c++sym_conventions/conv_pairing_2ch_P c++sym_conventions/conv_pairing_2ch_PP
       c++sym_conventions/conv_pairing_2ch_SPZ4 c++sym_conventions/conv_pairing_3ch_SPZ4
       c++sym_conventions/conv_pairing_2ch_equal_SPSU2LR c++sym_conventions/conv_pairing_2ch_equal_SPU1LR)
endif()

set(kondo_seed_fixtures legacy_model_kondo_qs legacy_model_kondo_qsz)
set(kondo_solver_fixtures c++/legacy_chit1 c++sym_basic/legacy_qsz_kondo
    c++/legacy_one_jkondonew c++/legacy_one_jkondonew_substeps c++sym_basic/legacy_qsz3)
if(SYM_MORE)
  list(APPEND kondo_seed_fixtures legacy_model_kondo_spsu2 legacy_model_kondo_spu1)
  list(APPEND kondo_solver_fixtures c++sym_more/legacy_iso_iso2 c++sym_more/legacy_iso_iso3 c++sym_more/legacy_O_fxx)
endif()
if(SYM_ALL)
  list(APPEND kondo_solver_fixtures c++sym_all/legacy_isosz_isosz2 c++sym_all/test310_QS_ref c++sym_all/test311_ISOLR
       c++sym_all/legacy_qs_nrg3ch c++sym_all/legacy_iso2_kondo1)
endif()

foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
  if(SYM_MORE)
    add_test(NAME nrginit_cpp_iso_spin_${backend}
      COMMAND "${Python3_EXECUTABLE}" -B ${CMAKE_CURRENT_SOURCE_DIR}/iso_spin.py
              $<TARGET_FILE:nrginit++> $<TARGET_FILE:nrg> ${backend} $<BOOL:${SYM_ALL}>)
    set_tests_properties(nrginit_cpp_iso_spin_${backend} PROPERTIES
      TIMEOUT 180 LABELS "nrginit-cpp;conventions;chain-${backend}"
      ENVIRONMENT "${TEST_BUILD_ENV};MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1")
  endif()
  add_test(NAME nrginit_cpp_boolean_options_${backend}
    COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/boolean-options.pl $<TARGET_FILE:nrginit++> ${backend})
  set_tests_properties(nrginit_cpp_boolean_options_${backend} PROPERTIES
    LABELS "nrginit-cpp;chain-${backend}" ENVIRONMENT "${TEST_BUILD_ENV}")
  add_test(NAME nrginit_cpp_chain_dispatch_${backend}
    COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/chain-dispatch.pl $<TARGET_FILE:nrginit++> ${backend})
  set_tests_properties(nrginit_cpp_chain_dispatch_${backend} PROPERTIES
    LABELS "nrginit-cpp;chain-${backend}" ENVIRONMENT "${TEST_BUILD_ENV}")
  add_test(NAME nrginit_cpp_chain_serialization_${backend}
    COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/chain-serialization.pl $<TARGET_FILE:nrginit++> ${backend})
  set_tests_properties(nrginit_cpp_chain_serialization_${backend} PROPERTIES
    LABELS "nrginit-cpp;chain-${backend}" ENVIRONMENT "${TEST_BUILD_ENV}")
  add_test(NAME nrginit_cpp_dmft_empty_${backend}
    COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/dmft-empty.pl $<TARGET_FILE:nrginit++> ${backend})
  set_tests_properties(nrginit_cpp_dmft_empty_${backend} PROPERTIES
    LABELS "nrginit-cpp;chain-${backend}" ENVIRONMENT "${TEST_BUILD_ENV}")
  add_test(NAME nrginit_cpp_hardgap_mapping_${backend}
    COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hardgap-mapping.pl $<TARGET_FILE:nrginit++> ${backend})
  set_tests_properties(nrginit_cpp_hardgap_mapping_${backend} PROPERTIES
    LABELS "nrginit-cpp;chain-${backend}" ENVIRONMENT "${TEST_BUILD_ENV}")
  add_test(NAME nrginit_cpp_asymode_channels_${backend}
    COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/asymode-channels.pl $<TARGET_FILE:nrginit++> ${backend}
            ${PROJECT_SOURCE_DIR}/test/c++/test46_adapt)
  set_tests_properties(nrginit_cpp_asymode_channels_${backend} PROPERTIES
    LABELS "nrginit-cpp;chain-${backend}" ENVIRONMENT "${TEST_BUILD_ENV}")
  foreach(name IN ITEMS test_resume test_resume_fdm test_resume_generation)
    set(source ${PROJECT_SOURCE_DIR}/test/c++/${name})
    set(script ${PROJECT_SOURCE_DIR}/test/c++/resume_test)
    if(name STREQUAL "test_resume")
      set(seed_param ${PROJECT_SOURCE_DIR}/test/c++/test0_minimal_Nmax3/param)
      set(arguments 2)
    elseif(name STREQUAL "test_resume_fdm")
      set(seed_param ${PROJECT_SOURCE_DIR}/test/c++/test_fdm_only/param)
      set(arguments 3 density)
    else()
      set(source ${PROJECT_SOURCE_DIR}/test/c++/test2_algorithms_dmnrg)
      set(seed_param ${source}/param)
      set(script ${PROJECT_SOURCE_DIR}/test/c++/resume_generation_test)
      unset(arguments)
    endif()
    add_chain_test(nrginit_cpp_${name} ${backend} MODE runtime SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/checkpoint-seed ${PROJECT_SOURCE_DIR} $<TARGET_FILE:nrginit++> ${seed_param}
                   bash ${script} $<TARGET_FILE:nrg> ${arguments}
      LABELS nrginit-cpp)
  endforeach()
  set(source ${PROJECT_SOURCE_DIR}/test/c++/test47_nrgchain)
  add_chain_test(nrginit_cpp_test47_nrgchain_prepare ${backend} MODE tool SOURCE ${source} INPUTS param Delta.dat
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++>
                 adapt-manual-solve ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/data
    LABELS nrginit-cpp chain-preparation)
  foreach(fixture IN ITEMS test49_template1 test51_template2 test53_template3)
    set(source ${PROJECT_SOURCE_DIR}/test/c++/${fixture})
    add_chain_test(nrginit_cpp_${fixture}_prepare ${backend} MODE tool SOURCE ${source} INPUTS param Delta.dat
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++>
                   adapt-manual-template-solve $<TARGET_FILE:instantiate>
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/data
      LABELS nrginit-cpp chain-preparation)
  endforeach()
  if(NRG_MPI)
    set(source ${PROJECT_SOURCE_DIR}/test/c++/mpitest1_qs)
    add_chain_test(nrginit_cpp_mpitest1_qs ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> mpi-solve
              ${MPIEXEC_EXECUTABLE} ${MPIEXEC_PREFLAGS} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nrg> ${MPIEXEC_POSTFLAGS}
      LABELS nrginit-cpp)
    set_tests_properties(nrginit_cpp_mpitest1_qs_${backend} PROPERTIES PROCESSORS 2)
  endif()
  if(SYM_MORE)
    if(Python3_Interpreter_FOUND)
      set(source ${PROJECT_SOURCE_DIR}/test/test_long/supercurrent_SDS_physical)
      set(sds_checks physical)
      list(GET CHAIN_TEST_BACKENDS 0 first_backend)
      if(backend STREQUAL first_backend) # Input validation is independent of normal-chain reconstruction.
        list(APPEND sds_checks gap_inputs)
      endif()
      foreach(frontend IN ITEMS nrginit_cpp nrginit)
        set(sds_labels chain-generation)
        if(frontend STREQUAL "nrginit_cpp")
          set(sds_init $<TARGET_FILE:nrginit++>)
          list(APPEND sds_labels nrginit-cpp)
        elseif(Mathematica_FOUND AND SYM_ALL)
          set(sds_init ${PROJECT_SOURCE_DIR}/test/nrginit/run "${Mathematica_KERNEL_EXECUTABLE}")
        else()
          continue()
        endif()
        foreach(check IN LISTS sds_checks)
          add_chain_test(${frontend}_SDS_${check} ${backend} MODE initializer SOURCE ${source} INPUTS param model.m modeloperators.m
            COMMAND "${Python3_EXECUTABLE}" -B ${source}/check.py ${check} $<TARGET_FILE:nrg> ${sds_init}
            LABELS ${sds_labels})
        endforeach()
      endforeach()
    endif()
    add_test(NAME nrginit_cpp_floquet_modes_${backend}
      COMMAND ${PERL_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/floquet-modes.pl $<TARGET_FILE:nrginit++> ${backend})
    set_tests_properties(nrginit_cpp_floquet_modes_${backend}
      PROPERTIES ENVIRONMENT "${TEST_BUILD_ENV}" LABELS "nrginit-cpp;chain-${backend}")
    set(source ${PROJECT_SOURCE_DIR}/test/nrginit+nrgrun/floquet_spu1)
    add_chain_test(nrginit_cpp_floquet_spu1 ${backend} MODE initializer SOURCE ${source}
      INPUTS param model.m hook_basis.m modeloperators.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1 ${source}/data
      LABELS nrginit-cpp)
    foreach(name IN ITEMS floquet_spu1_runtime floquet_spu1_runtime_complex)
      set(source ${PROJECT_SOURCE_DIR}/test/c++/${name})
      set(representation real)
      if(name MATCHES "_complex$")
        set(representation complex)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE runtime SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/floquet-runtime ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR}
                     ${source} $<TARGET_FILE:nrginit++> ${representation}
        LABELS nrginit-cpp)
    endforeach()
    set(source ${PROJECT_SOURCE_DIR}/test/templates/template49_ref)
    add_chain_test(nrginit_cpp_template49_ref ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
      LABELS nrginit-cpp)
    foreach(input IN ITEMS model.m modeloperators.m)
      configure_file(${PROJECT_SOURCE_DIR}/test/templates/template50_template/${input}
                     nrginit_cpp_template49_ref_${backend}/${input} COPYONLY)
    endforeach()
  endif()
  foreach(name IN LISTS kondo_seed_fixtures)
    set(source ${PROJECT_SOURCE_DIR}/test/nrginit/${name})
    set(sector_fields 2)
    if(name MATCHES "_sp(su2|u1)$")
      set(sector_fields 1)
    endif()
    add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/ref/data
      LABELS nrginit-cpp)
  endforeach()
  set(source ${PROJECT_SOURCE_DIR}/test/nrginit/legacy_model_twokondo1)
  add_chain_test(nrginit_cpp_legacy_model_twokondo1 ${backend} MODE initializer SOURCE ${source} INPUTS param
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
            ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/ref/data
    LABELS nrginit-cpp)
  foreach(fixture IN LISTS kondo_solver_fixtures)
    get_filename_component(name ${fixture} NAME)
    set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
    set(inputs param)
    set(compare_options --sector-fields 2)
    if(name STREQUAL "legacy_chit1")
      list(APPEND inputs modeloperators.m)
    endif()
    if(name STREQUAL "test311_ISOLR")
      set(compare_options --sector-fields 3)
    elseif(name STREQUAL "legacy_qsz3")
      # The lowest nonzero splitting is 1.70e-8 in the archive's scaled energies.
      list(APPEND compare_options --eigenspace-width 2e-8)
    endif()
    add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl ${compare_options} ${source}/data
      LABELS nrginit-cpp)
  endforeach()
  set(source ${PROJECT_SOURCE_DIR}/test/c++/legacy_sigma_trick_kondo)
  add_chain_test(nrginit_cpp_legacy_sigma_trick_kondo ${backend} MODE initializer SOURCE ${source} INPUTS param aniso.m
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
            ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/data
    LABELS nrginit-cpp)
  set(source ${PROJECT_SOURCE_DIR}/test/c++/legacy_sigma_trick_siam_qs)
  add_chain_test(nrginit_cpp_legacy_sigma_trick_siam_qs ${backend} MODE initializer SOURCE ${source} INPUTS param
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
            ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/data
    LABELS nrginit-cpp)
  set(source ${PROJECT_SOURCE_DIR}/test/c++sym_basic/legacy_qsz2)
  add_chain_test(nrginit_cpp_legacy_qsz2 ${backend} MODE initializer SOURCE ${source} INPUTS param
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
    LABELS nrginit-cpp)
  set(source ${PROJECT_SOURCE_DIR}/test/c++sym_more/test503_QS_ref)
  add_chain_test(nrginit_cpp_test503_QS_ref ${backend} MODE initializer SOURCE ${source} INPUTS param
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
    LABELS nrginit-cpp)
  if(SYM_ALL)
    foreach(name IN ITEMS legacy_conductance_qs legacy_conductance_qsz legacy_conductance_spu1 legacy_conductance_i1_1)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_all/${name})
      set(inputs param)
      if(name STREQUAL "legacy_conductance_qsz")
        list(APPEND inputs modeloperators.m)
      endif()
      set(sector_fields 2)
      if(name STREQUAL "legacy_conductance_spu1")
        set(sector_fields 1)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    set(source ${PROJECT_SOURCE_DIR}/test/c++sym_all/legacy_sl3)
    add_chain_test(nrginit_cpp_legacy_sl3 ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 3 ${source}/data
      LABELS nrginit-cpp)
    foreach(symmetry IN ITEMS QS SPSU2)
      set(name legacy_globalop_Q1Q2-${symmetry})
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_all/${name})
      set(compare_options --sector-fields 2)
      if(symmetry STREQUAL "SPSU2")
        # The small pairing gap spreads the nearly degenerate groups by up to 3.697e-6.
        set(compare_options --sector-fields 1 --eigenspace-width 3.7e-6)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param modeloperators.m
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl ${compare_options} ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    set(cartesian_field_fixtures complex/complex_U1_x complex/complex_U1_y)
    if(TEST_LONG)
      list(APPEND cartesian_field_fixtures test_long/complex_SU2_x test_long/complex_SU2_y
           test_long/complex_SU2_z test_long/complex_SU2_xyz)
    endif()
    foreach(fixture IN LISTS cartesian_field_fixtures)
      set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
      get_filename_component(name ${fixture} NAME)
      set(inputs param)
      if(name STREQUAL "complex_SU2_xyz")
        list(APPEND inputs modeloperators.m)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> complex-solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1 ${source}/data
        LABELS nrginit-cpp nrginit-cpp-complex)
    endforeach()
    foreach(name IN ITEMS test401QS_model=ONE test401QSZ_model=ONE test401DBLQSZ_model=ONE legacy_spsu1lr3)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_all/${name})
      set(sector_fields 2)
      if(name MATCHES "DBLQSZ")
        set(sector_fields 3)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS legacy_su2_su2_3 legacy_su2_su2_4)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_all/${name})
      # The transverse field spreads each nearly degenerate triplet by up to 3.59e-6 in the seed's units.
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1
                --eigenspace-width 3.6e-6 ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS legacy_dblsu2_2 legacy_dblisosz2)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_all/${name})
      set(sector_fields 2)
      if(name STREQUAL "legacy_dblisosz2")
        set(sector_fields 3)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    if(TEST_LONG)
      foreach(name IN ITEMS test511_SPSU2_gap_more legacy_spsu23 legacy_spsu25)
        set(source ${PROJECT_SOURCE_DIR}/test/test_long/${name})
        add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
          COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
          LABELS nrginit-cpp)
      endforeach()
      foreach(name IN ITEMS zero_none zero_p)
        set(source ${PROJECT_SOURCE_DIR}/test/models_long/${name})
        add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
          COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                  ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1 ${source}/data.ref
          LABELS nrginit-cpp)
      endforeach()
      set(source ${PROJECT_SOURCE_DIR}/test/test_long/legacy_p_p2)
      add_chain_test(nrginit_cpp_legacy_p_p2 ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1 ${source}/data
        LABELS nrginit-cpp)
      foreach(name IN ITEMS legacy_isosz_isosz1 legacy_globalop_SZtot1 complex1 test304_PP_more legacy_majorana legacy_qs_qs4ch-1)
        set(source ${PROJECT_SOURCE_DIR}/test/test_long/${name})
        set(inputs param)
        set(mode solve)
        set(sector_fields 2)
        set(labels nrginit-cpp)
        if(name STREQUAL "legacy_globalop_SZtot1")
          list(APPEND inputs modeloperators.m)
        elseif(name STREQUAL "complex1")
          list(APPEND inputs aniso.m modeloperators.m)
          set(mode complex-solve)
          set(sector_fields 1)
          list(APPEND labels nrginit-cpp-complex)
        elseif(name STREQUAL "test304_PP_more")
          list(APPEND inputs kondo.m)
        elseif(name STREQUAL "legacy_majorana")
          list(APPEND inputs model.m)
          set(sector_fields 1)
        elseif(name STREQUAL "legacy_qs_qs4ch-1")
          list(APPEND inputs nul.m)
        endif()
        add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
          COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> ${mode}
                  ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/data
          LABELS ${labels})
      endforeach()
      foreach(name IN ITEMS supercurrent_SDS_0.3Pi supercurrent_SDS_0.5Pi)
        set(source ${PROJECT_SOURCE_DIR}/test/test_long/${name})
        add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
          COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                  ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1 ${source}/data
          LABELS nrginit-cpp)
      endforeach()
    endif()
    foreach(name IN ITEMS conv_aniso_1ch_QSZ4 conv_aniso_1ch_U1 conv_aniso_sc_1ch_P conv_aniso_sc_1ch_SPZ4)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/${name})
      set(sector_fields 1)
      if(name STREQUAL "conv_aniso_1ch_QSZ4")
        set(sector_fields 2)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS legacy_aniso-xz legacy_su2_aniso3 legacy_chit_none-xyz-Bx
        legacy_chit_su2-xyz-B0 legacy_chit_su2-xyz-Bx legacy_chit_su2-xyz-By legacy_chit_su2-xyz-Bz legacy_chit_su2-xyz-Bxyz)
      set(source ${PROJECT_SOURCE_DIR}/test/complex/${name})
      set(inputs param modeloperators.m)
      if(name STREQUAL "legacy_aniso-xz" OR name STREQUAL "legacy_su2_aniso3")
        list(APPEND inputs aniso.m)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> complex-solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1 ${source}/data
        LABELS nrginit-cpp nrginit-cpp-complex)
    endforeach()
  endif()
  foreach(name IN LISTS phase_fixtures)
    set(source ${PROJECT_SOURCE_DIR}/test/complex/${name})
    add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param siamphase.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
      LABELS nrginit-cpp nrginit-cpp-complex)
  endforeach()
  foreach(fixture IN LISTS complex_pairing_fixtures)
    set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
    get_filename_component(name ${fixture} NAME)
    add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
      LABELS nrginit-cpp nrginit-cpp-complex)
  endforeach()
  set(source ${PROJECT_SOURCE_DIR}/test/complex/complex_siam)
  add_chain_test(nrginit_cpp_complex_siam_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param siamphase.m
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
    LABELS nrginit-cpp nrginit-cpp-complex)
  if(SYM_MORE)
    set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/conv_pairing_2ch_SPSU2)
    add_chain_test(nrginit_cpp_conv_pairing_2ch_SPSU2_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
      LABELS nrginit-cpp nrginit-cpp-complex)
  endif()
  foreach(fixture IN ITEMS legacy_discretization_d1cos test30_cosine_band)
    set(source ${PROJECT_SOURCE_DIR}/test/c++/${fixture})
    add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/data
      LABELS nrginit-cpp)
    add_chain_test(nrginit_cpp_${fixture}_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
      LABELS nrginit-cpp)
  endforeach()
  foreach(fixture IN LISTS dmft_fixtures dmft_local_models)
    set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
    get_filename_component(name ${fixture} NAME)
    set(inputs param)
    if(fixture IN_LIST dmft_local_models)
      list(APPEND inputs m2.m)
    endif()
    set(mode solve)
    if(name MATCHES "^legacy_discretization_(dmft_asym|ferromagnetic1)")
      set(mode deferred-solve)
    endif()
    add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> ${mode}
      LABELS nrginit-cpp nrginit-cpp-dmft)
  endforeach()
  foreach(name IN ITEMS conv_3ch_QSZ conv_polarized_2ch_QSZ)
    set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/${name})
    add_chain_test(nrginit_cpp_${name}_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
      LABELS nrginit-cpp nrginit-cpp-dmft)
  endforeach()
  foreach(fixture IN LISTS seed_fixtures)
    set(source ${PROJECT_SOURCE_DIR}/test/nrginit/${fixture})
    add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
      LABELS nrginit-cpp)
  endforeach()
  foreach(fixture IN LISTS operator_seed_fixtures)
    set(source ${PROJECT_SOURCE_DIR}/test/nrginit/${fixture})
    set(inputs param)
    set(sector_fields 1)
    if(fixture MATCHES "^nrginit1[01]_calcopq_")
      list(APPEND inputs SIAM.m)
    elseif(fixture STREQUAL "nrginit12_calcopq_d4")
      list(APPEND inputs DQD.m)
    endif()
    if(fixture STREQUAL "nrginit11_calcopq_d3")
      set(sector_fields 2)
    endif()
    add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/ref/data
      LABELS nrginit-cpp)
  endforeach()
  foreach(fixture IN ITEMS nrginit100_SIDE nrginit101_SIDE_MAGFIELD nrginit102_ZERO nrginit103_ZERO_COUPLED)
    set(source ${PROJECT_SOURCE_DIR}/test/nrginit/${fixture})
    add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
                   ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/ref/data
      LABELS nrginit-cpp)
  endforeach()
  set(source ${PROJECT_SOURCE_DIR}/test/nrginit/nrginit43_discC)
  add_chain_test(nrginit_cpp_nrginit43_discC_twist ${backend} MODE initializer SOURCE ${source} INPUTS param
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/campo-star $<TARGET_FILE:nrginit++>
    LABELS nrginit-cpp)
  foreach(fixture IN ITEMS nrginit2_generate_template nrginit47_GENERATE_TEMPLATE)
    set(source ${PROJECT_SOURCE_DIR}/test/nrginit/${fixture})
    unset(physical_reference)
    if(NOT fixture STREQUAL "nrginit2_generate_template")
      set(physical_reference ${PROJECT_SOURCE_DIR}/test/c++/test0_minimal)
    endif()
    add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/template ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source}
                   $<TARGET_FILE:nrginit++> $<TARGET_FILE:instantiate> ${physical_reference}
      LABELS nrginit-cpp)
  endforeach()
  foreach(fixture IN LISTS solver_fixtures)
    set(source ${PROJECT_SOURCE_DIR}/test/c++/${fixture})
    add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
      LABELS nrginit-cpp)
  endforeach()
  set(source ${PROJECT_SOURCE_DIR}/test/c++/test1_qs)
  add_chain_test(nrginit_cpp_test1_qs ${backend} MODE initializer SOURCE ${source} INPUTS param
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
            ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/data
    LABELS nrginit-cpp)
  set(source ${PROJECT_SOURCE_DIR}/test/c++sym_all/test320_QS_ref)
  add_chain_test(nrginit_cpp_test320_QS_ref ${backend} MODE initializer SOURCE ${source} INPUTS param
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
            ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/data
    LABELS nrginit-cpp)
  foreach(fixture IN ITEMS regr2defaults regr2lastall_false regr2lastall_false-calc_rho_after regr2lastall_true)
    set(source ${PROJECT_SOURCE_DIR}/test/c++/${fixture})
    add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source} INPUTS param model.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
      LABELS nrginit-cpp)
  endforeach()
  foreach(fixture IN ITEMS test32_arbitrary_DOS test46_adapt test48_adapt_tri=old test50_ref1 test52_ref2 test54_ref3)
    set(source ${PROJECT_SOURCE_DIR}/test/c++/${fixture})
    set(mode solve)
    if(fixture STREQUAL "test46_adapt")
      set(mode deferred-solve)
    endif()
    add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source}
      INPUTS param Delta.dat FSOL.dat FSOLNEG.dat
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> ${mode}
      LABELS nrginit-cpp)
  endforeach()
  # The band of test33_Delta and test34_bandrescale with the tables of the integral method. The archived tables of these
  # fixtures have negative representative energies and are refused. The references were calculated from the Mathematica seed.
  foreach(fixture IN ITEMS asymode_step asymode_step_bandrescale)
    set(source ${CMAKE_CURRENT_SOURCE_DIR}/${fixture})
    add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source} INPUTS param Delta.dat
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> adapt-solve
      LABELS nrginit-cpp chain-preparation)
    add_chain_test(nrginit_cpp_${fixture}_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param Delta.dat
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> adapt-deferred-solve
      LABELS nrginit-cpp chain-preparation)
  endforeach()
  set(source ${PROJECT_SOURCE_DIR}/test/c++/test46_adapt)
  add_chain_test(nrginit_cpp_test46_adapt_regenerate ${backend} MODE initializer SOURCE ${source} INPUTS param Delta.dat
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> adapt-deferred-solve
    LABELS nrginit-cpp chain-preparation)
  foreach(fixture IN ITEMS test48_adapt_tri=old test50_ref1 test52_ref2 test54_ref3)
    set(source ${PROJECT_SOURCE_DIR}/test/c++/${fixture})
    add_chain_test(nrginit_cpp_${fixture}_prepare ${backend} MODE initializer SOURCE ${source} INPUTS param Delta.dat
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> adapt-solve
      LABELS nrginit-cpp chain-preparation)
  endforeach()
  foreach(fixture IN ITEMS c++/test28_Ninit1 c++/test29_Ninit2 c++/legacy_substeps_one_siam_ss c++sym_basic/test77_QSZ_polarized3
      c++/test40_tri c++/test41_tri_mMAX40 c++/legacy_spectral_gtls-qsz-T1e-10)
    set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
    get_filename_component(name ${fixture} NAME)
    add_chain_test(nrginit_cpp_${name}_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
      LABELS nrginit-cpp)
  endforeach()
  foreach(fixture IN ITEMS c++sym_basic/legacy_qs_nrg1 c++sym_basic/legacy_qs_nrg1-tricpp
      c++sym_basic/test74_QSZ c++sym_basic/test75_QSZ_polarized c++sym_basic/test76_QSZ_polarized2 c++sym_basic/test77_QSZ_polarized3
      c++sym_basic/legacy_qsz1 c++sym_basic/legacy_qsz1polarized c++sym_basic/legacy_qsz_anderson
      c++sym_more/test504_QSZ_ref c++sym_conventions/conv_spinresolved_1ch_QSZ
      models/clean_qs models/clean_qsz models/zero_qs models/zero_qsz models/zerot_qs models/zerot_qsz
      c++sym_all/test314_model=ZERO c++sym_all/test314QSZ_model=ZERO c++sym_all/test400QS_model=ONE c++sym_all/test400QSZ_model=ONE)
    set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
    get_filename_component(name ${fixture} NAME)
    add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
      LABELS nrginit-cpp)
  endforeach()
  foreach(name IN ITEMS conv_doublet_3ch_QS conv_isosz_3ch_QSZ conv_spinresolved_3ch_QSZ)
    set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/${name})
    set(inputs param model.m)
    if(name STREQUAL "conv_spinresolved_3ch_QSZ")
      list(APPEND inputs modeloperators.m)
    endif()
    add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
      LABELS nrginit-cpp)
  endforeach()
  foreach(fixture IN ITEMS c++/test1_qs_Nmax=5 c++sym_basic/legacy_qs_nrg1)
    set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
    get_filename_component(name ${fixture} NAME)
    add_chain_test(nrginit_cpp_${name}_template ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source}
                   $<TARGET_FILE:nrginit++> template-solve $<TARGET_FILE:instantiate>
      LABELS nrginit-cpp)
  endforeach()
  foreach(fixture IN LISTS two_channel_model_fixtures)
    set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
    get_filename_component(name ${fixture} NAME)
    set(inputs param model.m)
    if(name STREQUAL "legacy_iso2")
      set(inputs param dqd.m)
    elseif(name MATCHES "^conv_iso2lr_")
      list(APPEND inputs modeloperators.m)
    endif()
    add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
      LABELS nrginit-cpp)
  endforeach()
  foreach(fixture IN ITEMS test42_model_1orb test43_model_2orb test44_model_2orb_U test45_model_2orb_JU)
    set(source ${PROJECT_SOURCE_DIR}/test/c++/${fixture})
    if(fixture STREQUAL "test42_model_1orb")
      set(compare ${PROJECT_SOURCE_DIR}/test/mycomp-ignoresigns.pl)
    else()
      set(compare ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2)
    endif()
    add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source} INPUTS param model.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source}
                   $<TARGET_FILE:nrginit++> solve ${compare} ${source}/data
      LABELS nrginit-cpp)
  endforeach()
  set(anderson_self_energy_fixtures nrginit+nrgrun/test402QSZ_model=2chSIAM)
  if(SYM_ALL AND TEST_LONG)
    list(APPEND anderson_self_energy_fixtures nrginit+nrgrun_long/test402DBLQSZ_model=2chSIAM)
  endif()
  foreach(fixture IN LISTS anderson_self_energy_fixtures)
    set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
    get_filename_component(name ${fixture} NAME)
    add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param model.m modeloperators.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
      LABELS nrginit-cpp)
  endforeach()
  if(SYM_MORE)
    foreach(fixture IN ITEMS phonons1_Nph=5 phonons2_Nph1=1_Nph2=2)
      set(source ${PROJECT_SOURCE_DIR}/test/nrginit+nrgrun/${fixture})
      add_chain_test(nrginit_cpp_${fixture} ${backend} MODE initializer SOURCE ${source} INPUTS param model.m modeloperators.m
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
        LABELS nrginit-cpp)
    endforeach()
    set(source ${PROJECT_SOURCE_DIR}/test/nrginit_spsu2/nrginit_delta1)
    add_chain_test(nrginit_cpp_nrginit_delta1 ${backend} MODE initializer SOURCE ${source} INPUTS param
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1 ${source}/ref/data
      LABELS nrginit-cpp)
    set(source ${PROJECT_SOURCE_DIR}/test/nrginit/nrginit105_bcsgap12)
    add_chain_test(nrginit_cpp_nrginit105_bcsgap12 ${backend} MODE initializer SOURCE ${source} INPUTS param kondo.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1 ${source}/ref/data
      LABELS nrginit-cpp)
    set(source ${PROJECT_SOURCE_DIR}/test/c++sym_more/legacy_chit-SC-spsu2)
    add_chain_test(nrginit_cpp_legacy_chit-SC-spsu2 ${backend} MODE initializer SOURCE ${source} INPUTS param modeloperators.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1 ${source}/data
      LABELS nrginit-cpp)
    add_chain_test(nrginit_cpp_legacy_chit-SC-spsu2_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param modeloperators.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
      LABELS nrginit-cpp)
    foreach(name IN ITEMS legacy_spsu2-3ch-0 legacy_spsu2-3ch-0gap legacy_spsu2-3ch-1 legacy_spsu2-3ch-2 legacy_spsu2-3ch-2gap)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_more/${name})
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param 3orbital.m
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 1 ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(fixture IN ITEMS nrginit/nrginit15_ISO nrginit/nrginit16_ISO2 nrginit/nrginit18_ISOSZ
        nrginit/legacy_siam_z=0.5 nrginit/legacy_siam_z=1)
      set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
      get_filename_component(name ${fixture} NAME)
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 2 ${source}/ref/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(fixture IN ITEMS nrginit/nrginit8_SPU1_ops nrginit/nrginit22_SPU1 nrginit/nrginit34_SPU1_2ch
        nrginit/nrginit7_SPSU2_ops nrginit/nrginit21_SPSU2 nrginit/nrginit35_SPSU2_2ch nrginit/nrginit104_bcsgap
        nrginit_spsu2/nrginit_delta2 nrginit_spsu2/nrginit_spec1 nrginit_spsu2/nrginit_spec2)
      set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
      get_filename_component(name ${fixture} NAME)
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS conv_iso_2ch_ISO conv_isosz_2ch_ISOSZ conv_isosz_3ch_ISOSZ
        conv_iso2_2ch_ISO2 conv_lr_2ch_ISO conv_lr_field_2ch_ISOSZ)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/${name})
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param model.m
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
        LABELS nrginit-cpp)
    endforeach()
    foreach(fixture IN ITEMS models/clean_iso models/clean_iso2 models/clean_isosz models/zero_iso models/zero_iso2
        models/zero_isosz models/zerot_iso2 c++sym_more/legacy_iso_iso1 c++sym_more/legacy_sigma_trick_siam_iso
        c++sym_more/test500_ISO c++sym_more/test501_ISOSZ c++sym_more/test510_ISOSZ_field
        models/clean_spu1 models/clean_spu1-gap models/zero_spu1 models/zero_spu1-gap
        c++sym_more/test502_SPU1 c++sym_more/test512_SPU1_field_gap c++sym_more/test80_SPU1
        c++sym_more/legacy_spu11 c++sym_more/legacy_spu12 c++sym_more/legacy_spu1_nonpol1 c++sym_more/legacy_spu1_pol1
        c++sym_more/legacy_spu1a-gap c++sym_conventions/conv_spinresolved_sc_1ch_SPU1
        models/clean_spsu2 models/clean_spsu2-gap models/zero_spsu2 models/zero_spsu2-gap
        c++sym_more/test502_SPSU2 c++sym_more/test511_SPSU2_gap c++sym_more/test511_SPSU2_gap_minimal
        c++sym_more/legacy_spsu21 c++sym_more/legacy_spsu22 c++sym_more/legacy_spsu22-gap c++sym_more/legacy_spsu24
        c++sym_more/legacy_dumpscaled c++sym_spsu2/spsu2_delta2 c++sym_spsu2/spsu2_spec1 c++sym_spsu2/spsu2_spec2 c++sym_spsu2/spsu2_spec3
        c++/test225_project_SPSU2_trivial c++/test226_project_SPSU2_even c++/test226_project_SPSU2_odd c++/test227_project_SPSU2_even_Gamma)
      set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
      get_filename_component(name ${fixture} NAME)
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
        LABELS nrginit-cpp)
    endforeach()
    foreach(fixture IN ITEMS c++sym_more/test500_ISO models/zerot_iso2 c++sym_more/test510_ISOSZ_field
        c++sym_more/test512_SPU1_field_gap c++sym_more/legacy_spu1a-gap
        c++sym_more/test511_SPSU2_gap c++sym_more/legacy_spsu22-gap c++sym_spsu2/spsu2_spec2)
      set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
      get_filename_component(name ${fixture} NAME)
      add_chain_test(nrginit_cpp_${name}_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
        LABELS nrginit-cpp)
    endforeach()
    set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/conv_isosz_3ch_ISOSZ)
    add_chain_test(nrginit_cpp_conv_isosz_3ch_ISOSZ_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param model.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
      LABELS nrginit-cpp)
  endif()
  if(SYM_ALL)
    foreach(name IN ITEMS test300_U1_ref test301_DBLSU2 test302_DBLISOSZ test303_P test304_PP test306_SPU1LR test307_SU2 test309_QSZLR)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_all/${name})
      set(sector_fields 1)
      if(name MATCHES "DBLISOSZ|QSZLR")
        set(sector_fields 3)
      elseif(name MATCHES "DBLSU2|PP|SPU1LR")
        set(sector_fields 2)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param kondo.m
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS test300_QS_ref test305_SPSU2LR test308_QSLR legacy_spsu2lr_gap legacy_spsu2lr_nogap)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_all/${name})
      set(model kondo.m)
      if(name MATCHES "^legacy_spsu2lr_")
        set(model model.m)
      endif()
      set(sector_fields 2)
      if(name STREQUAL "test308_QSLR")
        set(sector_fields 3)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param ${model}
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    set(source ${PROJECT_SOURCE_DIR}/test/test_long/legacy_qst_benchmark1)
    add_chain_test(nrginit_cpp_legacy_qst_benchmark1_seed ${backend} MODE initializer SOURCE ${source} INPUTS param 3orbital.m modeloperators.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
              ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 3 ${source}/data
      LABELS nrginit-cpp)
    foreach(symmetry IN ITEMS QST QJ)
      set(name conv_orbital_3ch_${symmetry})
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/${name})
      set(sector_fields 2)
      if(symmetry STREQUAL "QST")
        set(sector_fields 3)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param model.m
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS nrginit107_QSZTZ_A_d nrginit108_QSTZ_A_d nrginit109_QSZTZ_indexed_orbital)
      set(source ${PROJECT_SOURCE_DIR}/test/nrginit/${name})
      set(inputs param model.m)
      if(EXISTS "${source}/modeloperators.m")
        list(APPEND inputs modeloperators.m)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 3 ${source}/ref/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS conv_orbital_3ch_QSTZ conv_doublet_3ch_QSTZ1 conv_spinresolved_3ch_QSZTZ conv_spinresolved_3ch_QSZTZ1)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/${name})
      set(inputs param model.m)
      if(EXISTS "${source}/modeloperators.m")
        list(APPEND inputs modeloperators.m)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 3 ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS conv_doublet_3ch_QSTZ1 conv_spinresolved_3ch_QSZTZ1)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/${name})
      set(inputs param model.m)
      if(EXISTS "${source}/modeloperators.m")
        list(APPEND inputs modeloperators.m)
      endif()
      add_chain_test(nrginit_cpp_${name}_deferred ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS nrginit19_SU2 nrginit31_DBLSU2 nrginit32_DBLISOSZ)
      set(source ${PROJECT_SOURCE_DIR}/test/nrginit/${name})
      if(name STREQUAL "nrginit19_SU2")
        set(sector_fields 1)
      elseif(name STREQUAL "nrginit31_DBLSU2")
        set(sector_fields 2)
      else()
        set(sector_fields 3)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/ref/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS nrginit26_ISOSZLR nrginit27_QSLR nrginit28_ISOLR nrginit29_ISO2LR nrginit30_QSZLR nrginit33_SPU1LR)
      set(source ${PROJECT_SOURCE_DIR}/test/nrginit/${name})
      set(sector_fields 3)
      if(name STREQUAL "nrginit33_SPU1LR")
        set(sector_fields 2)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/ref/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(fixture IN ITEMS c++sym_conventions/conv_lr_2ch_ISOLR c++sym_conventions/conv_lr_2ch_QSLR
        c++sym_conventions/conv_lr_field_2ch_ISOSZLR c++sym_conventions/conv_lr_field_2ch_QSZLR c++sym_conventions/conv_iso2lr_2ch_ISO2LR)
      set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
      get_filename_component(name ${fixture} NAME)
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param model.m
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields 3 ${source}/data
        LABELS nrginit-cpp)
    endforeach()
    set(source ${PROJECT_SOURCE_DIR}/test/c++sym_all/legacy_iso2lr)
    add_chain_test(nrginit_cpp_legacy_iso2lr ${backend} MODE initializer SOURCE ${source} INPUTS param dqd.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
      LABELS nrginit-cpp)
    set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/conv_iso2lr_2ch_ISO2LR)
    add_chain_test(nrginit_cpp_conv_iso2lr_2ch_ISO2LR_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param model.m
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
      LABELS nrginit-cpp)
    foreach(name IN ITEMS nrginit23_SL nrginit24_NONE nrginit25_P nrginit36_PP)
      set(source ${PROJECT_SOURCE_DIR}/test/nrginit/${name})
      set(sector_fields 1)
      if(name STREQUAL "nrginit36_PP")
        set(sector_fields 2)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> seed
                ${PERL_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nrginit/compare-degenerate-data.pl --sector-fields ${sector_fields} ${source}/ref/data
        LABELS nrginit-cpp)
    endforeach()
    foreach(fixture IN ITEMS models/clean_u1 models/zero_u1 models/zerot_u1 models/clean_none models/zerot_p models/zero_pp
        models/clean_sl models/zero_sl models/zerot_sl models/zero3ch_sl3
        c++sym_all/legacy_sl1 c++sym_all/legacy_sl2 c++sym_all/test321_SL c++sym_all/test321_SL_minimal
        c++sym_conventions/conv_spinless_3ch_SL c++sym_conventions/conv_spinless_3ch_SL3
        models/clean_su2 models/zero_su2 models/zero_dblqsz models/zero_dblsu2 models/zero_dblisosz
        c++sym_all/legacy_su2_su2_1 c++sym_all/legacy_su2_su2_2 c++sym_all/legacy_dblsu2_1 c++sym_all/legacy_dblisosz1
        c++sym_all/test314DBLQSZ_model=ZERO
        c++sym_all/test78_U1 c++sym_all/test79_NONE c++sym_all/legacy_u1_u11 c++sym_all/legacy_u1_SxSx_transverse
        c++sym_all/legacy_none_none1 c++sym_all/legacy_none_none2 c++sym_all/legacy_p_p1
        c++sym_conventions/conv_doublet_1ch_NONE c++sym_conventions/conv_doublet_1ch_P
        c++sym_conventions/conv_spinresolved_1ch_QSZ4 c++sym_conventions/conv_spinresolved_sc_1ch_SPZ4
        models/zerot_qslr models/zerot_qszlr models/zerot_spsu2lr models/zerot_spu1 c++sym_all/test315_ISOLR
        c++sym_all/legacy_isolr c++sym_all/legacy_isoszlr1 c++sym_all/legacy_qslr c++sym_all/legacy_qszlr
        c++sym_all/legacy_spsu1lr1 c++sym_all/legacy_spsu1lr2 c++sym_all/legacy_spsu1lr4 c++sym_all/legacy_spsu1lr4_ref=spsu1)
      set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
      get_filename_component(name ${fixture} NAME)
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
        LABELS nrginit-cpp)
    endforeach()
    foreach(name IN ITEMS conv_globalop_1ch_U1 conv_globalop_1ch_QSZ4 conv_globalop_1ch_QSZ)
      set(source ${PROJECT_SOURCE_DIR}/test/c++sym_conventions/${name})
      set(inputs param siamB.m)
      if(name STREQUAL "conv_globalop_1ch_QSZ")
        list(APPEND inputs modeloperators.m)
      endif()
      add_chain_test(nrginit_cpp_${name} ${backend} MODE initializer SOURCE ${source} INPUTS ${inputs}
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> solve
        LABELS nrginit-cpp)
    endforeach()
    foreach(fixture IN ITEMS models/zero_pp models/zerot_p c++sym_all/test78_U1 c++sym_conventions/conv_spinresolved_sc_1ch_SPZ4
        models/clean_sl models/zerot_sl models/zero3ch_sl3
        models/clean_su2 models/zero_dblqsz models/zero_dblsu2 models/zero_dblisosz
        models/zerot_spsu2lr c++sym_all/legacy_spsu1lr4)
      set(source ${PROJECT_SOURCE_DIR}/test/${fixture})
      get_filename_component(name ${fixture} NAME)
      add_chain_test(nrginit_cpp_${name}_deferred ${backend} MODE initializer SOURCE ${source} INPUTS param
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/run ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} ${source} $<TARGET_FILE:nrginit++> deferred-solve
        LABELS nrginit-cpp)
    endforeach()
  endif()
endforeach()
