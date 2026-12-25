find_package(Python3 3.10 REQUIRED COMPONENTS Interpreter)
execute_process(
  COMMAND "${Python3_EXECUTABLE}" -B -c [=[
import sys
import numpy
from numpy.lib import NumpyVersion
print(numpy.__version__)
sys.exit(not (NumpyVersion("1.26.0") <= NumpyVersion(numpy.__version__) < NumpyVersion("3.0.0")))
]=]
  RESULT_VARIABLE SCIENTIFIC_NUMPY_RESULT
  OUTPUT_VARIABLE SCIENTIFIC_NUMPY_VERSION
  ERROR_VARIABLE SCIENTIFIC_NUMPY_ERROR
  OUTPUT_STRIP_TRAILING_WHITESPACE
)
if(NOT SCIENTIFIC_NUMPY_RESULT STREQUAL "0")
  message(FATAL_ERROR
    "TEST_SCIENTIFIC=ON requires NumPy >=1.26,<3 for ${Python3_EXECUTABLE}.\n"
    "Install with: \"${Python3_EXECUTABLE}\" -m pip install -r \"${CMAKE_CURRENT_SOURCE_DIR}/requirements.txt\"\n"
    "NumPy check output: ${SCIENTIFIC_NUMPY_VERSION}\n${SCIENTIFIC_NUMPY_ERROR}")
endif()

message(STATUS "Scientific tests: NumPy ${SCIENTIFIC_NUMPY_VERSION}")

list(JOIN CHAIN_TEST_BACKENDS "," SCIENTIFIC_CHAIN_BACKENDS)
set(SCIENTIFIC_TEST_ENV "${TEST_BUILD_ENV}"
  "NRG_TEST_CHAIN_BACKENDS=${SCIENTIFIC_CHAIN_BACKENDS}"
  "OPENBLAS_NUM_THREADS=1"
  "MKL_NUM_THREADS=1"
  "OMP_NUM_THREADS=1"
  "BLIS_NUM_THREADS=1"
  "VECLIB_MAXIMUM_THREADS=1"
  "NUMEXPR_NUM_THREADS=1"
  "OMP_DYNAMIC=FALSE"
  "MKL_DYNAMIC=FALSE"
  "LC_ALL=C")

add_test(NAME scientific_unit
  COMMAND "${Python3_EXECUTABLE}" -B -m unittest discover
    -s "${CMAKE_CURRENT_SOURCE_DIR}" -p "test_*.py")
set(scientific_tests scientific_unit)
if(TEST_CHAIN_RKPW)
  add_test(NAME scientific_ifg COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_ifg.py"
    "${PROJECT_BINARY_DIR}" --nrg $<TARGET_FILE:nrg> --tools $<TARGET_FILE_DIR:nrg-selfenergy>)
  set_tests_properties(scientific_ifg PROPERTIES LABELS "scientific;chain-rkpw;chain-generation"
    TIMEOUT 300 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
endif()

# Four 4001-state dense diagonalizations can take several minutes with reference LAPACK.
add_test(NAME scientific_quench_wide_band
  COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_wide_band.py")
set_tests_properties(scientific_quench_wide_band PROPERTIES
  LABELS scientific TIMEOUT 1200 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")

add_test(NAME scientific_bcft COMMAND "${Python3_EXECUTABLE}" -B -m unittest discover -s tests)
set_tests_properties(scientific_bcft PROPERTIES WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}/tools/bcft")
list(APPEND scientific_tests scientific_bcft)

set(adaptive_validation ${PROJECT_SOURCE_DIR}/broadening/validation)
set(adaptive_readers --broaden $<TARGET_FILE:broaden> --binavg $<TARGET_FILE:binavg>
                     --mats $<TARGET_FILE:mats> --bw $<TARGET_FILE:bw> --specmoments $<TARGET_FILE:specmoments>)
add_test(NAME nrginit_cpp_scientific_siam_calibration
  COMMAND "${Python3_EXECUTABLE}" -B "${adaptive_validation}/check_calibration.py"
    --nrg $<TARGET_FILE:nrg> --nrginit $<TARGET_FILE:nrginit++>
    --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/native-siam-calibration")
set_tests_properties(nrginit_cpp_scientific_siam_calibration PROPERTIES
  LABELS "scientific;nrginit-cpp;adaptive-broadening" TIMEOUT 1000 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
add_test(NAME nrginit_cpp_scientific_adaptive_resonant_level
  COMMAND "${Python3_EXECUTABLE}" -B "${adaptive_validation}/check_physics.py"
    --nrg $<TARGET_FILE:nrg> --nrginit $<TARGET_FILE:nrginit++> --broaden $<TARGET_FILE:broaden>
    --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/native-adaptive-resonant-level")
set_tests_properties(nrginit_cpp_scientific_adaptive_resonant_level PROPERTIES
  LABELS "scientific;nrginit-cpp;adaptive-broadening" TIMEOUT 1000 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
add_test(NAME nrginit_cpp_scientific_adaptive_instantiation
  COMMAND "${Python3_EXECUTABLE}" -B "${adaptive_validation}/check_solver.py" --case instantiate
    --nrg $<TARGET_FILE:nrg> --nrginit $<TARGET_FILE:nrginit++> --instantiate $<TARGET_FILE:instantiate>
    --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/native-adaptive-instantiation")
set_tests_properties(nrginit_cpp_scientific_adaptive_instantiation PROPERTIES
  LABELS "scientific;nrginit-cpp;adaptive-broadening" TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
add_test(NAME nrginit_cpp_scientific_adaptive_interior
  COMMAND "${Python3_EXECUTABLE}" -B "${adaptive_validation}/check_solver.py" --case interior
    --nrg $<TARGET_FILE:nrg> --nrginit $<TARGET_FILE:nrginit++> --instantiate $<TARGET_FILE:instantiate>
    ${adaptive_readers}
    --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/native-adaptive-interior")
set_tests_properties(nrginit_cpp_scientific_adaptive_interior PROPERTIES
  LABELS "scientific;nrginit-cpp;adaptive-broadening" TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
foreach(edge IN ITEMS upper lower)
  add_test(NAME nrginit_cpp_scientific_adaptive_${edge}_edge
    COMMAND "${Python3_EXECUTABLE}" -B "${adaptive_validation}/check_solver.py" --case ${edge}-edge
      --nrg $<TARGET_FILE:nrg> --nrginit $<TARGET_FILE:nrginit++>
      --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/native-adaptive-${edge}-edge")
  set_tests_properties(nrginit_cpp_scientific_adaptive_${edge}_edge PROPERTIES
    LABELS "scientific;nrginit-cpp;adaptive-broadening" TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
endforeach()

if(Mathematica_FOUND)
  add_test(NAME scientific_adaptive_derivatives
    COMMAND "${Python3_EXECUTABLE}" -B "${adaptive_validation}/check_solver.py"
      --nrg $<TARGET_FILE:nrg> --nrginit "${PROJECT_SOURCE_DIR}/test/nrginit/run" --kernel "${Mathematica_KERNEL_EXECUTABLE}"
      --instantiate $<TARGET_FILE:instantiate> ${adaptive_readers}
      --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/adaptive-derivatives")
  add_test(NAME scientific_adaptive_resonant_level
    COMMAND "${Python3_EXECUTABLE}" -B "${adaptive_validation}/check_physics.py"
      --nrg $<TARGET_FILE:nrg> --nrginit "${PROJECT_SOURCE_DIR}/test/nrginit/run" --broaden $<TARGET_FILE:broaden>
      --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/adaptive-resonant-level")
  add_test(NAME scientific_adaptive_siam_calibration
    COMMAND "${Python3_EXECUTABLE}" -B "${adaptive_validation}/check_calibration.py"
      --nrg $<TARGET_FILE:nrg> --nrginit "${PROJECT_SOURCE_DIR}/test/nrginit/run" --kernel "${Mathematica_KERNEL_EXECUTABLE}"
      --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/adaptive-siam-calibration")
  set_tests_properties(scientific_adaptive_derivatives scientific_adaptive_resonant_level scientific_adaptive_siam_calibration PROPERTIES
    LABELS "scientific;adaptive-broadening;chain-generation;mathematica" TIMEOUT 1000 PROCESSORS 1
    ENVIRONMENT "${SCIENTIFIC_TEST_ENV};NRG_MATH_KERNEL=${Mathematica_KERNEL_EXECUTABLE}")
endif()

foreach(fixture IN ITEMS siam_qsz siam_qs siam_u0_qsz)
  foreach(temperature IN ITEMS 0.05 0.2)
    string(REPLACE "." "" temperature_tag "${temperature}")
    foreach(mode IN ITEMS rescaled absolute)
      set(test_name "scientific_${fixture}_T${temperature_tag}_${mode}")
      add_test(NAME ${test_name}
        COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_siam.py"
          --nrg $<TARGET_FILE:nrg>
          --fixture "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/${fixture}"
          --temperature ${temperature}
          --mode ${mode}
          --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}")
      list(APPEND scientific_tests ${test_name})
    endforeach()
  endforeach()
endforeach()

# Independent shell-by-shell calculations and limiting identities on prepared inputs.
set(lehmann_cases gt_ls mats average parity parity_charge parity_long doublet charge_qs)
if(SYM_MORE)
  list(APPEND lehmann_cases complex parity_cold charge_spsu2)
endif()
foreach(case IN LISTS lehmann_cases)
  set(test_name "scientific_lehmann_${case}")
  add_test(NAME ${test_name}
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_lehmann.py"
      --nrg $<TARGET_FILE:nrg> --case ${case}
      --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}")
  list(APPEND scientific_tests ${test_name})
endforeach()

# AutoSym source models, grouped by the solver build sets in symmetries.def.
set(autosym_fixtures symmetric symmetric_qsz asymmetric longitudinal assisted parallel hund)
if(SYM_MORE)
  list(APPEND autosym_fixtures symmetric_iso isospin_z opposite_signs paired split spin_qubit)
endif()
if(SYM_ALL)
  list(APPEND autosym_fixtures transverse isospin rhombic rhombic_paired pair_qubit)
endif()
set(autosym_complex_gaps paired split pair_qubit)
set(autosym_chains chain_ed chain_symmetry chain_resonant)
foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
  foreach(fixture IN LISTS autosym_fixtures autosym_chains)
    set(autosym_labels "scientific;autosym;chain-generation;chain-${backend}")
    set(autosym_command "${Python3_EXECUTABLE}" -B)
    if(fixture IN_LIST autosym_chains)
      list(APPEND autosym_labels autosym-chain)
      list(APPEND autosym_command "${CMAKE_CURRENT_SOURCE_DIR}/validate_autosym_chain.py" --case ${fixture})
      if(SYM_MORE AND fixture STREQUAL "chain_symmetry")
        list(APPEND autosym_command --iso)
      endif()
    else()
      list(APPEND autosym_command "${CMAKE_CURRENT_SOURCE_DIR}/validate_autosym.py"
        --fixture "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/autosym/${fixture}")
    endif()
    list(APPEND autosym_command --nrg $<TARGET_FILE:nrg> --backend ${backend} --perl "${PERL_EXECUTABLE}")
    set(test_name "nrginit_cpp_scientific_autosym_${fixture}_${backend}")
    add_test(NAME ${test_name} COMMAND ${autosym_command} --initializer $<TARGET_FILE:nrginit++>
      --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}")
    set_tests_properties(${test_name} PROPERTIES
      LABELS "${autosym_labels};nrginit-cpp" TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
    if(Mathematica_FOUND AND SYM_ALL)
      set(test_name "scientific_autosym_${fixture}_${backend}")
      # Only Mathematica's RKPW path requires real prescribed bath gaps.
      if(backend STREQUAL "rkpw" AND fixture IN_LIST autosym_complex_gaps)
        set(test_name "scientific_autosym_reject_complex_gap_${fixture}_${backend}")
        list(APPEND autosym_command --expect-complex-gap-rejection)
      endif()
      add_test(NAME ${test_name} COMMAND ${autosym_command} --kernel "${Mathematica_KERNEL_EXECUTABLE}"
        --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}")
      set_tests_properties(${test_name} PROPERTIES
        LABELS "${autosym_labels};mathematica" TIMEOUT 900 PROCESSORS 1 RESOURCE_LOCK mathematica ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
    endif()
  endforeach()
endforeach()

# Prepared QSTZ triplet regression: no Mathematica or chain-generation dependency.
if(SYM_ALL)
  foreach(temperature IN ITEMS 0.2 0.7)
    string(REPLACE "." "" temperature_tag "${temperature}")
    set(test_name "scientific_qstz_spin_T${temperature_tag}")
    add_test(NAME ${test_name}
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_qstz_spin.py"
        --nrg $<TARGET_FILE:nrg>
        --temperature ${temperature}
        --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}")
    list(APPEND scientific_tests ${test_name})
    set(native_test_name "nrginit_cpp_qstz_spin_T${temperature_tag}")
    add_test(NAME ${native_test_name}
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_qstz_spin.py"
        --nrg $<TARGET_FILE:nrg> --initializer $<TARGET_FILE:nrginit++>
        --temperature ${temperature}
        --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${native_test_name}")
    set_tests_properties(${native_test_name} PROPERTIES
      LABELS "scientific;nrginit-cpp" TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  endforeach()

  foreach(symmetry IN ITEMS QST QJ)
    string(TOLOWER "${symmetry}" symmetry_tag)
    set(test_name "scientific_${symmetry_tag}_tensor_spectrum")
    set(tensor_command "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_tensor_spectra.py"
      --nrg $<TARGET_FILE:nrg> --symmetry ${symmetry})
    add_test(NAME ${test_name} COMMAND ${tensor_command}
      --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}")
    list(APPEND scientific_tests ${test_name})
    set(native_test_name "nrginit_cpp_${symmetry_tag}_tensor_spectrum")
    add_test(NAME ${native_test_name} COMMAND ${tensor_command}
      --initializer $<TARGET_FILE:nrginit++>
      --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${native_test_name}")
    set_tests_properties(${native_test_name} PROPERTIES
      LABELS "scientific;nrginit-cpp" TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
    if(Mathematica_FOUND)
      add_test(NAME ${test_name}_generated COMMAND ${tensor_command}
        --kernel "${Mathematica_KERNEL_EXECUTABLE}"
        --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}_generated")
      set_tests_properties(${test_name}_generated PROPERTIES
        LABELS "scientific;chain-generation;mathematica" TIMEOUT 300 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
    endif()
  endforeach()
endif()

set_tests_properties(${scientific_tests} PROPERTIES
  LABELS scientific
  TIMEOUT 180
  PROCESSORS 1
  ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")

if(SYM_MORE)
  add_test(NAME scientific_sp2k_bands
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_sp2k_bands.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate> --adapt $<TARGET_FILE:adapt>)
  set_tests_properties(scientific_sp2k_bands PROPERTIES
    LABELS scientific TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  add_test(NAME scientific_sp2k_rotations
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_sp2k_rotations.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate>)
  set_tests_properties(scientific_sp2k_rotations PROPERTIES
    LABELS scientific TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  add_test(NAME scientific_sp2k_groups
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_sp2k_groups.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate>)
  set_tests_properties(scientific_sp2k_groups PROPERTIES
    LABELS scientific TIMEOUT 300 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  add_test(NAME scientific_sp2k_boundary
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_sp2k_boundary.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate>)
  set_tests_properties(scientific_sp2k_boundary PROPERTIES
    LABELS scientific TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  add_test(NAME scientific_sp2k_impurity
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_sp2k_impurity.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate>)
  set_tests_properties(scientific_sp2k_impurity PROPERTIES
    LABELS scientific TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  add_test(NAME scientific_sp2k_anderson_hund
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_sp2k_anderson_hund.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate>)
  set_tests_properties(scientific_sp2k_anderson_hund PROPERTIES
    LABELS scientific TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  add_test(NAME scientific_sp2k_fundamental
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_sp2k_fundamental.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate>)
  set_tests_properties(scientific_sp2k_fundamental PROPERTIES
    LABELS scientific TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  add_test(NAME scientific_sp6_fixed_point
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_sp6_fixed_point.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate>)
  set_tests_properties(scientific_sp6_fixed_point PROPERTIES
    LABELS scientific TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  add_test(NAME scientific_spin1_kondo_operators
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_spin1_kondo_operators.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate>)
  set_tests_properties(scientific_spin1_kondo_operators PROPERTIES
    LABELS scientific TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  add_test(NAME scientific_spin1_kondo
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_spin1_kondo.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate>)
  set_tests_properties(scientific_spin1_kondo PROPERTIES
    LABELS scientific TIMEOUT 900 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  foreach(rank RANGE 1 5)
    set(test_name scientific_spin1_kondo_cross_k${rank})
    add_test(NAME ${test_name}
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_spin1_kondo_cross.py"
        --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate> --rank ${rank}
        --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}")
    set_tests_properties(${test_name} PROPERTIES
      LABELS scientific TIMEOUT 180 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
  endforeach()
endif()

if(SYM_ALL AND SYM_MORE)
  add_test(NAME scientific_matrix_chain
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_matrix_chain.py"
      --nrg $<TARGET_FILE:nrg> --instantiate $<TARGET_FILE:instantiate>
      --fixtures "${PROJECT_SOURCE_DIR}/test/c++sym_conventions"
      --mpi "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_PREFLAGS} ${MPIEXEC_NUMPROC_FLAG} 2)
  set_tests_properties(scientific_matrix_chain PROPERTIES
    LABELS scientific TIMEOUT 180 PROCESSORS 2 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
endif()

if(SYM_ALL)
  add_test(NAME scientific_matrix_discretization_sl
    COMMAND "${Python3_EXECUTABLE}" -B "${PROJECT_SOURCE_DIR}/discretization/SL/validation/check_chain.py"
      --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/matrix-discretization-sl")
  set_tests_properties(scientific_matrix_discretization_sl PROPERTIES
    LABELS "scientific;matrix-discretization" TIMEOUT 180 PROCESSORS 1
    ENVIRONMENT "${SCIENTIFIC_TEST_ENV};MIXCHAIN=$<TARGET_FILE:mixchain>;NRG=$<TARGET_FILE:nrg>;BROADEN=$<TARGET_FILE:broaden>")
  add_test(NAME scientific_matrix_adaptive
    COMMAND "${Python3_EXECUTABLE}" -B "${PROJECT_SOURCE_DIR}/discretization/SL/validation/check_adaptive.py")
  set_tests_properties(scientific_matrix_adaptive PROPERTIES
    LABELS "scientific;matrix-discretization;adaptive-broadening" TIMEOUT 180 PROCESSORS 1
    ENVIRONMENT "${SCIENTIFIC_TEST_ENV};MIXCHAIN=$<TARGET_FILE:mixchain>;NRG=$<TARGET_FILE:nrg>;BROADEN=$<TARGET_FILE:broaden>")
endif()

if(TEST_SCIENTIFIC AND Mathematica_FOUND AND SYM_ALL)
  foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
    foreach(fixture IN ITEMS siam_qsz siam_qs siam_u0_qsz)
      set(test_name "scientific_prepare_${fixture}_${backend}")
      add_test(NAME ${test_name}
        COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/prepare_siam.py"
          --source "${PROJECT_SOURCE_DIR}"
          --fixture "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/${fixture}"
          --kernel "${Mathematica_KERNEL_EXECUTABLE}"
          --nrg $<TARGET_FILE:nrg>
          --backend ${backend}
          --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}"
          --check)
      set_tests_properties(${test_name} PROPERTIES
        LABELS "scientific;chain-${backend};chain-generation;mathematica"
        TIMEOUT 1200
        PROCESSORS 1
        ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
    endforeach()
  endforeach()
endif()

if(SYM_ALL)
  foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
    foreach(fixture IN ITEMS siam_qsz siam_qs siam_u0_qsz)
      set(test_name "nrginit_cpp_scientific_prepare_${fixture}_${backend}")
      add_test(NAME ${test_name}
        COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/prepare_siam.py"
          --source "${PROJECT_SOURCE_DIR}"
          --fixture "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/${fixture}"
          --initializer $<TARGET_FILE:nrginit++> --nrg $<TARGET_FILE:nrg> --backend ${backend}
          --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}" --check)
      set_tests_properties(${test_name} PROPERTIES
        LABELS "nrginit-cpp;scientific;chain-${backend};chain-generation" TIMEOUT 1200 PROCESSORS 1
        ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
    endforeach()
  endforeach()
endif()

# Independent nonflat finite-star qualification. No production/default backend changes.
option(TEST_SCIENTIFIC_STAR_EXTENDED "Test both star unit conventions, temperatures and solver scales" OFF)
foreach(backend IN LISTS CHAIN_TEST_BACKENDS)
  set(star_frontends nrgchain runtime instantiate)
  if(SYM_ALL)
    list(APPEND star_frontends nrginit_cpp)
  endif()
  if(TEST_SCIENTIFIC AND Mathematica_FOUND AND SYM_ALL)
    list(APPEND star_frontends nrginit)
  endif()
  foreach(frontend IN LISTS star_frontends)
    foreach(D IN ITEMS 2 1)
      foreach(temperature IN ITEMS 0.05 0.2)
        foreach(mode IN ITEMS rescaled absolute)
          set(star_tag "")
          if(NOT (D EQUAL 2 AND temperature STREQUAL "0.05" AND mode STREQUAL "rescaled"))
            if(NOT TEST_SCIENTIFIC_STAR_EXTENDED)
              continue()
            endif()
            string(REPLACE "." "" temperature_tag "${temperature}")
            set(star_tag "_D${D}_T${temperature_tag}_${mode}")
          endif()
          set(test_name "scientific_star_${frontend}${star_tag}_${backend}")
          set(star_args)
          set(star_labels "scientific;chain-${backend};chain-qualification")
          if(frontend STREQUAL "nrgchain")
            list(APPEND star_args --nrgchain $<TARGET_FILE:nrgchain>)
          elseif(frontend STREQUAL "instantiate")
            list(APPEND star_args --instantiate $<TARGET_FILE:instantiate>)
          elseif(frontend STREQUAL "nrginit_cpp")
            list(APPEND star_args --nrgchain $<TARGET_FILE:nrgchain> --initializer $<TARGET_FILE:nrginit++>)
            list(APPEND star_labels chain-generation nrginit-cpp)
          elseif(frontend STREQUAL "nrginit")
            list(APPEND star_args --source "${PROJECT_SOURCE_DIR}" --kernel "${Mathematica_KERNEL_EXECUTABLE}")
            list(APPEND star_labels chain-generation mathematica)
          endif()
          if(NOT star_tag STREQUAL "")
            list(APPEND star_labels scientific-extended)
          endif()
          add_test(NAME ${test_name}
            COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/validate_star.py"
              --fixture "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/asymmetric_star"
              --nrg $<TARGET_FILE:nrg> --backend ${backend} --lane ${frontend}
              --D ${D} --temperature ${temperature} --mode ${mode} ${star_args}
              --work-root "${CMAKE_CURRENT_BINARY_DIR}/runs/$<CONFIG>/${test_name}")
          set_tests_properties(${test_name} PROPERTIES
            LABELS "${star_labels}" TIMEOUT 900 PROCESSORS 1 ENVIRONMENT "${SCIENTIFIC_TEST_ENV}")
        endforeach()
      endforeach()
    endforeach()
  endforeach()
endforeach()
