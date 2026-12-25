add_library(nrgljubljana_workflow SHARED workflow.cc discretize.cc chain.cc fdm.cc self_energy.cc poles.cc output.cc preparation.cc ../instantiate/instantiate.cc
  $<TARGET_OBJECTS:nrgchain_core> $<TARGET_OBJECTS:nrginit_core> $<TARGET_OBJECTS:nrginit_model>
  $<TARGET_OBJECTS:nrginit_wolfram>)
add_library(nrgljubljana::workflow ALIAS nrgljubljana_workflow)
target_compile_features(nrgljubljana_workflow PUBLIC cxx_std_20)
target_compile_definitions(nrgljubljana_workflow PRIVATE NRG_INSTANTIATE_NO_MAIN)
target_compile_options(nrgljubljana_workflow PRIVATE ${NRG_CXX_OPT})
nrgljubljana_apply_strict_floating_point(nrgljubljana_workflow)
target_include_directories(nrgljubljana_workflow
  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include> $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  INTERFACE $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/tools/numerics/include>
  PRIVATE ${PROJECT_BINARY_DIR}/tools/generated ${CMAKE_CURRENT_SOURCE_DIR}/../nrgchain)
# Resolve LAPACK through the solver core before numerics' GSL CBLAS dependency:
# on macOS, Conda's libcblas also exports dsyev_ and zheev_.
target_link_libraries(nrgljubljana_workflow PRIVATE $<BUILD_INTERFACE:nrgljubljana_c>
  $<BUILD_INTERFACE:nrgljubljana::numerics> Eigen3::Eigen project_warnings gsl Threads::Threads)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  # The matching private core must precede an older same-SONAME LD_LIBRARY_PATH entry.
  # Put this after link options: MPI may contribute --enable-new-dtags there.
  target_link_libraries(nrgljubljana_workflow PRIVATE "-Wl,--disable-new-dtags")
endif()
set_target_properties(nrgljubljana_workflow PROPERTIES
  EXPORT_NAME workflow VERSION ${PROJECT_VERSION}
  WORKFLOW_API_VERSION 7 EXPORT_PROPERTIES WORKFLOW_API_VERSION
  BUILD_RPATH "${PROJECT_BINARY_DIR}/c++")
if(APPLE)
  set_target_properties(nrgljubljana_workflow PROPERTIES INSTALL_RPATH "@loader_path/nrgljubljana/workflow")
else()
  set_target_properties(nrgljubljana_workflow PROPERTIES INSTALL_RPATH "$ORIGIN/nrgljubljana/workflow")
endif()

include(CMakePackageConfigHelpers)
configure_package_config_file(nrgljubljana_workflowConfig.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/nrgljubljana_workflowConfig.configured.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/nrgljubljana_workflow)
file(GENERATE OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/nrgljubljana_workflowConfig.cmake
  INPUT ${CMAKE_CURRENT_BINARY_DIR}/nrgljubljana_workflowConfig.configured.cmake)
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/nrgljubljana_workflowConfigVersion.cmake
  VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
install(TARGETS nrgljubljana_workflow EXPORT nrgljubljana-workflow-targets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT workflow
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT workflow)
# Keep the matching core private: no installed internal headers or old core package lookup.
install(FILES $<TARGET_FILE:nrgljubljana_c>
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/nrgljubljana/workflow COMPONENT workflow)
get_target_property(_workflow_numerics_type nrgljubljana_numerics TYPE)
if(_workflow_numerics_type STREQUAL "SHARED_LIBRARY")
  install(FILES $<TARGET_FILE:nrgljubljana_numerics>
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/nrgljubljana/workflow
    RENAME $<TARGET_SONAME_FILE_NAME:nrgljubljana_numerics> COMPONENT workflow)
endif()
install(FILES ../numerics/include/nrgljubljana/numerics.hpp include/nrgljubljana/solver_workflow.hpp include/nrgljubljana/solver_preparation.hpp include/nrgljubljana/solver_chain.hpp include/nrgljubljana/solver_fdm.hpp include/nrgljubljana/solver_output.hpp include/nrgljubljana/solver_self_energy.hpp
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/nrgljubljana COMPONENT workflow)
install(EXPORT nrgljubljana-workflow-targets NAMESPACE nrgljubljana::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/nrgljubljana_workflow COMPONENT workflow)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/nrgljubljana_workflowConfig.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/nrgljubljana_workflowConfigVersion.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/nrgljubljana_workflow COMPONENT workflow)

install(DIRECTORY ${PROJECT_SOURCE_DIR}/share/workflow/templates/
  DESTINATION ${CMAKE_INSTALL_DATADIR}/nrgljubljana/workflow/templates COMPONENT workflow)

add_executable(nrg-selfenergy nrg-selfenergy.cc)
target_link_libraries(nrg-selfenergy PRIVATE nrgljubljana::workflow Eigen3::Eigen project_warnings
  $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
set_target_properties(nrg-selfenergy PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/tools")
if(APPLE)
  set_property(TARGET nrg-selfenergy PROPERTY INSTALL_RPATH "@loader_path/../${CMAKE_INSTALL_LIBDIR}")
else()
  set_property(TARGET nrg-selfenergy PROPERTY INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
endif()
install(TARGETS nrg-selfenergy RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT workflow)

if(NRGLJUBLJANA_BUILD_TESTS_ENABLED)
  set(workflow_test_env "${TEST_BUILD_ENV}" "OMP_NUM_THREADS=1" "MKL_NUM_THREADS=1")
  add_executable(workflow_self_energy tests/self_energy.cc)
  target_link_libraries(workflow_self_energy PRIVATE nrgljubljana::workflow Eigen3::Eigen project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_self_energy COMMAND workflow_self_energy)
  set_tests_properties(solver_workflow_self_energy PROPERTIES TIMEOUT 60 ENVIRONMENT "${workflow_test_env}")
  add_executable(workflow_matrix tests/matrix.cc)
  target_link_libraries(workflow_matrix PRIVATE nrgljubljana::workflow nrgljubljana::numerics Eigen3::Eigen project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_matrix COMMAND workflow_matrix
    ${PROJECT_SOURCE_DIR}/share/workflow/templates/two-orbital-qs ${CMAKE_CURRENT_BINARY_DIR}/matrix-test)
  set_tests_properties(solver_workflow_matrix PROPERTIES TIMEOUT 180 ENVIRONMENT "${workflow_test_env}")
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  enable_testing()
  add_test(NAME solver_workflow_self_energy_cli COMMAND ${Python3_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/self_energy_cli.py $<TARGET_FILE:nrg-selfenergy>)
  set_tests_properties(solver_workflow_self_energy_cli PROPERTIES TIMEOUT 90 ENVIRONMENT "${workflow_test_env}")
  # Exercise production routing/discretization without linking or running the solver.
  # The driver supplies small initializer/core stand-ins that write to all four streams.
  add_executable(workflow_diagnostics tests/diagnostics.cc workflow.cc discretize.cc)
  target_compile_features(workflow_diagnostics PRIVATE cxx_std_20)
  target_include_directories(workflow_diagnostics PRIVATE include ${PROJECT_SOURCE_DIR}/c++)
  target_link_libraries(workflow_diagnostics PRIVATE gmp gsl Boost::mpi mpi fmt::fmt-header-only Threads::Threads project_warnings)
  target_link_libraries(workflow_diagnostics PRIVATE $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  nrgljubljana_apply_strict_floating_point(workflow_diagnostics)
  add_test(NAME solver_workflow_diagnostics COMMAND workflow_diagnostics ${CMAKE_CURRENT_BINARY_DIR})
  add_test(NAME solver_workflow_diagnostics_unsynced COMMAND workflow_diagnostics ${CMAKE_CURRENT_BINARY_DIR} unsynced)
  set_tests_properties(solver_workflow_diagnostics solver_workflow_diagnostics_unsynced PROPERTIES TIMEOUT 30)

  add_executable(workflow_preparation tests/preparation.cpp)
  target_compile_features(workflow_preparation PRIVATE cxx_std_20)
  target_include_directories(workflow_preparation PRIVATE include)
  target_link_libraries(workflow_preparation PRIVATE nrgljubljana::workflow project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  nrgljubljana_apply_strict_floating_point(workflow_preparation)
  add_test(NAME solver_workflow_preparation COMMAND workflow_preparation ${PROJECT_SOURCE_DIR}/test/mixchain+nrgrun/templates/QS)
  set_tests_properties(solver_workflow_preparation PROPERTIES TIMEOUT 30)

  add_executable(workflow_contract tests/contract.cc)
  target_link_libraries(workflow_contract PRIVATE nrgljubljana::workflow gmp gsl project_warnings Boost::headers fmt::fmt-header-only)
  target_link_libraries(workflow_contract PRIVATE $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  target_include_directories(workflow_contract PRIVATE ${PROJECT_SOURCE_DIR}/c++)
  add_test(NAME solver_workflow_contract COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/contract.py
    --driver $<TARGET_FILE:workflow_contract> --tools ${PROJECT_BINARY_DIR}/tools
    --template ${PROJECT_SOURCE_DIR}/test/mixchain+nrgrun/templates/QS
    --temporary-parent ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(solver_workflow_contract PROPERTIES TIMEOUT 180 ENVIRONMENT "${workflow_test_env}")
  add_test(NAME solver_workflow_comparator COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_contract.py)

  # discretize_hybridization against the chain.dat files of the mixchain executable
  add_executable(workflow_chain tests/chain.cc)
  target_compile_features(workflow_chain PRIVATE cxx_std_20)
  target_link_libraries(workflow_chain PRIVATE nrgljubljana::workflow project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_chain COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tests/chain_test ${PROJECT_SOURCE_DIR}
    ${PROJECT_BINARY_DIR}/tools ${CMAKE_CURRENT_BINARY_DIR}/chain $<TARGET_FILE:workflow_chain>)
  set_tests_properties(solver_workflow_chain PROPERTIES TIMEOUT 300 ENVIRONMENT "${workflow_test_env}")

  # discretize_hybridization against adapt --integral followed by nrgchain, for one channel
  add_executable(workflow_vs_nrgchain tests/vs_nrgchain.cc)
  target_compile_features(workflow_vs_nrgchain PRIVATE cxx_std_20)
  target_link_libraries(workflow_vs_nrgchain PRIVATE nrgljubljana::workflow project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_vs_nrgchain COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tests/vs_nrgchain_test ${PROJECT_BINARY_DIR}/tools
    ${CMAKE_CURRENT_BINARY_DIR}/vs_nrgchain $<TARGET_FILE:workflow_vs_nrgchain>)
  set_tests_properties(solver_workflow_vs_nrgchain PROPERTIES TIMEOUT 300 ENVIRONMENT "${workflow_test_env}")

  # generate_seed against the nrginit++ executable: a built-in model, a custom model, a template with phonons
  add_executable(workflow_seed tests/seed.cc)
  add_dependencies(workflow_seed nrginit++)
  target_compile_features(workflow_seed PRIVATE cxx_std_20)
  target_link_libraries(workflow_seed PRIVATE nrgljubljana::workflow project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  if(SYM_MORE)
    add_test(NAME solver_workflow_seed COMMAND workflow_seed $<TARGET_FILE:nrginit++> ${CMAKE_CURRENT_BINARY_DIR}/seed
      ${PROJECT_SOURCE_DIR}/test/nrginit/nrginit0_minimal ${PROJECT_SOURCE_DIR}/test/c++/test42_model_1orb
      ${PROJECT_SOURCE_DIR}/test/nrginit/nrginit50_GENERATE_TEMPLATE)
    set_tests_properties(solver_workflow_seed PROPERTIES TIMEOUT 300 ENVIRONMENT "${workflow_test_env}")
  endif()

  # instantiate with supplied coefficients against the instantiate that computes them
  add_executable(workflow_instantiate_chain tests/instantiate_chain.cc)
  add_dependencies(workflow_instantiate_chain nrginit++)
  target_compile_features(workflow_instantiate_chain PRIVATE cxx_std_20)
  target_link_libraries(workflow_instantiate_chain PRIVATE nrgljubljana::workflow project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_instantiate_chain COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tests/instantiate_chain_test
    ${PROJECT_SOURCE_DIR}/test/mixchain+nrgrun/templates/QS ${CMAKE_CURRENT_BINARY_DIR}/instantiate_chain
    $<TARGET_FILE:workflow_instantiate_chain> $<TARGET_FILE:nrginit++>
    ${PROJECT_SOURCE_DIR}/test/nrginit/nrginit47_GENERATE_TEMPLATE/param)
  set_tests_properties(solver_workflow_instantiate_chain PROPERTIES TIMEOUT 300 ENVIRONMENT "${workflow_test_env}")

  # the SIAM by both routes, from discretization to solve, through the workflow library only
  add_executable(workflow_routes tests/routes.cc)
  target_compile_features(workflow_routes PRIVATE cxx_std_20)
  target_link_libraries(workflow_routes PRIVATE nrgljubljana::workflow project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_routes COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tests/routes_test
    ${PROJECT_SOURCE_DIR}/test/mixchain+nrgrun/templates/QS ${CMAKE_CURRENT_BINARY_DIR}/routes $<TARGET_FILE:workflow_routes>)
  set_tests_properties(solver_workflow_routes PROPERTIES TIMEOUT 600 ENVIRONMENT "${workflow_test_env}")

  # the two-orbital model of the two-orbital-qs template from one chain, by the template and by chain_file with the
  # matrix seed of nrginit++
  add_executable(workflow_matrix_seed tests/matrix_seed.cc)
  target_compile_features(workflow_matrix_seed PRIVATE cxx_std_20)
  target_link_libraries(workflow_matrix_seed PRIVATE nrgljubljana::workflow nrgljubljana::numerics project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_matrix_seed COMMAND workflow_matrix_seed
    ${PROJECT_SOURCE_DIR}/share/workflow/templates/two-orbital-qs ${CMAKE_CURRENT_BINARY_DIR}/matrix-seed)
  set_tests_properties(solver_workflow_matrix_seed PROPERTIES TIMEOUT 600 ENVIRONMENT "${workflow_test_env}")
  if(ASAN OR UBSAN)
    # Two full two-orbital FDM calculations, including the instrumented spectral sums.
    set_tests_properties(solver_workflow_matrix_seed PROPERTIES TIMEOUT 1800)
  endif()

  # describe_model: channels and impurity orbitals of models with unbound parameters, and the refused declarations
  add_executable(workflow_describe tests/describe.cc)
  target_compile_features(workflow_describe PRIVATE cxx_std_20)
  target_link_libraries(workflow_describe PRIVATE nrgljubljana::workflow project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  if(SYM_ALL AND SYM_MORE)
    add_test(NAME solver_workflow_describe COMMAND workflow_describe ${CMAKE_CURRENT_BINARY_DIR}/describe)
    set_tests_properties(solver_workflow_describe PROPERTIES TIMEOUT 300 ENVIRONMENT "${workflow_test_env}")
  endif()

  # side-coupled impurity orbitals in the seed of chain_file: a side dot listed in impuritybasis against SIDE
  add_executable(workflow_side_seed tests/side_seed.cc)
  target_compile_features(workflow_side_seed PRIVATE cxx_std_20)
  target_link_libraries(workflow_side_seed PRIVATE nrgljubljana::workflow nrgljubljana::numerics project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_side_seed COMMAND workflow_side_seed ${CMAKE_CURRENT_BINARY_DIR}/side-seed)
  set_tests_properties(solver_workflow_side_seed PROPERTIES TIMEOUT 600 ENVIRONMENT "${workflow_test_env}")

  # three spinful impurity orbitals (Kanamori) in the seed of chain_file against exact diagonalization
  add_executable(workflow_three_orbital_seed tests/three_orbital_seed.cc)
  target_compile_features(workflow_three_orbital_seed PRIVATE cxx_std_20)
  target_link_libraries(workflow_three_orbital_seed PRIVATE nrgljubljana::workflow Eigen3::Eigen project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_three_orbital_seed COMMAND workflow_three_orbital_seed ${CMAKE_CURRENT_BINARY_DIR}/three-orbital-seed)
  set_tests_properties(solver_workflow_three_orbital_seed PROPERTIES TIMEOUT 300 ENVIRONMENT "${workflow_test_env}")
  if(ASAN OR UBSAN)
    # Instrumented generation of both seeds and the 4096-state exact spectrum can exceed five minutes.
    set_tests_properties(solver_workflow_three_orbital_seed PROPERTIES TIMEOUT 900)
  endif()

  # the readers of solver_output.hpp on the stored outputs of the regression tests
  add_executable(workflow_output tests/output.cc)
  target_compile_features(workflow_output PRIVATE cxx_std_20)
  target_link_libraries(workflow_output PRIVATE nrgljubljana::workflow project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_output COMMAND workflow_output ${PROJECT_SOURCE_DIR}/test/c++)
  set_tests_properties(solver_workflow_output PROPERTIES TIMEOUT 30)

  # solve from a host that initializes MPI: serially, and one calculation per rank
  add_executable(workflow_solve_mpi tests/solve_mpi.cc)
  target_link_libraries(workflow_solve_mpi PRIVATE nrgljubljana::workflow MPI::MPI_CXX project_warnings
    $<$<BOOL:${ASAN}>:asan> $<$<BOOL:${UBSAN}>:ubsan>)
  add_test(NAME solver_workflow_solve COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tests/solve_test ${PROJECT_SOURCE_DIR}
    ${CMAKE_CURRENT_BINARY_DIR}/solve $<TARGET_FILE:workflow_solve_mpi>)
  set_tests_properties(solver_workflow_solve PROPERTIES TIMEOUT 120 ENVIRONMENT "${workflow_test_env}")
  if(NRG_MPI)
    add_test(NAME solver_workflow_solve_np2 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tests/solve_test ${PROJECT_SOURCE_DIR}
      ${CMAKE_CURRENT_BINARY_DIR}/solve_np2 ${MPIEXEC_EXECUTABLE} ${MPIEXEC_PREFLAGS} ${MPIEXEC_NUMPROC_FLAG} 2
      $<TARGET_FILE:workflow_solve_mpi> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(solver_workflow_solve_np2 PROPERTIES TIMEOUT 120 PROCESSORS 2
      ENVIRONMENT "${workflow_test_env}")
  endif()
endif()
