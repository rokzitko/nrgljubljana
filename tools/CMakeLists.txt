file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/generated/common)
configure_file(common/version.hpp.in generated/common/version.hpp @ONLY)

set(NRGLJUBLJANA_NUMERICS_ENABLE_HDF5 ON)
add_subdirectory(numerics)
if(NRGLJUBLJANA_NUMERICS_BUILD_TESTS)
  enable_testing()
endif()

macro(add_tool exec_name)
  add_executable(${exec_name} ${exec_name}/${exec_name}.cc)

  # Enable warnings
  target_link_libraries(${exec_name} PRIVATE project_warnings)

  # C++ Standard
  target_compile_features(${exec_name} PRIVATE cxx_std_20)

  # Configure compilation
  target_compile_options(${exec_name} PRIVATE ${NRG_CXX_OPT})
  nrgljubljana_apply_strict_floating_point(${exec_name})
  target_include_directories(${exec_name} PRIVATE 
                     $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/generated>
                     $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/${exec_name}>
                     $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/c++>
                     $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/c++/include>
                     $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/c++/include/range-v3>)
  target_compile_definitions(${exec_name} PRIVATE)
  set_target_properties(${exec_name} PROPERTIES POSITION_INDEPENDENT_CODE ON BUILD_RPATH "${PROJECT_BINARY_DIR}/c++")

  # Link dependencies
  if("${exec_name}" STREQUAL "instantiate")
    # The core supplies the solver dependencies, including LAPACK before GSL's CBLAS.
    target_link_libraries(instantiate PRIVATE nrgljubljana_c gsl Threads::Threads)
  else()
    target_link_libraries(${exec_name} PRIVATE openmp Threads::Threads Boost::boost Boost::mpi Boost::serialization blas_lapack gmp gsl ${CMAKE_DL_LIBS} hdf5 HighFive fmt::fmt-header-only range-v3 Eigen3::Eigen
          $<$<BOOL:${ASAN}>:asan>
          $<$<BOOL:${UBSAN}>:ubsan>
    )
  endif()

  # Install executables
  install(TARGETS ${exec_name} EXPORT nrgljubljana-targets RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endmacro()

add_library(nrgchain_core OBJECT nrgchain/nrgchain.cc)
target_link_libraries(nrgchain_core PRIVATE project_warnings Boost::boost gmp gsl)
target_compile_features(nrgchain_core PRIVATE cxx_std_20)
target_compile_options(nrgchain_core PRIVATE ${NRG_CXX_OPT})
nrgljubljana_apply_strict_floating_point(nrgchain_core)
target_compile_definitions(nrgchain_core PRIVATE NRGCHAIN_NO_MAIN)
set_target_properties(nrgchain_core PROPERTIES POSITION_INDEPENDENT_CODE ON CXX_VISIBILITY_PRESET hidden)
target_include_directories(nrgchain_core PRIVATE
                     $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/generated>
                     $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/nrgchain>
                     $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/c++>
                     $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/c++/include>
                     $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/c++/include/range-v3>)

set(all_executables adapt binavg broaden bw diag h5write hilb instantiate intavg integ kk matrix mats mixchain nrgchain resample specmoments tdavg unitary)
set(NRG_TOOL_EXECUTABLES ${all_executables} PARENT_SCOPE)
foreach(exec ${all_executables})
  add_tool(${exec})
endforeach()

set(integration_frontends integrate integrateab integrateabs integrateeps integratepos integrateneg integratenegabs)
foreach(frontend ${integration_frontends})
  configure_file(${PROJECT_SOURCE_DIR}/scripts/${frontend} ${CMAKE_CURRENT_BINARY_DIR}/${frontend} COPYONLY)
  add_custom_command(TARGET integ POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
            ${PROJECT_SOURCE_DIR}/scripts/${frontend} $<TARGET_FILE_DIR:integ>/${frontend}
    VERBATIM)
  install(PROGRAMS ${PROJECT_SOURCE_DIR}/scripts/${frontend} DESTINATION ${CMAKE_INSTALL_BINDIR})
endforeach()

target_sources(instantiate PRIVATE $<TARGET_OBJECTS:nrgchain_core>)
target_include_directories(instantiate PRIVATE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/nrgchain>)

# Additional source file for 'matrix' tool
target_sources(matrix PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/matrix/parser.cc)

add_subdirectory(solver_workflow)

configure_file(autotune/autotune ${CMAKE_CURRENT_BINARY_DIR}/autotune COPYONLY)
install(PROGRAMS autotune/autotune DESTINATION ${CMAKE_INSTALL_BINDIR})
install(FILES autotune/examples/spinless/param DESTINATION ${CMAKE_INSTALL_DATADIR}/ljubljana/autotune/examples/spinless)

configure_file(paramupdate/paramupdate ${CMAKE_CURRENT_BINARY_DIR}/paramupdate COPYONLY)
install(PROGRAMS paramupdate/paramupdate DESTINATION ${CMAKE_INSTALL_BINDIR})

include(${PROJECT_SOURCE_DIR}/CMake/flowviewer.cmake)
