# Commad line options

#add_integration_test(
#  NAME output_after_cir
#  CIR basic_jtl.cir
#  OUT basic_jtl.csv
#  OVERWRITE_ARGS basic_jtl.cir -o basic_jtl.csv
#)

# Tests

add_integration_test(
  NAME test_capacitor
  CIR comp/capacitor.cir
)

add_integration_test(
  NAME test_cccs
  CIR comp/cccs.cir
)

add_integration_test(
  NAME test_ccvs
  CIR comp/ccvs.cir
)

add_integration_test(
  NAME test_inductor
  CIR comp/inductor.cir
)

add_integration_test(
  NAME test_jj
  CIR comp/jj.cir
)

add_integration_test(
  NAME test_ps
  CIR comp/ps.cir
)

add_integration_test(
  NAME test_resistor
  CIR comp/resistor.cir
)

add_integration_test(
  NAME test_tx
  CIR comp/tx.cir
)

add_integration_test(
  NAME test_vccs
  CIR comp/vccs.cir
)

add_integration_test(
  NAME test_vcvs
  CIR comp/vcvs.cir
)

add_integration_test(
  NAME test_vs
  CIR comp/vs.cir
)

add_integration_test(
  NAME ex_dcsfq_jtl_sink
  CIR ex_dcsfq_jtl_sink.cir
  OUT ex_dcsfq_jtl_sink.csv
)

add_integration_test(
  NAME ex_gen_pp_ipht
  CIR ex_gen_pp_ipht.cir
  OUT ex_gen_pp_ipht.csv
)

add_integration_test(
  NAME ex_jtl_basic
  CIR ex_jtl_basic.cir
  OUT ex_jtl_basic.csv
)

add_integration_test(
  NAME ex_jtl_string
  CIR ex_jtl_string.cir
  OUT ex_jtl_string.csv
)

add_integration_test(
  NAME ex_ksa4bit
  CIR ex_ksa4bit.cir
  OUT ex_ksa4bit.csv
)

add_integration_test(
  NAME ex_mitll_dff_wr
  CIR ex_mitll_dff_wr.cir
  OUT ex_mitll_dff_wr.csv
)

add_integration_test(
  NAME ex_mitll_xor
  CIR ex_mitll_xor_wr.cir
  OUT ex_mitll_xor_wr.csv
)

add_integration_test(
  NAME test_param_nest
  CIR param/test_param_nest.cir
)

add_integration_test(
  NAME test_param_undef
  CIR param/test_param_undef.cir
  WILL_FAIL
)

add_integration_test(
  NAME test_line_cont
  CIR syntax/test_line_cont.cir
)

add_integration_test(
  NAME test_line_comment
  CIR syntax/test_line_comment.cir
)

add_integration_test(
  NAME test_output
  CIR syntax/test_output.cir
)

if(BUILD_TESTING)
  add_executable(josim-library-regression library_regression.cpp)
  target_link_libraries(josim-library-regression PRIVATE josim)
  josim_instrument_target(josim-library-regression)
  add_test(NAME regression::library COMMAND josim-library-regression)
  set_tests_properties(regression::library PROPERTIES TIMEOUT 30)
  add_test(NAME regression::build_options
    COMMAND ${CMAKE_COMMAND}
      "-DTEST_SOURCE_DIR=${PROJECT_SOURCE_DIR}"
      "-DTEST_BINARY_DIR=${PROJECT_BINARY_DIR}"
      "-DTEST_GENERATOR=${CMAKE_GENERATOR}"
      "-DTEST_PLATFORM=${CMAKE_GENERATOR_PLATFORM}"
      "-DTEST_C_COMPILER=${CMAKE_C_COMPILER}"
      "-DTEST_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
      "-DTEST_SUITESPARSE_SOURCE=${CMakeSuiteSparse_SOURCE_DIR}"
      -P "${PROJECT_SOURCE_DIR}/cmake/test_rejected_options.cmake")
  set_tests_properties(regression::build_options PROPERTIES TIMEOUT 210)
  add_executable(josim-function-regression function_regression.cpp)
  target_link_libraries(josim-function-regression PRIVATE josim)
  josim_instrument_target(josim-function-regression)
  add_test(NAME regression::functions COMMAND josim-function-regression)
  set_tests_properties(regression::functions PROPERTIES TIMEOUT 30)
  add_executable(josim-number-text-regression number_text_regression.cpp)
  target_compile_features(josim-number-text-regression PRIVATE cxx_std_17)
  josim_instrument_target(josim-number-text-regression)
  add_test(NAME regression::number_text COMMAND josim-number-text-regression)
  set_tests_properties(regression::number_text PROPERTIES TIMEOUT 30)
  add_executable(josim-noise-regression noise_regression.cpp)
  josim_instrument_target(josim-noise-regression)
  target_link_libraries(josim-noise-regression PRIVATE josim suitesparse::klu)
  add_test(NAME regression::noise COMMAND josim-noise-regression)
  set_tests_properties(regression::noise PROPERTIES TIMEOUT 90)
  # GNU-compatible linkers can inject solver failures without production hooks.
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT BUILD_SHARED_LIBS
     AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_executable(josim-nodal-recovery nodal_recovery.cpp)
    target_link_libraries(josim-nodal-recovery PRIVATE josim)
    target_link_options(josim-nodal-recovery PRIVATE
      "LINKER:--wrap=_ZN5JoSIM6detail14SymmetricSolve5solveERSt6vectorIdSaIdEE"
      "LINKER:--wrap=_ZNK5JoSIM6detail14NodalReduction11expand_intoERKSt6vectorIdSaIdEERS4_bPS5_")
    josim_instrument_target(josim-nodal-recovery)
    add_test(NAME regression::nodal_recovery COMMAND josim-nodal-recovery
      "${CMAKE_CURRENT_SOURCE_DIR}/comp/nodal_chain.cir")
    set_tests_properties(regression::nodal_recovery PROPERTIES TIMEOUT 60)
    add_executable(josim-runtime-solver-regression runtime_solver_regression.cpp)
    target_link_libraries(josim-runtime-solver-regression PRIVATE josim)
    target_link_options(josim-runtime-solver-regression PRIVATE
      "LINKER:--wrap=klu_l_factor" "LINKER:--wrap=klu_l_refactor" "LINKER:--wrap=klu_l_rgrowth")
    josim_instrument_target(josim-runtime-solver-regression)
    add_test(NAME regression::runtime_solver COMMAND josim-runtime-solver-regression
      "${CMAKE_CURRENT_SOURCE_DIR}/comp/jj.cir"
      "${CMAKE_CURRENT_SOURCE_DIR}/comp/nonlinear_inductor.cir")
    set_tests_properties(regression::runtime_solver PROPERTIES TIMEOUT 45)
  endif()
  add_executable(josim-runtime-variant runtime_variant_driver.cpp)
  target_link_libraries(josim-runtime-variant PRIVATE josim)
  josim_instrument_target(josim-runtime-variant)
  add_executable(josim-nodal-regression nodal_regression.cpp)
  target_link_libraries(josim-nodal-regression PRIVATE josim)
  josim_instrument_target(josim-nodal-regression)
  add_test(NAME regression::nodal COMMAND josim-nodal-regression)
  set_tests_properties(regression::nodal PROPERTIES TIMEOUT 60)
  add_executable(josim-block-runtime-regression block_runtime_regression.cpp)
  target_link_libraries(josim-block-runtime-regression PRIVATE josim)
  josim_instrument_target(josim-block-runtime-regression)
  add_test(NAME regression::blocks COMMAND josim-block-runtime-regression
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/parallel_blocks.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/nodal_chain.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/nodal_parallel.cir")
  set_tests_properties(regression::blocks PROPERTIES TIMEOUT 90)
  add_executable(josim-structure-regression structure_regression.cpp)
  target_link_libraries(josim-structure-regression PRIVATE josim)
  josim_instrument_target(josim-structure-regression)
  add_test(NAME regression::structure COMMAND josim-structure-regression
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/driven_clock.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/driven_clock_switching.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/driven_clock_initial.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/jj.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/nonlinear_inductor.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/capacitor_initial_voltage.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/tx.cir")
  set_tests_properties(regression::structure PROPERTIES TIMEOUT 90)
  add_executable(josim-domain-regression domain_regression.cpp)
  target_link_libraries(josim-domain-regression PRIVATE josim)
  josim_instrument_target(josim-domain-regression)
  add_test(NAME regression::domains COMMAND josim-domain-regression)
  set_tests_properties(regression::domains PROPERTIES TIMEOUT 120 SKIP_RETURN_CODE 77)
  if(JOSIM_COVERAGE OR JOSIM_SANITIZERS) # 15 times slower
    set_tests_properties(regression::domains PROPERTIES TIMEOUT 900)
  endif()
  # Compares random circuits with the reference path. For development only; see docs/DEVELOPMENT.md.
  if(UNIX)
    add_executable(josim-domain-fuzz EXCLUDE_FROM_ALL domain_fuzz.cpp)
    target_link_libraries(josim-domain-fuzz PRIVATE josim)
    josim_instrument_target(josim-domain-fuzz)
  endif()
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  add_test(NAME regression::qualification
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_qualification.py)
  set_tests_properties(regression::qualification PROPERTIES TIMEOUT 30)
  add_test(NAME regression::gate
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/regression_gate.py
                   $<TARGET_FILE:josim-cli>)
  set_tests_properties(regression::gate PROPERTIES TIMEOUT 90)
  add_test(NAME regression::cli
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/regression_cli.py
                   $<TARGET_FILE:josim-cli>)
  set_tests_properties(regression::cli PROPERTIES TIMEOUT 90)
  add_test(NAME regression::accuracy
           COMMAND ${Python3_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/benchmarks/accuracy/run_accuracy.py
                   $<TARGET_FILE:josim-cli> --check)
  set_tests_properties(regression::accuracy PROPERTIES TIMEOUT 45)
  add_test(NAME regression::timestep
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_timestep.py
                   $<TARGET_FILE:josim-cli>)
  set_tests_properties(regression::timestep PROPERTIES TIMEOUT 90)
  add_executable(josim-junction-regression junction_numerics.cpp)
  target_link_libraries(josim-junction-regression PRIVATE josim)
  josim_instrument_target(josim-junction-regression)
  add_test(NAME regression::junction_numerics COMMAND josim-junction-regression)
  set_tests_properties(regression::junction_numerics PROPERTIES TIMEOUT 90)
  add_test(NAME regression::numerics
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/regression_numerics.py
                   $<TARGET_FILE:josim-cli>)
  set_tests_properties(regression::numerics PROPERTIES TIMEOUT 90)
  add_test(NAME regression::capacitor_ic
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_capacitor_ic.py
                   $<TARGET_FILE:josim-cli>)
  set_tests_properties(regression::capacitor_ic PROPERTIES TIMEOUT 45)
  add_test(NAME regression::nonlinear_inductor
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_nonlinear_inductor.py
                   $<TARGET_FILE:josim-cli>)
  set_tests_properties(regression::nonlinear_inductor PROPERTIES TIMEOUT 60)
  add_test(NAME regression::buffer
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/regression_buffer.py
                   $<TARGET_FILE:josim-cli>)
  set_tests_properties(regression::buffer PROPERTIES TIMEOUT 90)
  add_test(NAME regression::sweep
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_sweep.py
                   $<TARGET_FILE:josim-cli>)
  set_tests_properties(regression::sweep PROPERTIES TIMEOUT 90)
  add_test(NAME regression::installed_package
    COMMAND ${CMAKE_COMMAND}
      "-DTEST_SOURCE_DIR=${PROJECT_SOURCE_DIR}"
      "-DTEST_BINARY_DIR=${PROJECT_BINARY_DIR}"
      "-DTEST_CONFIG=$<CONFIG>"
      "-DTEST_GENERATOR=${CMAKE_GENERATOR}"
      "-DTEST_PLATFORM=${CMAKE_GENERATOR_PLATFORM}"
      "-DTEST_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
      "-DTEST_MSVC_RUNTIME_LIBRARY=${CMAKE_MSVC_RUNTIME_LIBRARY}"
      "-DTEST_OSX_ARCHITECTURES=${CMAKE_OSX_ARCHITECTURES}"
      "-DTEST_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}"
      -P "${PROJECT_SOURCE_DIR}/cmake/test_installed_package.cmake")
  set_tests_properties(regression::installed_package PROPERTIES TIMEOUT 90)
  if(WIN32 AND BUILD_SHARED_LIBS)
    # The C++ test executables are below test/<config>, away from josim.dll.
    # Scope DLL discovery to these test processes; do not alter the host PATH.
    set(josim_test_path "$<TARGET_FILE_DIR:josim>;$ENV{PATH}")
    string(REPLACE ";" "\\;" josim_test_path "${josim_test_path}")
    set_tests_properties(regression::library regression::functions regression::noise regression::junction_numerics regression::structure regression::domains regression::blocks regression::nodal
      PROPERTIES ENVIRONMENT "PATH=${josim_test_path}")
  endif()
endif()
