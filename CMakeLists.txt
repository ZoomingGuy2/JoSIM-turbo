cmake_minimum_required(VERSION 3.21 FATAL_ERROR)

if(POLICY CMP0091)
  cmake_policy(SET CMP0091 NEW)
  set(CMAKE_POLICY_DEFAULT_CMP0091 NEW)
endif()

project(JoSIM VERSION 0.1.0)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT DEFINED CMAKE_C_STANDARD)
  set(CMAKE_C_STANDARD 11)
endif()
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

option(SLU "Retired SuperLU selection (ON is unsupported)" OFF)
if(SLU)
  message(FATAL_ERROR "SuperLU backend has been retired. KLU is the supported solver; remove -DSLU=ON.")
endif()
option(USING_OPENMP "Retired parallel-processing placeholder (ON is unsupported)" OFF)
if(USING_OPENMP)
  message(FATAL_ERROR "The legacy OpenMP option is unsupported. Independent block workers are automatic; remove -DUSING_OPENMP=ON.")
endif()
option(BUILD_SHARED_LIBS "Build shared JoSIM (KLU dependencies remain static)" OFF)
option(MAKING_STATIC_BUILD "Build josim to be as static as possible" OFF)
if(MAKING_STATIC_BUILD)
  if(BUILD_SHARED_LIBS)
    message(FATAL_ERROR "BUILD_SHARED_LIBS and MAKING_STATIC_BUILD are mutually exclusive.")
  endif()
  set(BUILD_SHARED_LIBS OFF)
  if(MSVC)
    if(CMAKE_VERSION VERSION_LESS 3.15)
      message(FATAL_ERROR "Static Windows runtimes require CMake 3.15 or newer")
    endif()
    set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  endif()
endif()

include(${PROJECT_SOURCE_DIR}/cmake/verification.cmake)
# KLU is linked statically into either form of JoSIM. The legacy wrappers do
# not implement portable shared solver libraries (duplicate DLONG symbols).
set(josim_build_shared "${BUILD_SHARED_LIBS}")
set(BUILD_SHARED_LIBS OFF)
include(${PROJECT_SOURCE_DIR}/cmake/dependencies.cmake)
set(BUILD_SHARED_LIBS "${josim_build_shared}")
if(BUILD_SHARED_LIBS)
  foreach(component config amd btf colamd klu)
    set_target_properties(${component} PROPERTIES POSITION_INDEPENDENT_CODE ON)
  endforeach()
endif()
include(${PROJECT_SOURCE_DIR}/cmake/make_static_target.cmake)
include(${PROJECT_SOURCE_DIR}/cmake/warnings.cmake)
include(${PROJECT_SOURCE_DIR}/cmake/commit_hash.cmake)

set(JOSIM_VERSION_LABEL "${CMAKE_PROJECT_VERSION}" CACHE STRING "Displayed release version label")
add_definitions(-DVERSION="${JOSIM_VERSION_LABEL}")
if(MSVC)
  add_definitions(-D_CRT_SECURE_NO_WARNINGS)
  # Packets of four doubles are aligned to 32 bytes. Their library asks for a confirmation before it sorts such records.
  add_definitions(-D_ENABLE_EXTENDED_ALIGNED_STORAGE)
endif()
# Default to release
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# JoSIM library
# -------------

add_library(
  josim
  src/Capacitor.cpp
  src/CCCS.cpp
  src/CCVS.cpp
  src/CliOptions.cpp
  src/CurrentSource.cpp
  src/DrivenInductors.cpp
  src/DomainNetwork.cpp
  src/DomainPlan.cpp
  src/DomainRuntime.cpp
  src/CompactDevices.cpp
  src/BlockRuntime.cpp
  src/NodalReduction.cpp
  src/SymmetricSolve.cpp
  src/VectorMath.cpp
  src/NumericChecks.cpp
  src/Errors.cpp
  src/Function.cpp
  src/Inductor.cpp
  src/InitialState.cpp
  src/Input.cpp
  src/JJ.cpp
  src/Matrix.cpp
  src/Misc.cpp
  src/Model.cpp
  src/Netlist.cpp
  src/NonlinearInductor.cpp
  src/Output.cpp
  src/Parameters.cpp
  src/PhaseSource.cpp
  src/RelevantTrace.cpp
  src/Resistor.cpp
  src/Rng.cpp
  src/Simulation.cpp
  src/Transient.cpp
  src/TransmissionLine.cpp
  src/VCCS.cpp
  src/VCVS.cpp
  src/Verbose.cpp
  src/VoltageSource.cpp
  src/Noise.cpp
  src/Spread.cpp
  src/IV.cpp)

# Alias for projects including JoSIM
add_library(josim::josim ALIAS josim)

# Include directories
target_include_directories(
  josim PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
               $<INSTALL_INTERFACE:include>)

# Dependencies
target_link_libraries(josim PUBLIC suitesparse::klu)
target_compile_features(josim PUBLIC cxx_std_17)
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)
target_link_libraries(josim PRIVATE Threads::Threads)
if(NOT MSVC AND NOT APPLE)
  include(CheckCXXSourceCompiles)
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  set(filesystem_probe "#include <filesystem>\nint main() { return std::filesystem::exists(\".\") ? 0 : 1; }")
  check_cxx_source_compiles("${filesystem_probe}" JOSIM_FILESYSTEM_IN_STDLIB)
  if(NOT JOSIM_FILESYSTEM_IN_STDLIB)
    set(CMAKE_REQUIRED_LIBRARIES stdc++fs)
    check_cxx_source_compiles("${filesystem_probe}" JOSIM_FILESYSTEM_WITH_STDCXXFS)
    if(NOT JOSIM_FILESYSTEM_WITH_STDCXXFS)
      message(FATAL_ERROR "C++17 filesystem support could not be linked with this toolchain.")
    endif()
    target_link_libraries(josim PUBLIC stdc++fs)
  endif()
  cmake_pop_check_state()
endif()

# Use the system vector-math ABI only where the compiler, library and CPU
# dispatch support it. Other platforms keep the scalar implementation.
include(CheckCXXSourceCompiles)
include(CMakePushCheckState)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang"
   AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|amd64")
  cmake_push_check_state(RESET)
  set(CMAKE_REQUIRED_LIBRARIES mvec)
  check_cxx_source_compiles("#include <immintrin.h>
extern \"C\" __m256d _ZGVdN4v_sin(__m256d);
__attribute__((target(\"avx2\"))) int probe() { volatile double x=.1; __m256d y=_ZGVdN4v_sin(_mm256_set1_pd(x)); return _mm256_movemask_pd(y); }
int main() { return probe(); }" JOSIM_HAVE_VECTOR_SINE)
  cmake_pop_check_state()
  if(JOSIM_HAVE_VECTOR_SINE)
    target_compile_definitions(josim PRIVATE JOSIM_HAVE_VECTOR_SINE)
    target_link_libraries(josim PRIVATE mvec)
  endif()
endif()

cmake_push_check_state(RESET)
check_cxx_source_compiles("#include <charconv>
int main() { char buffer[32]; return int(std::to_chars(buffer, buffer + 32, 1.0, std::chars_format::scientific, 6).ec); }"
                         JOSIM_HAVE_FLOAT_TO_CHARS)
cmake_pop_check_state()
if(JOSIM_HAVE_FLOAT_TO_CHARS)
  target_compile_definitions(josim PRIVATE JOSIM_HAVE_FLOAT_TO_CHARS)
endif()

# Properties
set_target_properties(josim PROPERTIES POSITION_INDEPENDENT_CODE ON WINDOWS_EXPORT_ALL_SYMBOLS ON)
set(JOSIM_ABI_VERSION 13) # Options, statistics and results of the domain solver change public headers.
set_target_properties(josim PROPERTIES VERSION ${JOSIM_ABI_VERSION}.0.0 SOVERSION ${JOSIM_ABI_VERSION})
make_target_static(josim)
target_add_warnings(josim)
josim_instrument_target(josim)
# target_compile_features(josim PUBLIC cxx_std_20)

# JoSIM command line interface
# ----------------------------

# Where a * b + c must round the same way on every processor.
set(josim_no_contraction "")
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  set(josim_no_contraction -ffp-contract=off)
  if(CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
    set(josim_no_contraction /clang:-ffp-contract=off)
  endif()
endif()

add_executable(josim-cli src/josim.cpp)
add_executable(josim-worker src/worker.cpp src/PhaseEvents.cpp)
target_link_libraries(josim-worker PRIVATE josim suitesparse::klu)
make_target_static(josim-worker)
target_compile_options(josim-worker PRIVATE ${josim_no_contraction})
josim_instrument_target(josim-worker)
add_executable(phase-events-probe test/phase_events_probe.cpp src/PhaseEvents.cpp)
target_include_directories(phase-events-probe PRIVATE include)
target_compile_options(phase-events-probe PRIVATE ${josim_no_contraction})

# Dependencies
target_link_libraries(josim-cli PRIVATE josim)
target_link_libraries(josim-cli PRIVATE suitesparse::klu)

# Properties
make_target_static(josim-cli)
target_add_warnings(josim-cli)
josim_instrument_target(josim-cli)

# Default allocator: jemalloc reduces setup/allocation overhead for large
# netlists. The CLI and worker set a short dirty-page decay and zero muzzy decay
# so freed pages are returned promptly instead of inflating peak RSS. Set OFF
# to use the system allocator.
option(JOSIM_USE_JEMALLOC "Link jemalloc when available" ON)
# Release packaging sets this for the Linux shared-library bundle. The CLI and
# worker then resolve libjemalloc.so.2 from ../lib relative to their executable.
option(JOSIM_BUNDLE_JEMALLOC "Resolve bundled jemalloc from ../lib" OFF)
set(JOSIM_JEMALLOC_RUNTIME_LIBRARY "" CACHE FILEPATH "Bundled jemalloc runtime library to install")
if(JOSIM_USE_JEMALLOC)
  find_library(JEMALLOC_LIBRARY NAMES jemalloc)
  if(JEMALLOC_LIBRARY)
    target_link_libraries(josim-cli PRIVATE ${JEMALLOC_LIBRARY})
    target_link_libraries(josim-worker PRIVATE ${JEMALLOC_LIBRARY})
    target_compile_definitions(josim-cli PRIVATE JOSIM_HAS_JEMALLOC=1)
    target_compile_definitions(josim-worker PRIVATE JOSIM_HAS_JEMALLOC=1)
    target_sources(josim-cli PRIVATE src/JemallocConf.cpp)
    target_sources(josim-worker PRIVATE src/JemallocConf.cpp)
    if(JOSIM_BUNDLE_JEMALLOC AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
      set_target_properties(josim-cli PROPERTIES INSTALL_RPATH "$ORIGIN/../lib")
      set_target_properties(josim-worker PROPERTIES INSTALL_RPATH "$ORIGIN/../lib")
      if(JOSIM_JEMALLOC_RUNTIME_LIBRARY)
        install(FILES "${JOSIM_JEMALLOC_RUNTIME_LIBRARY}" DESTINATION lib)
      endif()
    endif()
  else()
    message(WARNING "JOSIM_USE_JEMALLOC is ON but libjemalloc was not found; using the system allocator")
  endif()
endif()

# Testing
# -------

# Neccesary includes
include(CTest)
include(${PROJECT_SOURCE_DIR}/cmake/integration_test.cmake)

# Enable testing
enable_testing()

# Add tests
add_subdirectory(test)

# Install
# -------

# Get install locations
include(GNUInstallDirs)
if(BUILD_SHARED_LIBS)
  if(APPLE)
    set_target_properties(josim-cli PROPERTIES INSTALL_RPATH "@loader_path/../${CMAKE_INSTALL_LIBDIR}")
  elseif(UNIX)
    set_target_properties(josim-cli PROPERTIES INSTALL_RPATH "\$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
  endif()
endif()

# Install headers
install(DIRECTORY include/JoSIM/
        DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/JoSIM/")

# Legacy dependency wrappers add an extra include/ directory during install.
# Provide their headers at the advertised prefix/include as well.
foreach(component config amd btf colamd klu)
  install(DIRECTORY "${CMakeSuiteSparse_SOURCE_DIR}/${component}/include/"
          DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
endforeach()

install(FILES LICENSE README.md CHANGELOG.md DESTINATION .)
install(DIRECTORY docs/ DESTINATION docs PATTERN "context" EXCLUDE)

# Install targets
install(
  TARGETS josim josim-cli josim-worker
  EXPORT josim-targets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  INCLUDES
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

install(
  EXPORT josim-targets
  FILE josim-targets.cmake
  NAMESPACE josim::
  DESTINATION share/josim/)

include(CMakePackageConfigHelpers)
configure_package_config_file(cmake/josim-config.cmake.in
  "${CMAKE_CURRENT_BINARY_DIR}/josim-config.cmake"
  INSTALL_DESTINATION share/josim)
write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/josim-config-version.cmake"
  VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/josim-config.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/josim-config-version.cmake"
        DESTINATION share/josim/)
