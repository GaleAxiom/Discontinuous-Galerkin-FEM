cmake_minimum_required(VERSION 3.12)
project(DGFEM_CPP VERSION 1.0.0 LANGUAGES CXX)

# Set C++ standard to C++20 for modern features
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# compile_commands.json, consumed by clang-tidy (see .clang-tidy and hooks/pre-commit) so it
# can resolve Trilinos/Kokkos/GMSH include paths the same way the real build does.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Trilinos: sole linear algebra dependency (see docs/TRILINOS.md for the build recipe --
# no prebuilt package exists for macOS ARM64, so it must be built from source).
find_package(Trilinos REQUIRED)
message(STATUS "Found Trilinos ${Trilinos_VERSION} at ${Trilinos_DIR}")

# Find GMSH
find_path(GMSH_INCLUDE_DIR gmsh.h)
find_library(GMSH_LIBRARY NAMES gmsh)

if(NOT GMSH_INCLUDE_DIR OR NOT GMSH_LIBRARY)
    message(FATAL_ERROR "GMSH not found")
endif()

message(STATUS "Found GMSH: ${GMSH_LIBRARY}")
message(STATUS "GMSH include dir: ${GMSH_INCLUDE_DIR}")

# Options for building examples and tests
option(BUILD_EXAMPLES "Build example programs" ON)
option(BUILD_TESTS "Build test programs" ON)
option(DGFEM_BUILD_BENCHMARKS "Build the opt-in micro-benchmarks (benchmarks/, not run by ctest)" OFF)
# Compile-time (not runtime) toggle for dgfem/profiling.hpp's DGFEM_SCOPED_TIMER instrumentation
# -- OFF by default so it's zero-overhead (the macro expands to nothing) in normal builds; flip
# on with -DDGFEM_ENABLE_PROFILING=ON to get a wall-clock breakdown report from any instrumented
# hot path (see dgfem::profiling::report()).
option(DGFEM_ENABLE_PROFILING "Enable internal wall-clock profiling instrumentation" OFF)
# ON by default to preserve current behavior/performance on this project's dev machines;
# -march=native makes the resulting Release binary non-portable (tied to the building CPU's
# instruction set), which is at odds with the install()/export targets below aiming at a
# redistributable package -- turn this OFF when building for distribution or a different
# target machine than the one compiling.
option(DGFEM_NATIVE_ARCH "Compile Release with -march=native (faster, but ties the binary to the build machine's CPU)" ON)

include(CTest)

if(BUILD_TESTS)
    enable_testing()
endif()

# Find GTest (for testing) - only if building tests
if(BUILD_TESTS)
    # Homebrew installs outside the default search path on macOS: /opt/homebrew on Apple
    # Silicon, /usr/local on Intel. Only add paths that actually exist, so this is a no-op on
    # Linux (where GTest is typically already on the system search path) rather than silently
    # depending on an Apple-Silicon-only layout.
    foreach(homebrew_prefix "/opt/homebrew" "/usr/local")
        if(EXISTS "${homebrew_prefix}")
            list(APPEND CMAKE_PREFIX_PATH "${homebrew_prefix}")
        endif()
    endforeach()
    find_package(GTest REQUIRED)
    if(NOT GTest_FOUND)
        message(FATAL_ERROR "Google Test not found")
    endif()
    message(STATUS "Found GTest")
endif()

# Include directories
include_directories(include)

# Collect source files. CONFIGURE_DEPENDS asks CMake to re-glob (and thus notice added/removed
# .cpp files) on the next build, not only on an explicit re-run of `cmake` -- most generators
# honor this, though it's not a hard guarantee (a build system that ignores it would still need
# a manual reconfigure, same as before this option existed).
file(GLOB_RECURSE DGFEM_SOURCES CONFIGURE_DEPENDS
    "src/*.cpp"
)

# Create library
add_library(dgfem ${DGFEM_SOURCES})

# Compiler warnings, on for every configuration (not just Release) so Debug/test builds catch
# them too. Not -Werror: this codebase predates enabling these, so promoting existing warnings
# to hard errors would need its own separate cleanup pass rather than being bundled here.
target_compile_options(dgfem PRIVATE -Wall -Wextra)

# Compiler optimization flags.
# Avoid -ffast-math / -ffinite-math-only: Release builds must preserve IEEE-754 NaN/Inf
# semantics so convergence monitors, admissibility checks, and residual guards cannot report
# convergence or accept steps on non-finite values.
target_compile_options(dgfem PRIVATE
    $<$<CONFIG:Release>:-O3 -fno-math-errno -fno-trapping-math>
    $<$<CONFIG:Release>:$<$<BOOL:${DGFEM_NATIVE_ARCH}>:-march=native>>
    $<$<CONFIG:Debug>:-O0 -g>
)

target_compile_definitions(dgfem PRIVATE
    $<$<CONFIG:Release>:NDEBUG>
)

# PUBLIC (not PRIVATE): dgfem/profiling.hpp's macro behavior must be consistent between the
# library build and every consumer (examples calling dgfem::profiling::report(), or wrapping
# their own code in DGFEM_SCOPED_TIMER) -- a PRIVATE define would leave the flag undefined in
# consuming translation units, silently reverting them to the always-no-op branch.
if(DGFEM_ENABLE_PROFILING)
    target_compile_definitions(dgfem PUBLIC DGFEM_ENABLE_PROFILING)
endif()

# Link libraries
target_link_libraries(dgfem
    PUBLIC
        Trilinos::all_libs
        ${GMSH_LIBRARY}
)

# Include directories for the library
target_include_directories(dgfem 
    PUBLIC 
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
        ${GMSH_INCLUDE_DIR}
)

# Compiler flags (removed GMSH_CFLAGS_OTHER as it's not available)

# Add examples (optional)
if(BUILD_EXAMPLES)
    include(cmake/DgfemExample.cmake)
    add_subdirectory(examples)
endif()

# Opt-in micro-benchmarks (not part of ctest)
if(DGFEM_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()

# Add tests (optional)
if(BUILD_TESTS)
    add_subdirectory(tests)
endif()

# Trilinos toolchain smoke test (Milestone 1 of the migration -- see docs/TRILINOS.md):
# proves Kokkos init + Tpetra assembly + Amesos2 solve work end to end, independent of the
# rest of the library. Keep it with the test build so BUILD_TESTS=OFF remains a library/examples
# configuration and does not unexpectedly add a test executable.
if(BUILD_TESTS)
    add_subdirectory(trilinos_smoke_test)
endif()

# Installation
install(TARGETS dgfem
    EXPORT dgfem-targets
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    RUNTIME DESTINATION bin
    INCLUDES DESTINATION include
)

install(DIRECTORY include/ DESTINATION include)

install(EXPORT dgfem-targets
    FILE dgfem-targets.cmake
    NAMESPACE dgfem::
    DESTINATION lib/cmake/dgfem
)

# Generate config file
include(CMakePackageConfigHelpers)
configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/dgfem-config.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/dgfem-config.cmake"
    INSTALL_DESTINATION lib/cmake/dgfem
)

install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/dgfem-config.cmake"
    DESTINATION lib/cmake/dgfem
)
