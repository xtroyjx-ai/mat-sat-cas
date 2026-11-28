# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Troy Jacobs

cmake_minimum_required(VERSION 3.25)
project(mat_sat_cas VERSION 0.2.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
# Optimisation level comes from CMAKE_BUILD_TYPE (so Debug / sanitizer builds work). -march=native
# makes binaries that crash with SIGILL on older CPUs, so it is opt-in
option(MAT_SAT_CAS_NATIVE "Compile with -march=native (non-portable binaries)" OFF)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-Wall -Wextra)
    if(MAT_SAT_CAS_NATIVE)
        add_compile_options(-march=native)
    endif()
elseif(MSVC)
    add_compile_options(/W4)
endif()

include(ProcessorCount)
ProcessorCount(MSC_NPROC)
if(MSC_NPROC EQUAL 0)
    set(MSC_NPROC 4)
endif()

include(FetchContent)
include(ExternalProject)

# 1. Header-only Boost.Interval & SymEngine
find_package(Boost 1.78 REQUIRED)
# SymEngine: use an installed copy if CMAKE_PREFIX_PATH finds one, otherwise build the pinned
# release into the build tree (static, Boost.Multiprecision integers: no GMP needed). This is what
# makes `pip install .` work on a machine without SymEngine.
find_package(SymEngine CONFIG QUIET)
if(NOT SymEngine_FOUND)
    message(STATUS "SymEngine not found: building v0.14.0 from source (takes a few minutes)")
    set(SYMENGINE_PREFIX ${CMAKE_BINARY_DIR}/external/symengine-install)
    set(SYMENGINE_LIB ${SYMENGINE_PREFIX}/lib/${CMAKE_STATIC_LIBRARY_PREFIX}symengine${CMAKE_STATIC_LIBRARY_SUFFIX})
    # Boost::headers is set by both FindBoost and BoostConfig; Boost_INCLUDE_DIRS not always
    get_target_property(MSC_BOOST_INC Boost::headers INTERFACE_INCLUDE_DIRECTORIES)
    ExternalProject_Add(
        symengine_ext
        GIT_REPOSITORY https://github.com/symengine/symengine.git
        GIT_TAG        fac9314c78f2809570494017efc6603befeb4eda # v0.14.0 (immutable commit pin)
        PREFIX         ${CMAKE_BINARY_DIR}/external/symengine
        CMAKE_ARGS     -DCMAKE_BUILD_TYPE=Release
                       -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
                       -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
                       -DCMAKE_INSTALL_PREFIX=${SYMENGINE_PREFIX}
                       -DCMAKE_INSTALL_LIBDIR=lib  # GNUInstallDirs picks lib64 on Fedora/RHEL/manylinux
                       -DCMAKE_POSITION_INDEPENDENT_CODE=ON
                       -DBUILD_SHARED_LIBS=OFF
                       -DINTEGER_CLASS=boostmp
                       -DBUILD_TESTS=OFF
                       -DBUILD_BENCHMARKS=OFF
                       -DWITH_SYMENGINE_THREAD_SAFE=OFF
                       -DBoost_INCLUDE_DIR=${MSC_BOOST_INC}
                       # SymEngine prepends -std=c++11 and the last -std wins; Boost >= 1.87 or so
                       # (e.g. Homebrew's) needs C++14 for Boost.Math / Multiprecision
                       -DCMAKE_CXX_FLAGS=-std=c++14
        BUILD_BYPRODUCTS ${SYMENGINE_LIB}
    )
    file(MAKE_DIRECTORY ${SYMENGINE_PREFIX}/include ${SYMENGINE_PREFIX}/include/symengine/utilities/cereal/include)
    add_library(symengine STATIC IMPORTED GLOBAL)
    set_target_properties(symengine PROPERTIES
        IMPORTED_LOCATION ${SYMENGINE_LIB}
        INTERFACE_INCLUDE_DIRECTORIES "${SYMENGINE_PREFIX}/include;${SYMENGINE_PREFIX}/include/symengine/utilities/cereal/include"
    )
    add_dependencies(symengine symengine_ext)
    set(SYMENGINE_INCLUDE_DIRS ${SYMENGINE_PREFIX}/include ${SYMENGINE_PREFIX}/include/symengine/utilities/cereal/include)
endif()

# 2. Spglib (use system/conda package if present, otherwise FetchContent v2.5.0)
find_package(Spglib CONFIG QUIET)
if(NOT Spglib_FOUND)
    FetchContent_Declare(
        Spglib
        GIT_REPOSITORY https://github.com/spglib/spglib.git
        GIT_TAG        e4531bb49371dce3e807c2095a4d9d9b7245c524 # v2.5.0 (immutable commit pin)
    )
    set(SPGLIB_SHARED_LIBS OFF CACHE BOOL "" FORCE)
    set(SPGLIB_WITH_TESTS OFF CACHE BOOL "" FORCE)
    set(SPGLIB_INSTALL OFF CACHE BOOL "" FORCE)  # Static and linked in: nothing to install
    FetchContent_MakeAvailable(Spglib)
endif()

# 3. CaDiCaL 2.1.3 (IPASIR-UP ExternalPropagator + FixedAssignmentListener)
# MAT_SAT_CAS_CADICAL_ROOT: reuse an existing build (a dir with include/cadical.hpp and
# lib/libcadical.a, e.g. <other build>/external/cadical) instead of cloning and compiling again
set(MAT_SAT_CAS_CADICAL_ROOT "" CACHE PATH "Prebuilt CaDiCaL (include/ + lib/); empty = build it")
if(MAT_SAT_CAS_CADICAL_ROOT)
    set(CADICAL_DIR ${MAT_SAT_CAS_CADICAL_ROOT})
    if(NOT EXISTS ${CADICAL_DIR}/lib/libcadical.a OR NOT EXISTS ${CADICAL_DIR}/include/cadical.hpp)
        message(FATAL_ERROR "MAT_SAT_CAS_CADICAL_ROOT=${CADICAL_DIR} lacks lib/libcadical.a or include/cadical.hpp")
    endif()
    add_library(cadical STATIC IMPORTED GLOBAL)
    set_target_properties(cadical PROPERTIES
        IMPORTED_LOCATION ${CADICAL_DIR}/lib/libcadical.a
        INTERFACE_INCLUDE_DIRECTORIES ${CADICAL_DIR}/include
    )
else()
    set(CADICAL_DIR ${CMAKE_BINARY_DIR}/external/cadical)
    # CaDiCaL ships a configure script and a Makefile, so it needs make even when this project is
    # built with Ninja (as pip does). Fail here with a clear message rather than mid-build
    find_program(MSC_MAKE NAMES make gmake)
    if(NOT MSC_MAKE)
        message(FATAL_ERROR "Building CaDiCaL needs 'make' (e.g. apt install make), or set "
                            "MAT_SAT_CAS_CADICAL_ROOT to a prebuilt CaDiCaL.")
    endif()
    ExternalProject_Add(
        cadical_ext
        GIT_REPOSITORY    https://github.com/arminbiere/cadical.git
        GIT_TAG           f13d74439a5b5c963ac5b02d05ce93a8098018b8 # rel-2.1.3 (immutable commit pin)
        PREFIX            ${CADICAL_DIR}
        # CaDiCaL compiles AND links with CXXFLAGS (its configure takes no LDFLAGS argument), so
        # sanitizer flags in CMAKE_CXX_FLAGS reach both steps
        CONFIGURE_COMMAND ./configure CXX=${CMAKE_CXX_COMPILER} "CXXFLAGS=-fPIC -O3 ${CMAKE_CXX_FLAGS}"
        BUILD_IN_SOURCE   1
        BUILD_COMMAND     ${MSC_MAKE} -j${MSC_NPROC}
        INSTALL_COMMAND   ${CMAKE_COMMAND} -E copy build/libcadical.a ${CADICAL_DIR}/lib/libcadical.a
                  COMMAND ${CMAKE_COMMAND} -E copy src/cadical.hpp ${CADICAL_DIR}/include/cadical.hpp
        # Declared so Ninja (used by pip / scikit-build-core) knows which rule produces it
        BUILD_BYPRODUCTS  ${CADICAL_DIR}/lib/libcadical.a
    )
    file(MAKE_DIRECTORY ${CADICAL_DIR}/include ${CADICAL_DIR}/lib)

    add_library(cadical STATIC IMPORTED GLOBAL)
    set_target_properties(cadical PROPERTIES
        IMPORTED_LOCATION ${CADICAL_DIR}/lib/libcadical.a
        INTERFACE_INCLUDE_DIRECTORIES ${CADICAL_DIR}/include
    )
    add_dependencies(cadical cadical_ext)
endif()

# 4. Core C++20 Library: libmat_sat_cas
add_library(mat_sat_cas_core STATIC
    src/sym_interval_vm.cpp
    src/symmetry_breaker.cpp
    src/engine.cpp
    src/stiffness_oracle.cpp
)
# Interval arithmetic needs the compiler to honour the FPU rounding mode: no constant folding of
# inexact operations and no sign-symmetric rewrites like -((-x) - y) -> x + y. PUBLIC, because every
# translation unit that does Ival arithmetic on the headers (tests, bindings, users) needs it too
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_compile_options(mat_sat_cas_core PUBLIC -frounding-math -fsignaling-nans)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag(-ffp-model=strict MSC_HAS_FP_MODEL_STRICT)
    target_compile_options(mat_sat_cas_core PUBLIC -frounding-math)
    if(MSC_HAS_FP_MODEL_STRICT)
        target_compile_options(mat_sat_cas_core PUBLIC -ffp-model=strict)
    endif()
elseif(MSVC)
    target_compile_options(mat_sat_cas_core PUBLIC /fp:strict)
endif()

target_include_directories(mat_sat_cas_core
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        ${SYMENGINE_INCLUDE_DIRS}
)
target_link_libraries(mat_sat_cas_core
    PUBLIC
        cadical
        Boost::headers
        symengine
        Spglib::symspg
)

# 5. Python Bindings via nanobind
option(MAT_SAT_CAS_BUILD_PYTHON "Build nanobind Python extension" ON)
if(MAT_SAT_CAS_BUILD_PYTHON)
    find_package(Python 3.10 COMPONENTS Interpreter Development.Module REQUIRED)
    find_package(nanobind CONFIG QUIET)
    if(NOT nanobind_FOUND)
        FetchContent_Declare(
            nanobind
            GIT_REPOSITORY https://github.com/wjakob/nanobind.git
            GIT_TAG        784efa2a0358a4dc5432c74f5685ee026e20f2b6 # v2.2.0 (immutable commit pin)
        )
        FetchContent_MakeAvailable(nanobind)
    endif()

    nanobind_add_module(_mat_sat_cas STABLE_ABI python/bindings.cpp)
    target_link_libraries(_mat_sat_cas PRIVATE mat_sat_cas_core)
    # Stage an importable package in the build tree: PYTHONPATH=<build>/python
    set(MSC_PY_STAGE ${CMAKE_BINARY_DIR}/python/mat_sat_cas)
    set_target_properties(_mat_sat_cas PROPERTIES LIBRARY_OUTPUT_DIRECTORY ${MSC_PY_STAGE})
    add_custom_command(TARGET _mat_sat_cas POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
                ${CMAKE_CURRENT_SOURCE_DIR}/python/mat_sat_cas/__init__.py ${MSC_PY_STAGE}/__init__.py
        COMMAND ${CMAKE_COMMAND} -E copy_directory
                ${CMAKE_CURRENT_SOURCE_DIR}/python/mat_sat_cas/examples ${MSC_PY_STAGE}/examples)
    install(TARGETS _mat_sat_cas LIBRARY DESTINATION mat_sat_cas)
endif()
# 6. Brute-force equivalence tests (ctest)
option(MAT_SAT_CAS_BUILD_TESTS "Build C++ equivalence tests" ON)
if(MAT_SAT_CAS_BUILD_TESTS)
    enable_testing()
    add_executable(test_equivalence tests/test_equivalence.cpp)
    target_link_libraries(test_equivalence PRIVATE mat_sat_cas_core)
    add_test(NAME equivalence COMMAND test_equivalence)
    add_executable(test_interval_vm tests/test_interval_vm.cpp)
    target_link_libraries(test_interval_vm PRIVATE mat_sat_cas_core)
    add_test(NAME interval_vm COMMAND test_interval_vm)
    add_executable(test_guards tests/test_guards.cpp)
    target_link_libraries(test_guards PRIVATE mat_sat_cas_core)
    add_test(NAME guards COMMAND test_guards)
    add_executable(test_large_cells tests/test_large_cells.cpp)
    target_link_libraries(test_large_cells PRIVATE mat_sat_cas_core)
    add_test(NAME large_cells COMMAND test_large_cells)
    if(TARGET _mat_sat_cas)
        add_test(NAME python_api
                 COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_python_api.py)
        set_tests_properties(python_api PROPERTIES ENVIRONMENT PYTHONPATH=${CMAKE_BINARY_DIR}/python)
        add_test(NAME stiffness_oracle
                 COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_stiffness_oracle.py)
        set_tests_properties(stiffness_oracle PROPERTIES ENVIRONMENT PYTHONPATH=${CMAKE_BINARY_DIR}/python)
    endif()
    add_executable(test_random_differential tests/test_random_differential.cpp)
    target_link_libraries(test_random_differential PRIVATE mat_sat_cas_core)
    add_test(NAME random_differential COMMAND test_random_differential 100 1)
endif()
