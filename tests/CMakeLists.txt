# Tests for BLAS/LAPACK Reference Implementation
# Comprehensive test suite for all 1288 operations

# Enable testing
enable_testing()

# Prevent CMake from generating --out-implib flags for test executables on Windows
# (lld-link doesn't support this GNU/MinGW linker option)
set(CMAKE_EXECUTABLE_ENABLE_EXPORTS OFF)
set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS OFF)

# Include directories
include_directories(${CMAKE_CURRENT_SOURCE_DIR})
include_directories(${CMAKE_SOURCE_DIR}/include)

# The faster_blaster_reference library should be built by the parent project
# If not found, provide helpful error message
if(NOT TARGET faster_blaster_reference)
    message(FATAL_ERROR "faster_blaster_reference target not found. "
            "Make sure to build from the project root with: "
            "mkdir build && cd build && cmake .. && cmake --build .")
endif()

# Common test library
add_library(test_common test_common.c)

# Handle math library (Windows doesn't have -lm)
if(UNIX)
    target_link_libraries(test_common PUBLIC m)
endif()

# On Windows with Clang, link the compiler-rt builtins so all tests get
# __mulsc3/__muldc3 and other complex-math helpers from the static library.
if(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    execute_process(
        COMMAND ${CMAKE_C_COMPILER} --rtlib=compiler-rt -print-libgcc-file-name
        OUTPUT_VARIABLE CLANG_RT_BUILTINS
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    if(EXISTS "${CLANG_RT_BUILTINS}")
        message(STATUS "Linking clang_rt builtins: ${CLANG_RT_BUILTINS}")
        target_link_libraries(test_common PUBLIC "${CLANG_RT_BUILTINS}")
    else()
        message(WARNING "clang_rt.builtins not found; complex-math tests may fail to link")
    endif()
endif()

# ============================================================================
# NOTE: test_blas_level1, test_blas_level2, test_blas_level1_extended, and
# test_blas_level2_extended are all defined in the root CMakeLists.txt with
# special Ninja+Windows handling to avoid linker flag conflicts.
# ============================================================================

# BLAS Level 3 tests
add_executable(test_blas_level3 test_blas_level3.c)
set_property(TARGET test_blas_level3 PROPERTY ENABLE_EXPORTS OFF)
target_link_libraries(test_blas_level3 PRIVATE test_common faster_blaster_reference)
if(TARGET patch_ninja)
    add_dependencies(test_blas_level3 patch_ninja)
endif()
add_test(NAME BLAS_Level3 COMMAND test_blas_level3)

# LAPACK driver tests (if available)
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_lapack_drivers.c")
    add_executable(test_lapack_drivers test_lapack_drivers.c)
    set_property(TARGET test_lapack_drivers PROPERTY ENABLE_EXPORTS OFF)
    target_link_libraries(test_lapack_drivers PRIVATE test_common faster_blaster_reference)
    if(TARGET patch_ninja)
        add_dependencies(test_lapack_drivers patch_ninja)
    endif()
    add_test(NAME LAPACK_Drivers COMMAND test_lapack_drivers)
endif()

# LAPACK computational tests (if available)
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_lapack_computational.c")
    add_executable(test_lapack_computational test_lapack_computational.c)
    set_property(TARGET test_lapack_computational PROPERTY ENABLE_EXPORTS OFF)
    target_link_libraries(test_lapack_computational PRIVATE test_common faster_blaster_reference)
    if(TARGET patch_ninja)
        add_dependencies(test_lapack_computational patch_ninja)
    endif()
    add_test(NAME LAPACK_Computational COMMAND test_lapack_computational)
endif()

# LAPACK auxiliary tests (if available)
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_lapack_auxiliary.c")
    add_executable(test_lapack_auxiliary test_lapack_auxiliary.c)
    set_property(TARGET test_lapack_auxiliary PROPERTY ENABLE_EXPORTS OFF)
    target_link_libraries(test_lapack_auxiliary PRIVATE test_common faster_blaster_reference)
    if(TARGET patch_ninja)
        add_dependencies(test_lapack_auxiliary patch_ninja)
    endif()
    add_test(NAME LAPACK_Auxiliary COMMAND test_lapack_auxiliary)
endif()

## Auto-discover granular generated tests under tests/blas_l1, tests/blas_l2, tests/blas_l3,
## tests/lapack_tier1, tests/lapack_drivers, tests/lapack_computational, tests/lapack_auxiliary
message(STATUS "[DEBUG-GLOB] CMAKE_CURRENT_SOURCE_DIR = ${CMAKE_CURRENT_SOURCE_DIR}")
file(GLOB_RECURSE FB_EXTRA_TEST_C_FILES CONFIGURE_DEPENDS RELATIVE ${CMAKE_SOURCE_DIR}/tests
    "blas_l1/test_*.c"
    "blas_l2/test_*.c"
    "blas_l3/test_*.c"
    "lapack_tier1/test_*.c"
    "lapack_drivers/test_*.c"
    "lapack_computational/test_*.c"
    "lapack_auxiliary/test_*.c"
    # Phase 2: Extended operations
    "math_ext/test_*.c"
    "precision/test_*.c"
    "rng/test_*.c"
    "unified/test_*.c"
    "sparse/test_*.c"
    "fft/test_*.c"
    "parallel/test_*.c"
    # Phase 3: Section 10-18 extended operations
    "dnn/test_*.c"
    "stats/test_*.c"
    "tensor/test_*.c"
    "lpgemm/test_*.c"
    "geodl/test_*.c"
    "chem/test_*.c"
    "scalapack/test_*.c"
)
message(STATUS "[DEBUG-GLOB] Found ${FB_EXTRA_TEST_C_FILES}")
list(LENGTH FB_EXTRA_TEST_C_FILES _n_extra)
message(STATUS "[DEBUG-GLOB] Total extra test files: ${_n_extra}")

set(FB_SEEN_TEST_TARGETS "")

foreach(_c ${FB_EXTRA_TEST_C_FILES})
    # _c is path relative to tests/ (e.g. blas_l2/test_sgemv_basic.c)
    get_filename_component(_name_we ${_c} NAME_WE)
    set(_target ${_name_we})
    list(FIND FB_SEEN_TEST_TARGETS "${_target}" _target_seen_idx)
    if(_target_seen_idx GREATER -1)
        get_filename_component(_target_dir ${_c} DIRECTORY)
        string(REPLACE "/" "_" _target_dir_suffix "${_target_dir}")
        set(_target "${_target}_${_target_dir_suffix}")
    else()
        list(APPEND FB_SEEN_TEST_TARGETS "${_target}")
    endif()
    add_executable(${_target} ${CMAKE_SOURCE_DIR}/tests/${_c})
    set_property(TARGET ${_target} PROPERTY ENABLE_EXPORTS OFF)
    target_include_directories(${_target} PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    if(TARGET patch_ninja)
        add_dependencies(${_target} patch_ninja)
    endif()
    # Link against the reference library when available
    if(TARGET faster_blaster_reference)
        target_link_libraries(${_target} PRIVATE test_common faster_blaster_reference)
    else()
        target_link_libraries(${_target} PRIVATE test_common)
    endif()
    # test_common already propagates the resolved compiler-rt builtins path.
    add_test(NAME ${_target} COMMAND ${_target})
    if(_c MATCHES "^blas_l1/")
        set_tests_properties(${_target} PROPERTIES LABELS "blas_level1")
    elseif(_c MATCHES "^blas_l2/")
        set_tests_properties(${_target} PROPERTIES LABELS "blas_level2")
    elseif(_c MATCHES "^blas_l3/")
        set_tests_properties(${_target} PROPERTIES LABELS "blas_level3")
    elseif(_c MATCHES "^lapack_tier1/")
        set_tests_properties(${_target} PROPERTIES LABELS "lapack_tier1")
    elseif(_c MATCHES "^lapack_drivers/")
        set_tests_properties(${_target} PROPERTIES LABELS "lapack_drivers")
    elseif(_c MATCHES "^lapack_computational/")
        set_tests_properties(${_target} PROPERTIES LABELS "lapack_computational")
    elseif(_c MATCHES "^lapack_auxiliary/")
        set_tests_properties(${_target} PROPERTIES LABELS "lapack_auxiliary")
    elseif(_c MATCHES "^math_ext/")
        set_tests_properties(${_target} PROPERTIES LABELS "math_ext")
    elseif(_c MATCHES "^precision/")
        set_tests_properties(${_target} PROPERTIES LABELS "precision")
    elseif(_c MATCHES "^rng/")
        set_tests_properties(${_target} PROPERTIES LABELS "rng")
    elseif(_c MATCHES "^unified/")
        set_tests_properties(${_target} PROPERTIES LABELS "unified")
    elseif(_c MATCHES "^sparse/")
        set_tests_properties(${_target} PROPERTIES LABELS "sparse")
    elseif(_c MATCHES "^fft/")
        set_tests_properties(${_target} PROPERTIES LABELS "fft")
    elseif(_c MATCHES "^parallel/")
        set_tests_properties(${_target} PROPERTIES LABELS "parallel")
    elseif(_c MATCHES "^dnn/")
        set_tests_properties(${_target} PROPERTIES LABELS "dnn")
    elseif(_c MATCHES "^stats/")
        set_tests_properties(${_target} PROPERTIES LABELS "stats")
    elseif(_c MATCHES "^tensor/")
        set_tests_properties(${_target} PROPERTIES LABELS "tensor")
    elseif(_c MATCHES "^lpgemm/")
        set_tests_properties(${_target} PROPERTIES LABELS "lpgemm")
    elseif(_c MATCHES "^geodl/")
        set_tests_properties(${_target} PROPERTIES LABELS "geodl")
    elseif(_c MATCHES "^chem/")
        set_tests_properties(${_target} PROPERTIES LABELS "chem")
    elseif(_c MATCHES "^scalapack/")
        set_tests_properties(${_target} PROPERTIES LABELS "scalapack")
        # ScaLAPACK tests pull in LAPACK ops transitively; duplicate definitions
        # exist across lapack/auxiliary, computational, and drivers directories.
        # Use /force:multiple to allow lld-link to proceed with first definition.
        if(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
            target_link_options(${_target} PRIVATE -Wl,/force:multiple)
        endif()
    endif()
endforeach()

# Sanitize linker flags for Ninja+Clang on Windows: remove GNU-style import-lib flags
if(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang" AND CMAKE_GENERATOR STREQUAL "Ninja")
    message(STATUS "[NINJA FIX] Sanitizing test target linker flags for Clang+Ninja on Windows")

    # Clean global linker variables too (best-effort)
    if(DEFINED CMAKE_EXE_LINKER_FLAGS)
        string(REGEX REPLACE "-Wl,--out-implib,[^ ]+" "" CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
        string(REGEX REPLACE "-Wl,--major-image-version,[^ ]+" "" CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
        string(REGEX REPLACE "-Wl,--minor-image-version,[^ ]+" "" CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
        string(REGEX REPLACE "  +" " " CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
        set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}" CACHE STRING "Executable linker flags" FORCE)
    endif()

    # Iterate targets in this directory and strip problematic flags from LINK_FLAGS / LINK_OPTIONS
    get_property(_local_targets DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY BUILDSYSTEM_TARGETS)
    foreach(_t ${_local_targets})
        if(TARGET ${_t})
            # LINK_FLAGS property (string)
            get_target_property(_lf ${_t} LINK_FLAGS)
            if(_lf)
                string(REGEX REPLACE "-Wl,--out-implib,[^ ]+" "" _lf "${_lf}")
                string(REGEX REPLACE "-Wl,--major-image-version,[^ ]+" "" _lf "${_lf}")
                string(REGEX REPLACE "-Wl,--minor-image-version,[^ ]+" "" _lf "${_lf}")
                string(REGEX REPLACE "  +" " " _lf "${_lf}")
                set_target_properties(${_t} PROPERTIES LINK_FLAGS "${_lf}")
            endif()

            # LINK_OPTIONS property (list) - coerce to string for regex replace then restore
            get_target_property(_lo ${_t} LINK_OPTIONS)
            if(_lo)
                # LINK_OPTIONS may be a list; join into string
                string(REPLACE ";" " " _lo_str "${_lo}")
                string(REGEX REPLACE "-Wl,--out-implib,[^ ]+" "" _lo_str "${_lo_str}")
                string(REGEX REPLACE "-Wl,--major-image-version,[^ ]+" "" _lo_str "${_lo_str}")
                string(REGEX REPLACE "-Wl,--minor-image-version,[^ ]+" "" _lo_str "${_lo_str}")
                string(REGEX REPLACE "  +" " " _lo_str "${_lo_str}")
                # convert back to semicolon-separated list
                string(REPLACE " " ";" _lo_fixed "${_lo_str}")
                set_target_properties(${_t} PROPERTIES LINK_OPTIONS "${_lo_fixed}")
            endif()
        endif()
    endforeach()
endif()

message(STATUS "Test suite configured successfully")
message(STATUS "  - BLAS Level 1 (56 operations + individual tests)")
message(STATUS "  - BLAS Level 2 (74 operations)")
message(STATUS "  - BLAS Level 3 (27 operations)")
message(STATUS "  - LAPACK Drivers (246+ operations)")
message(STATUS "  - LAPACK Computational (484+ operations)")
message(STATUS "  - LAPACK Auxiliary (378+ operations)")
message(STATUS "  - DNN (Section 13: convolution, pooling, activations, norms, RNN, attention)")
message(STATUS "  - Statistics & ML (Sections 14-15: splines, stats, regression, clustering)")
message(STATUS "  - Low-precision GEMM (Section 16: FP32/BF16/INT8, batch, fused)")
message(STATUS "  - Geometric DL (Section 17: spherical harmonics, SO(3), equivariant ops)")
message(STATUS "  - Chemistry (Section 18: neighbor lists, Coulomb, dispersion, Ewald/PME)")
message(STATUS "  - Total: 1248+ operations with comprehensive testing")


add_executable(test_missing_extensions test_missing_extensions.c)
target_include_directories(test_missing_extensions PRIVATE \/tests \/include)
target_link_libraries(test_missing_extensions PRIVATE test_common faster_blaster_reference)
add_test(NAME test_missing_extensions COMMAND test_missing_extensions)
set_property(TARGET test_missing_extensions PROPERTY ENABLE_EXPORTS OFF)
if(TARGET patch_ninja)
    add_dependencies(test_missing_extensions patch_ninja)
endif()

add_executable(test_judge_missing test_judge_missing.c)
target_include_directories(test_judge_missing PRIVATE \/tests \/include)
target_link_libraries(test_judge_missing PRIVATE test_common faster_blaster_reference)
add_test(NAME test_judge_missing COMMAND test_judge_missing)
set_property(TARGET test_judge_missing PROPERTY ENABLE_EXPORTS OFF)
if(TARGET patch_ninja)
    add_dependencies(test_judge_missing patch_ninja)
endif()
