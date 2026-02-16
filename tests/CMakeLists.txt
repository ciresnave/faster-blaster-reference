# Tests for BLAS/LAPACK Reference Implementation
# Comprehensive test suite for all 1288 operations

cmake_minimum_required(VERSION 3.15)
project(blas_lapack_tests)

# Enable testing
enable_testing()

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
if(NOT MSVC)
    target_link_libraries(test_common PUBLIC m)
endif()

# BLAS Level 1 tests
add_executable(test_blas_level1 test_blas_level1.c)
target_link_libraries(test_blas_level1 PRIVATE test_common faster_blaster_reference)
set_target_properties(test_blas_level1 PROPERTIES ENABLE_EXPORTS OFF)
add_test(NAME BLAS_Level1 COMMAND test_blas_level1)

# DROT test (validates dual-convention wrappers)
add_executable(test_drot test_drot.c)
target_link_libraries(test_drot PRIVATE test_common faster_blaster_reference)
add_test(NAME DROT_DualConvention COMMAND test_drot)

# BLAS Level 2 tests
add_executable(test_blas_level2 test_blas_level2.c)
target_link_libraries(test_blas_level2 PRIVATE test_common faster_blaster_reference)
add_test(NAME BLAS_Level2 COMMAND test_blas_level2)

# BLAS Level 3 tests
add_executable(test_blas_level3 test_blas_level3.c)
target_link_libraries(test_blas_level3 PRIVATE test_common faster_blaster_reference)
add_test(NAME BLAS_Level3 COMMAND test_blas_level3)

# LAPACK driver tests
add_executable(test_lapack_drivers test_lapack_drivers.c)
target_link_libraries(test_lapack_drivers PRIVATE test_common faster_blaster_reference)
add_test(NAME LAPACK_Drivers COMMAND test_lapack_drivers)

# LAPACK computational tests
add_executable(test_lapack_computational test_lapack_computational.c)
target_link_libraries(test_lapack_computational PRIVATE test_common faster_blaster_reference)
add_test(NAME LAPACK_Computational COMMAND test_lapack_computational)

# LAPACK auxiliary tests
add_executable(test_lapack_auxiliary test_lapack_auxiliary.c)
target_link_libraries(test_lapack_auxiliary PRIVATE test_common faster_blaster_reference)
add_test(NAME LAPACK_Auxiliary COMMAND test_lapack_auxiliary)

## Auto-discover granular generated tests under tests/blas_l2, tests/blas_l3, tests/lapack_tier1
file(GLOB_RECURSE FB_EXTRA_TEST_C_FILES RELATIVE ${CMAKE_SOURCE_DIR}/tests
    "blas_l2/test_*.c"
    "blas_l3/test_*.c"
    "lapack_tier1/test_*.c"
)

foreach(_c ${FB_EXTRA_TEST_C_FILES})
    # _c is path relative to tests/ (e.g. blas_l2/test_sgemv_basic.c)
    get_filename_component(_name_we ${_c} NAME_WE)
    set(_target ${_name_we})
    add_executable(${_target} ${CMAKE_SOURCE_DIR}/tests/${_c})
    target_include_directories(${_target} PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    # Link against the reference library when available
    if(TARGET faster_blaster_reference)
        target_link_libraries(${_target} PRIVATE test_common faster_blaster_reference)
    else()
        target_link_libraries(${_target} PRIVATE test_common)
    endif()
    add_test(NAME ${_target} COMMAND ${_target})
    if(_c MATCHES "^blas_l2/")
        set_tests_properties(${_target} PROPERTIES LABELS "blas_level2")
    elseif(_c MATCHES "^blas_l3/")
        set_tests_properties(${_target} PROPERTIES LABELS "blas_level3")
    elseif(_c MATCHES "^lapack_tier1/")
        set_tests_properties(${_target} PROPERTIES LABELS "lapack_tier1")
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
message(STATUS "  - BLAS Level 1 (56 operations)")
message(STATUS "  - BLAS Level 2 (74 operations)")
message(STATUS "  - BLAS Level 3 (27 operations)")
message(STATUS "  - LAPACK Drivers (246+ operations)")
message(STATUS "  - LAPACK Computational (484+ operations)")
message(STATUS "  - LAPACK Auxiliary (378+ operations)")
message(STATUS "  - Total: 1288 operations with comprehensive testing")
