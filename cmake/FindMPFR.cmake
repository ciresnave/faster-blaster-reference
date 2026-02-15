# FindMPFR.cmake - Find Multiple Precision Floating-Point Reliable Library
# This module defines:
#  MPFR_FOUND        - if MPFR is found
#  MPFR_INCLUDE_DIRS - where to find mpfr.h
#  MPFR_LIBRARIES    - libraries to link against
#
# Priority: MSYS2 MinGW64 (Clang-compatible .a files) → vcpkg (MSVC ABI .lib files)

find_path(MPFR_INCLUDE_DIR
    NAMES mpfr.h
    PATHS
        C:/msys64/mingw64/include
        ${CMAKE_PREFIX_PATH}/include
        C:/libraries/vcpkg/installed/x64-windows/include
    NO_DEFAULT_PATH
)

find_library(MPFR_LIBRARY
    NAMES mpfr
    PATHS
        C:/msys64/mingw64/lib
        ${CMAKE_PREFIX_PATH}/lib
        C:/libraries/vcpkg/installed/x64-windows/lib
    NO_DEFAULT_PATH
)

if(MPFR_INCLUDE_DIR AND MPFR_LIBRARY)
    set(MPFR_FOUND TRUE)
    set(MPFR_INCLUDE_DIRS "${MPFR_INCLUDE_DIR}")
    set(MPFR_LIBRARIES "${MPFR_LIBRARY}")
    message(STATUS "✅ Found MPFR: ${MPFR_LIBRARY}")
    message(STATUS "   MPFR include: ${MPFR_INCLUDE_DIR}")
    # Get version if possible
    if(EXISTS "${MPFR_INCLUDE_DIR}/mpfr.h")
        file(READ "${MPFR_INCLUDE_DIR}/mpfr.h" MPFR_HEADER_CONTENT)
        string(REGEX MATCH "MPFR_VERSION_MAJOR +([0-9]+)" _ "${MPFR_HEADER_CONTENT}")
        if(CMAKE_MATCH_1)
            set(MPFR_VERSION_MAJOR "${CMAKE_MATCH_1}")
            string(REGEX MATCH "MPFR_VERSION_MINOR +([0-9]+)" _ "${MPFR_HEADER_CONTENT}")
            set(MPFR_VERSION_MINOR "${CMAKE_MATCH_1}")
            set(MPFR_VERSION "${MPFR_VERSION_MAJOR}.${MPFR_VERSION_MINOR}")
            message(STATUS "   MPFR version: ${MPFR_VERSION}")
        endif()
    endif()
else()
    set(MPFR_FOUND FALSE)
    if(MPFR_FIND_REQUIRED)
        message(FATAL_ERROR "MPFR not found - searched in: C:/msys64/mingw64, ${CMAKE_PREFIX_PATH}, C:/libraries/vcpkg")
    else()
        message(STATUS "⚠️  MPFR not found (optional) - searched in: C:/msys64/mingw64, ${CMAKE_PREFIX_PATH}, C:/libraries/vcpkg")
    endif()
endif()

mark_as_advanced(MPFR_INCLUDE_DIR MPFR_LIBRARY)
