# FindGMP.cmake - Find GNU Multiple Precision Arithmetic Library
# This module defines:
#  GMP_FOUND        - if GMP is found
#  GMP_INCLUDE_DIRS - where to find gmp.h
#  GMP_LIBRARIES    - libraries to link against
#
# Priority: MSYS2 MinGW64 (Clang-compatible .a files) → vcpkg (MSVC ABI .lib files)

find_path(GMP_INCLUDE_DIR
    NAMES gmp.h
    PATHS
        C:/msys64/mingw64/include
        ${CMAKE_PREFIX_PATH}/include
        C:/libraries/vcpkg/installed/x64-windows/include
    NO_DEFAULT_PATH
)

find_library(GMP_LIBRARY
    NAMES gmp
    PATHS
        C:/msys64/mingw64/lib
        ${CMAKE_PREFIX_PATH}/lib
        C:/libraries/vcpkg/installed/x64-windows/lib
    NO_DEFAULT_PATH
)

if(GMP_INCLUDE_DIR AND GMP_LIBRARY)
    set(GMP_FOUND TRUE)
    set(GMP_INCLUDE_DIRS "${GMP_INCLUDE_DIR}")
    set(GMP_LIBRARIES "${GMP_LIBRARY}")
    message(STATUS "✅ Found GMP: ${GMP_LIBRARY}")
    message(STATUS "   GMP include: ${GMP_INCLUDE_DIR}")
    # Get version if possible
    if(EXISTS "${GMP_INCLUDE_DIR}/gmp.h")
        file(READ "${GMP_INCLUDE_DIR}/gmp.h" GMP_HEADER_CONTENT)
        string(REGEX MATCH "__GMP_VERSION +([0-9]+)" _ "${GMP_HEADER_CONTENT}")
        if(CMAKE_MATCH_1)
            set(GMP_VERSION "${CMAKE_MATCH_1}")
            message(STATUS "   GMP version: ${GMP_VERSION}")
        endif()
    endif()
else()
    set(GMP_FOUND FALSE)
    if(GMP_FIND_REQUIRED)
        message(FATAL_ERROR "GMP not found - searched in: C:/msys64/mingw64, ${CMAKE_PREFIX_PATH}, C:/libraries/vcpkg")
    else()
        message(STATUS "⚠️  GMP not found (optional) - searched in: C:/msys64/mingw64, ${CMAKE_PREFIX_PATH}, C:/libraries/vcpkg")
    endif()
endif()

mark_as_advanced(GMP_INCLUDE_DIR GMP_LIBRARY)
