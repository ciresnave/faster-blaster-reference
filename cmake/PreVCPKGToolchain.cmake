# Pre-VCPKG Toolchain - loads BEFORE vcpkg.cmake to intercept flag injection
# This script runs before vcpkg.cmake, allowing us to set defaults that vcpkg respects

# Detect if we're using Clang (MinGW64 build)
if(CMAKE_C_COMPILER MATCHES "clang" OR DEFINED CLANG_COMPILER)
    # For non-MSVC compilers, disable DLL-specific linker flags
    # vcpkg will try to set these, but we'll override after loading
    set(CMAKE_EXE_LINKER_FLAGS "" CACHE STRING "Executable linker flags" FORCE)
    message(STATUS "PreVCPKG: Clang detected - clearing CMAKE_EXE_LINKER_FLAGS (will be overridden by vcpkg)")
    message(STATUS "PreVCPKG: Will remove DLL flags after vcpkg loads")
endif()

# Store original flag cleaning function to be called post-project
function(remove_dll_flags_from_rules)
    # This will be called after project() to clean up vcpkg-injected flags
    if(CMAKE_EXE_LINKER_FLAGS MATCHES "out-implib")
        message(STATUS "Removing DLL flags from CMAKE_EXE_LINKER_FLAGS")
        string(REGEX REPLACE "-Wl,--out-implib[^ ]*" "" CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
        string(REGEX REPLACE "-Wl,--major-image-version[^ ]*" "" CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
        string(REGEX REPLACE "-Wl,--minor-image-version[^ ]*" "" CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
        set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}" CACHE STRING "Executable linker flags" FORCE)
        message(STATUS "Cleaned CMAKE_EXE_LINKER_FLAGS = '${CMAKE_EXE_LINKER_FLAGS}'")
    endif()
endfunction()

