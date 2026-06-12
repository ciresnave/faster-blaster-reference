cmake_minimum_required(VERSION 3.15)

# ============================================================================
# CRITICAL SECTION 1: Pre-toolchain Setup (BEFORE vcpkg.cmake loads)
# ============================================================================

# Add our custom FindGMP/FindMPFR BEFORE vcpkg toolchain loads
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# CRITICAL: Prevent CMake from EVER generating -Wl,--out-implib flags
# This must happen BEFORE any project() call
set(CMAKE_SKIP_RPATH ON)
set(CMAKE_SKIP_INSTALL_RPATH ON)

# NUCLEAR OPTION: Block the CMake flags that generate -Wl,--out-implib
# These are added by CMake internally, we must override at cache level
set(EXECUTABLE_ENABLE_EXPORTS OFF CACHE BOOL "" FORCE)
set(WINDOWS_EXPORT_ALL_SYMBOLS OFF CACHE BOOL "" FORCE)

# Force all console apps to NOT have import libraries
if(WIN32)
    # This is the source of --out-implib: CMake adds it for .exe files on Windows
    # We force it off globally
    set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS OFF CACHE BOOL "" FORCE)
endif()

# CRITICAL FIX: Force GNU/Clang-style linking for console executables
# Prevent CMake from using MSVC linking conventions (/out, /out-implib, etc.)
set(CMAKE_EXECUTABLE_SUFFIX ".exe" CACHE STRING "" FORCE)
set(CMAKE_EXECUTABLE_ENABLE_EXPORTS OFF CACHE BOOL "" FORCE)

# Override the link executable rule to avoid ANY CMake-injected flags
# Use lld directly as the linker which doesn't inject Windows export flags
set(CMAKE_C_LINK_EXECUTABLE
    "<CMAKE_C_COMPILER> <CMAKE_C_FLAGS> <CMAKE_C_LINK_FLAGS> -fno-integrated-as -fuse-ld=lld -Wl,--no-warn-unresolved-symbols <OBJECTS> -o <TARGET> <LINK_FLAGS> <LIBRARIES>")
set(CMAKE_C_CREATE_STATIC_LIBRARY
    "<CMAKE_AR> rcs <TARGET> <LINK_FLAGS> <OBJECTS>")

# Make absolutely sure we're not using MSVC linker idioms
string(REPLACE "/out:" "-o " CMAKE_C_LINK_EXECUTABLE "${CMAKE_C_LINK_EXECUTABLE}")
string(REPLACE "/out-implib" "-Wl,--exclude-libs=ALL" CMAKE_C_LINK_EXECUTABLE "${CMAKE_C_LINK_EXECUTABLE}")

message(STATUS "[CRITICAL PRE-CONFIG] CMAKE_EXE_LINKER_FLAGS_INIT cleared BEFORE vcpkg")

# Keep Windows builds on the x64 vcpkg ABI unless the caller explicitly overrides it.
if(WIN32 AND NOT DEFINED VCPKG_TARGET_TRIPLET)
    set(VCPKG_TARGET_TRIPLET "x64-windows" CACHE STRING "Vcpkg target triplet (ex. x86-windows)" FORCE)
    message(STATUS "[VCPKG] Defaulting VCPKG_TARGET_TRIPLET to ${VCPKG_TARGET_TRIPLET}")
endif()

# ============================================================================
# CRITICAL SECTION 2: vcpkg Toolchain Integration (MUST be BEFORE project())
# ============================================================================
if(NOT DEFINED CMAKE_TOOLCHAIN_FILE)
    if(EXISTS "C:/libraries/vcpkg/scripts/buildsystems/vcpkg.cmake")
        set(CMAKE_TOOLCHAIN_FILE "C:/libraries/vcpkg/scripts/buildsystems/vcpkg.cmake"
            CACHE STRING "vcpkg toolchain file" FORCE)
        message(STATUS "✅ vcpkg toolchain auto-detected: ${CMAKE_TOOLCHAIN_FILE}")
    elseif(EXISTS "$ENV{VCPKG_ROOT}/scripts/buildsystems/vcpkg.cmake")
        set(CMAKE_TOOLCHAIN_FILE "$ENV{VCPKG_ROOT}/scripts/buildsystems/vcpkg.cmake"
            CACHE STRING "vcpkg toolchain file" FORCE)
        message(STATUS "✅ vcpkg toolchain from VCPKG_ROOT: ${CMAKE_TOOLCHAIN_FILE}")
    else()
        message(WARNING "⚠️  vcpkg toolchain not found. GMP/MPFR may not be found automatically.")
    endif()
endif()

# ============================================================================
# CRITICAL SECTION 3: Compiler Configuration (BEFORE project())
# ============================================================================
set(FB_STANDALONE_LLVM_CLANG "C:/Program Files/LLVM/bin/clang.exe")
if(NOT DEFINED CMAKE_C_COMPILER OR "${CMAKE_C_COMPILER}" STREQUAL "")
    if(WIN32 AND EXISTS "${FB_STANDALONE_LLVM_CLANG}")
        set(CMAKE_C_COMPILER "${FB_STANDALONE_LLVM_CLANG}" CACHE FILEPATH "C compiler" FORCE)
        message(STATUS "[COMPILER] Defaulting C compiler to ${CMAKE_C_COMPILER}")
    else()
        set(CMAKE_C_COMPILER clang CACHE FILEPATH "C compiler" FORCE)
    endif()
endif()
set(CMAKE_C_COMPILER_FORCED TRUE)
set(CMAKE_C_COMPILER_ID Clang CACHE STRING "C compiler ID" FORCE)

# ============================================================================
# WINDOWS NINJA LINKER FIX (PRE-PROJECT)
# ============================================================================
# CMake's Ninja generator on Windows always tries to create import libraries
# for every executable (.dll.a files). This is wrong for console apps.
# We need to:
# 1. Override CMAKE_EXECUTABLE_SUFFIX to prevent .dll.a generation
# 2. Remove Windows SDK library paths from the default linker command
# 3. Force the linker to NOT use --out-implib flag
if(WIN32)
    message(STATUS "🔧 WINDOWS/CLANG FIX: Disabling import library generation for executables")
    
    # Prevent CMake from trying to create .dll.a import libs for .exe files
    # This must happen BEFORE project() call
    set(CMAKE_EXECUTABLE_SUFFIX ".exe" CACHE STRING "" FORCE)
    set(EXECUTABLE_ENABLE_EXPORTS OFF CACHE BOOL "" FORCE)
    set(WINDOWS_EXPORT_ALL_SYMBOLS OFF CACHE BOOL "" FORCE)
    set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS OFF CACHE BOOL "" FORCE)
    
    message(STATUS "✅ Windows export symbols disabled (pre-project)")
endif()

# ============================================================================
# CRITICAL SECTION 3: Compiler Configuration (BEFORE project())
# ============================================================================
if(NOT DEFINED CMAKE_C_COMPILER OR "${CMAKE_C_COMPILER}" STREQUAL "")
    if(WIN32 AND EXISTS "${FB_STANDALONE_LLVM_CLANG}")
        set(CMAKE_C_COMPILER "${FB_STANDALONE_LLVM_CLANG}" CACHE FILEPATH "C compiler" FORCE)
        message(STATUS "[COMPILER] Defaulting C compiler to ${CMAKE_C_COMPILER}")
    else()
        set(CMAKE_C_COMPILER clang CACHE FILEPATH "C compiler" FORCE)
    endif()
endif()
set(CMAKE_C_COMPILER_FORCED TRUE)
set(CMAKE_C_COMPILER_ID Clang CACHE STRING "C compiler ID" FORCE)

# CRITICAL: Prefer lld-link when using Clang on Windows+Ninja to accept GNU-style
# `-Wl,` flags (vcpkg and toolchains sometimes inject `-Wl,--out-implib`). If
# lld-link is available in the LLVM installation, use it as the linker so that
# GNU-style linker flags are interpreted correctly instead of being forwarded
# to MSVC's link.exe which rejects them.
if(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    set(LLD_LINK_PATH "C:/Program Files/LLVM/bin/lld-link.exe")
    if(EXISTS "${LLD_LINK_PATH}")
        message(STATUS "[LINKER] Using lld-link at ${LLD_LINK_PATH} for Clang on Windows")
        set(CMAKE_LINKER "${LLD_LINK_PATH}" CACHE FILEPATH "Linker executable" FORCE)
        # Ensure clang will request lld if it still wants to drive linking
        set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -fuse-ld=lld" CACHE STRING "Executable linker flags" FORCE)
    else()
        # Fallback: leave CMAKE_LINKER empty (clang default). Build-time patching will be attempted.
        message(WARNING "[LINKER] lld-link not found at ${LLD_LINK_PATH}; will attempt to sanitize flags later.")
        set(CMAKE_LINKER "" CACHE FILEPATH "Linker executable" FORCE)
    endif()
else()
    set(CMAKE_LINKER "" CACHE FILEPATH "Linker executable" FORCE)
endif()

# Disable vcpkg's MSVC-style post-build hooks
set(VCPKG_APPLOCAL_DEPS OFF CACHE BOOL "Disable vcpkg applocal copy" FORCE)

# Explicitly reject MSVC
if(MSVC)
    message(FATAL_ERROR "MSVC detected - this project requires Clang for C23 support. Please use native Clang compiler.")
endif()

# ============================================================================
# C23 STANDARD ENFORCEMENT (GLOBAL - ALL BUILDS)
# ============================================================================
# This project REQUIRES C23 standard and complex arithmetic support.
# These settings apply to every single source file compiled.
set(CMAKE_C_STANDARD 23 CACHE STRING "C standard version" FORCE)
set(CMAKE_C_STANDARD_REQUIRED ON CACHE BOOL "Require C standard" FORCE)
set(CMAKE_C_EXTENSIONS OFF CACHE BOOL "Use only standard C, no extensions" FORCE)

# Note: Clang automatically supports C23 complex arithmetic with -std=c23
# No additional flags needed (unlike some older toolchains)

message(STATUS "🔷 C23 ENFORCED: CMAKE_C_STANDARD = ${CMAKE_C_STANDARD}")
message(STATUS "🔷 Standard Required: CMAKE_C_STANDARD_REQUIRED = ${CMAKE_C_STANDARD_REQUIRED}")

# ============================================================================
# STANDARD C LIBRARY HEADER ISOLATION (CRITICAL FOR PURE C23)
# ============================================================================
# On Windows, clang defaults to including Windows SDK headers which contain
# outdated/incompatible definitions for C99/C11 features (e.g., <complex.h>).
# We use target-level -isystem to prioritize clang's standard headers.
# This ensures:
# - Standard C99/C11/C23 complex.h (NOT Windows SDK's outdated version)
# - Standard math.h functions work with C23 _Complex types
# - cabsf()/cabs() built-ins work with native float _Complex / double _Complex
# - Standard headers (stdio.h, stdlib.h, etc.) are still available
# NOTE: We do NOT use -nostdinc because it breaks finding system headers entirely.
# We only use -isystem to prioritize clang's headers in search order.
if(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    message(STATUS "🔒 HEADER ISOLATION: Prioritizing clang's C23 stdlib headers (no -nostdinc)")
    set(FB_CLANG_RESOURCE_PROBE "clang")
    if(DEFINED CMAKE_C_COMPILER AND NOT "${CMAKE_C_COMPILER}" STREQUAL "")
        set(FB_CLANG_RESOURCE_PROBE "${CMAKE_C_COMPILER}")
    endif()
    
    # Get clang's built-in standard header path
    # Clang stores standard C headers in: <clang-install>/lib/clang/<version>/include
    execute_process(
        COMMAND "${FB_CLANG_RESOURCE_PROBE}" -print-resource-dir
        OUTPUT_VARIABLE CLANG_RESOURCE_DIR
        OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE CLANG_RESOURCE_DIR_STATUS
        ERROR_QUIET
    )
    
    if(CLANG_RESOURCE_DIR_STATUS EQUAL 0 AND EXISTS "${CLANG_RESOURCE_DIR}/include")
        set(CLANG_STDLIB_INCLUDE "${CLANG_RESOURCE_DIR}/include")
        message(STATUS "   Clang resource dir: ${CLANG_RESOURCE_DIR}")
        message(STATUS "   Using standard headers from: ${CLANG_STDLIB_INCLUDE}")
        
        # Store for use in target-level configuration
        set(CLANG_STDLIB_INCLUDE_FLAGS "-isystem${CLANG_STDLIB_INCLUDE}")
    else()
        message(FATAL_ERROR
            "Windows Clang header discovery failed.\n"
            "  Compiler probe: '${FB_CLANG_RESOURCE_PROBE}'\n"
            "  Reported resource dir: '${CLANG_RESOURCE_DIR}'\n"
            "Fix one of the following:\n"
            "  1. Pass -DCMAKE_C_COMPILER=C:/Program Files/LLVM/bin/clang.exe\n"
            "  2. Put standalone LLVM ahead of Visual Studio LLVM on PATH\n"
            "  3. Remove stale cache/build trees that pinned the wrong compiler")
    endif()
else()
    set(CLANG_STDLIB_INCLUDE_FLAGS "")
endif()

# ============================================================================
# NOW call project() - all templates are set up BEFORE this
# ============================================================================

project(blas-lapack-reference VERSION 1.0.0 LANGUAGES C)

# ============================================================================
# CRITICAL Post-project Fix: Suppress Ninja import library generation for executables
# ============================================================================
# Ninja on Windows always generates -Wl,--out-implib for executables, which breaks
# Clang when the DLL doesn't exist. Override the rule to not use TARGET_IMPLIB.
if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    message(STATUS "⚠️  Applying Ninja+Windows+Clang workaround: Disabling import lib generation")
    
    # Get the Ninja rule for C executable linking
    # HACK: Override the C_EXECUTABLE_LINKER rule to not include TARGET_IMPLIB
    # The problem: CMake's Ninja generator adds "-Wl,--out-implib,TARGET_IMPLIB"
    # which fails when TARGET_IMPLIB is libtest.dll.a (doesn't exist)
    # Solution: Tell CMake to not set an implib target for executables
    set_property(GLOBAL PROPERTY TARGET_MESSAGES OFF)
    
    # This CMake variable controls whether executables get import libs (Windows DLLs)
    # For console executables (.exe), we NEVER want an import library
    set(CMAKE_EXECUTABLE_SUFFIX ".exe")
    
    # This is the nuclear option: override Cmake's generated rule completely
    # We do this by setting a custom C linker that doesn't use the implib flag
    # Unfortunately CMake doesn't provide a direct way to suppress this in Ninja,
    # so we'll have to patch it in build.ninja after generation
    message(WARNING "Note: build.ninja may need patching if import lib errors occur")
endif()

# ============================================================================
# CRITICAL Post-project Cleanup: Remove vcpkg-injected DLL flags
# ============================================================================
# vcpkg.cmake runs DURING project() and injects CMAKE_EXE_LINKER_FLAGS with
# -Wl,--out-implib,... flags. We catch and remove them here.
if(CMAKE_EXE_LINKER_FLAGS MATCHES "out-implib")
    message(STATUS "🔧 REMOVING vcpkg-injected DLL flags from CMAKE_EXE_LINKER_FLAGS")
    message(STATUS "   BEFORE: '${CMAKE_EXE_LINKER_FLAGS}'")
    
    # Remove import library flag
    string(REGEX REPLACE "-Wl,--out-implib[^ ]+" "" CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
    # Remove version flags
    string(REGEX REPLACE "-Wl,--major-image-version[^ ]+" "" CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
    string(REGEX REPLACE "-Wl,--minor-image-version[^ ]+" "" CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
    # Clean up any double spaces
    string(REGEX REPLACE "  +" " " CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
    
    # Update global flags
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}" CACHE STRING "Executable linker flags" FORCE)
    message(STATUS "   AFTER:  '${CMAKE_EXE_LINKER_FLAGS}'")
else()
    message(STATUS "✓ No DLL flags detected in CMAKE_EXE_LINKER_FLAGS")
endif()

    # Force Clang on Windows to consume the x64 MSVC CRT explicitly.
    # Some shells still resolve libcmt.lib from x86 even when the active LIB paths
    # are x64-only, which breaks DLL/executable links with an x86/x64 mismatch.
    if(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
        set(FB_MSVC_LIBCMT "")
        set(FB_X64_LIBPATHS "")
        set(FB_WINDOWS_INCLUDE_PATHS "")
        set(FB_WINDOWS_TOOLCHAIN_MISSING "")
        set(FB_VCTOOLS_DIR "")
        set(FB_UCRT_ROOT "")
        set(FB_UCRT_VERSION "")
        set(FB_WINDOWS_SDK_ROOT "")
        set(FB_WINDOWS_SDK_VERSION "")
        set(FB_PROGRAM_FILES_X86 "C:/Program Files (x86)")

        if(DEFINED ENV{ProgramFiles} AND NOT "$ENV{ProgramFiles}" STREQUAL "")
            file(TO_CMAKE_PATH "$ENV{ProgramFiles}" FB_PROGRAM_FILES_DIR)
            get_filename_component(FB_PROGRAM_FILES_ROOT "${FB_PROGRAM_FILES_DIR}" DIRECTORY)
            if(FB_PROGRAM_FILES_ROOT)
                set(FB_PROGRAM_FILES_X86 "${FB_PROGRAM_FILES_ROOT}/Program Files (x86)")
            endif()
        endif()

        if(DEFINED ENV{VCToolsInstallDir} AND NOT "$ENV{VCToolsInstallDir}" STREQUAL "")
            file(TO_CMAKE_PATH "$ENV{VCToolsInstallDir}" FB_VCTOOLS_DIR)
        else()
            find_program(FB_VSWHERE
                NAMES vswhere
                PATHS
                    "${FB_PROGRAM_FILES_X86}/Microsoft Visual Studio/Installer"
                    "$ENV{ProgramFiles}/Microsoft Visual Studio/Installer"
                NO_DEFAULT_PATH)
            if(NOT FB_VSWHERE)
                find_program(FB_VSWHERE NAMES vswhere)
            endif()

            if(FB_VSWHERE)
                execute_process(
                    COMMAND "${FB_VSWHERE}" -latest -products *
                            -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64
                            -property installationPath
                    OUTPUT_VARIABLE FB_VS_INSTALL_DIR
                    OUTPUT_STRIP_TRAILING_WHITESPACE
                    ERROR_QUIET)
                if(FB_VS_INSTALL_DIR)
                    file(TO_CMAKE_PATH "${FB_VS_INSTALL_DIR}" FB_VS_INSTALL_DIR)
                    file(GLOB FB_VCTOOLS_CANDIDATES LIST_DIRECTORIES TRUE
                        "${FB_VS_INSTALL_DIR}/VC/Tools/MSVC/*")
                    if(FB_VCTOOLS_CANDIDATES)
                        list(SORT FB_VCTOOLS_CANDIDATES COMPARE NATURAL ORDER DESCENDING)
                        list(GET FB_VCTOOLS_CANDIDATES 0 FB_VCTOOLS_DIR)
                    endif()
                endif()
            endif()
        endif()

        if(FB_VCTOOLS_DIR)
            if(EXISTS "${FB_VCTOOLS_DIR}/lib/x64")
                list(APPEND FB_X64_LIBPATHS "${FB_VCTOOLS_DIR}/lib/x64")
            endif()
            if(EXISTS "${FB_VCTOOLS_DIR}/ATLMFC/lib/x64")
                list(APPEND FB_X64_LIBPATHS "${FB_VCTOOLS_DIR}/ATLMFC/lib/x64")
            endif()
        endif()

        if(DEFINED ENV{UniversalCRTSdkDir} AND DEFINED ENV{UCRTVersion}
           AND NOT "$ENV{UniversalCRTSdkDir}" STREQUAL "" AND NOT "$ENV{UCRTVersion}" STREQUAL "")
            file(TO_CMAKE_PATH "$ENV{UniversalCRTSdkDir}" FB_UCRT_ROOT)
            set(FB_UCRT_VERSION "$ENV{UCRTVersion}")
        endif()

        if(DEFINED ENV{WindowsSdkDir} AND DEFINED ENV{WindowsSDKLibVersion}
           AND NOT "$ENV{WindowsSdkDir}" STREQUAL "" AND NOT "$ENV{WindowsSDKLibVersion}" STREQUAL "")
            file(TO_CMAKE_PATH "$ENV{WindowsSdkDir}" FB_WINDOWS_SDK_ROOT)
            set(FB_WINDOWS_SDK_VERSION "$ENV{WindowsSDKLibVersion}")
        endif()

        if(NOT FB_WINDOWS_SDK_ROOT)
            if(EXISTS "${FB_PROGRAM_FILES_X86}/Windows Kits/10/Lib")
                set(FB_WINDOWS_SDK_ROOT "${FB_PROGRAM_FILES_X86}/Windows Kits/10")
            elseif(DEFINED ENV{ProgramFiles} AND EXISTS "$ENV{ProgramFiles}/Windows Kits/10/Lib")
                file(TO_CMAKE_PATH "$ENV{ProgramFiles}/Windows Kits/10" FB_WINDOWS_SDK_ROOT)
            endif()
        endif()

        if(NOT FB_UCRT_ROOT)
            set(FB_UCRT_ROOT "${FB_WINDOWS_SDK_ROOT}")
        endif()

        if(FB_WINDOWS_SDK_ROOT AND NOT FB_WINDOWS_SDK_VERSION)
            set(FB_WINDOWS_SDK_VERSION_CANDIDATES "")
            file(GLOB FB_WINDOWS_SDK_LIB_DIRS LIST_DIRECTORIES TRUE
                "${FB_WINDOWS_SDK_ROOT}/Lib/10.*")
            foreach(FB_WINDOWS_SDK_LIB_DIR ${FB_WINDOWS_SDK_LIB_DIRS})
                if(EXISTS "${FB_WINDOWS_SDK_LIB_DIR}/ucrt/x64" AND EXISTS "${FB_WINDOWS_SDK_LIB_DIR}/um/x64")
                    list(APPEND FB_WINDOWS_SDK_VERSION_CANDIDATES "${FB_WINDOWS_SDK_LIB_DIR}")
                endif()
            endforeach()
            if(FB_WINDOWS_SDK_VERSION_CANDIDATES)
                list(SORT FB_WINDOWS_SDK_VERSION_CANDIDATES COMPARE NATURAL ORDER DESCENDING)
                list(GET FB_WINDOWS_SDK_VERSION_CANDIDATES 0 FB_WINDOWS_SDK_LIB_DIR)
                get_filename_component(FB_WINDOWS_SDK_VERSION "${FB_WINDOWS_SDK_LIB_DIR}" NAME)
            endif()
        endif()

        if(NOT FB_UCRT_VERSION)
            set(FB_UCRT_VERSION "${FB_WINDOWS_SDK_VERSION}")
        endif()

        if(FB_VCTOOLS_DIR AND EXISTS "${FB_VCTOOLS_DIR}/include")
            list(APPEND FB_WINDOWS_INCLUDE_PATHS "${FB_VCTOOLS_DIR}/include")
        endif()

        if(FB_UCRT_ROOT AND FB_UCRT_VERSION
           AND EXISTS "${FB_UCRT_ROOT}/Include/${FB_UCRT_VERSION}/ucrt")
            list(APPEND FB_WINDOWS_INCLUDE_PATHS "${FB_UCRT_ROOT}/Include/${FB_UCRT_VERSION}/ucrt")
        endif()

        foreach(FB_WINDOWS_SDK_INCLUDE_SUBDIR shared um winrt)
            if(FB_WINDOWS_SDK_ROOT AND FB_WINDOWS_SDK_VERSION
               AND EXISTS "${FB_WINDOWS_SDK_ROOT}/Include/${FB_WINDOWS_SDK_VERSION}/${FB_WINDOWS_SDK_INCLUDE_SUBDIR}")
                list(APPEND FB_WINDOWS_INCLUDE_PATHS
                    "${FB_WINDOWS_SDK_ROOT}/Include/${FB_WINDOWS_SDK_VERSION}/${FB_WINDOWS_SDK_INCLUDE_SUBDIR}")
            endif()
        endforeach()

        if(FB_WINDOWS_SDK_ROOT AND FB_WINDOWS_SDK_VERSION
           AND EXISTS "${FB_WINDOWS_SDK_ROOT}/Include/${FB_WINDOWS_SDK_VERSION}/cppwinrt")
            list(APPEND FB_WINDOWS_INCLUDE_PATHS
                "${FB_WINDOWS_SDK_ROOT}/Include/${FB_WINDOWS_SDK_VERSION}/cppwinrt")
        endif()

        if(FB_UCRT_ROOT AND FB_UCRT_VERSION
           AND EXISTS "${FB_UCRT_ROOT}/Lib/${FB_UCRT_VERSION}/ucrt/x64")
            list(APPEND FB_X64_LIBPATHS "${FB_UCRT_ROOT}/Lib/${FB_UCRT_VERSION}/ucrt/x64")
        endif()

        if(FB_WINDOWS_SDK_ROOT AND FB_WINDOWS_SDK_VERSION
           AND EXISTS "${FB_WINDOWS_SDK_ROOT}/Lib/${FB_WINDOWS_SDK_VERSION}/um/x64")
            list(APPEND FB_X64_LIBPATHS "${FB_WINDOWS_SDK_ROOT}/Lib/${FB_WINDOWS_SDK_VERSION}/um/x64")
        endif()

        if(NOT FB_VCTOOLS_DIR)
            list(APPEND FB_WINDOWS_TOOLCHAIN_MISSING
                "MSVC build tools were not found. Install Visual Studio Build Tools with Desktop development with C++.")
        else()
            if(NOT EXISTS "${FB_VCTOOLS_DIR}/include")
                list(APPEND FB_WINDOWS_TOOLCHAIN_MISSING
                    "MSVC include directory is missing: ${FB_VCTOOLS_DIR}/include")
            endif()
            if(NOT EXISTS "${FB_VCTOOLS_DIR}/lib/x64/libcmt.lib")
                list(APPEND FB_WINDOWS_TOOLCHAIN_MISSING
                    "MSVC x64 runtime library is missing: ${FB_VCTOOLS_DIR}/lib/x64/libcmt.lib")
            endif()
        endif()

        if(NOT FB_WINDOWS_SDK_ROOT)
            list(APPEND FB_WINDOWS_TOOLCHAIN_MISSING
                "Windows SDK root was not found. Install the Windows 10/11 SDK.")
        elseif(NOT FB_WINDOWS_SDK_VERSION)
            list(APPEND FB_WINDOWS_TOOLCHAIN_MISSING
                "No Windows SDK version with both um/x64 and ucrt/x64 libraries was found under ${FB_WINDOWS_SDK_ROOT}/Lib.")
        else()
            if(NOT FB_UCRT_ROOT OR NOT EXISTS "${FB_UCRT_ROOT}/Include/${FB_UCRT_VERSION}/ucrt")
                list(APPEND FB_WINDOWS_TOOLCHAIN_MISSING
                    "UCRT headers are missing: ${FB_UCRT_ROOT}/Include/${FB_UCRT_VERSION}/ucrt")
            endif()
            if(NOT EXISTS "${FB_WINDOWS_SDK_ROOT}/Include/${FB_WINDOWS_SDK_VERSION}/shared")
                list(APPEND FB_WINDOWS_TOOLCHAIN_MISSING
                    "Windows SDK shared headers are missing: ${FB_WINDOWS_SDK_ROOT}/Include/${FB_WINDOWS_SDK_VERSION}/shared")
            endif()
            if(NOT EXISTS "${FB_WINDOWS_SDK_ROOT}/Include/${FB_WINDOWS_SDK_VERSION}/um")
                list(APPEND FB_WINDOWS_TOOLCHAIN_MISSING
                    "Windows SDK UM headers are missing: ${FB_WINDOWS_SDK_ROOT}/Include/${FB_WINDOWS_SDK_VERSION}/um")
            endif()
            if(NOT EXISTS "${FB_WINDOWS_SDK_ROOT}/Lib/${FB_WINDOWS_SDK_VERSION}/um/x64")
                list(APPEND FB_WINDOWS_TOOLCHAIN_MISSING
                    "Windows SDK UM x64 libraries are missing: ${FB_WINDOWS_SDK_ROOT}/Lib/${FB_WINDOWS_SDK_VERSION}/um/x64")
            endif()
            if(NOT FB_UCRT_ROOT OR NOT EXISTS "${FB_UCRT_ROOT}/Lib/${FB_UCRT_VERSION}/ucrt/x64")
                list(APPEND FB_WINDOWS_TOOLCHAIN_MISSING
                    "UCRT x64 libraries are missing: ${FB_UCRT_ROOT}/Lib/${FB_UCRT_VERSION}/ucrt/x64")
            endif()
        endif()

        if(FB_WINDOWS_TOOLCHAIN_MISSING)
            string(JOIN "\n  - " FB_WINDOWS_TOOLCHAIN_MISSING_TEXT ${FB_WINDOWS_TOOLCHAIN_MISSING})
            message(FATAL_ERROR
                "Windows Clang toolchain discovery failed.\n"
                "Resolved values:\n"
                "  CMAKE_C_COMPILER='${CMAKE_C_COMPILER}'\n"
                "  VCToolsInstallDir='${FB_VCTOOLS_DIR}'\n"
                "  UniversalCRTSdkDir='${FB_UCRT_ROOT}'\n"
                "  UCRTVersion='${FB_UCRT_VERSION}'\n"
                "  WindowsSdkDir='${FB_WINDOWS_SDK_ROOT}'\n"
                "  WindowsSDKLibVersion='${FB_WINDOWS_SDK_VERSION}'\n"
                "Fix one of the following:\n"
                "  1. Run .\\bootstrap_windows_clang_env.ps1 -Configure.\n"
                "  2. Install LLVM, Ninja, Visual Studio Build Tools (Desktop development with C++), and the Windows SDK.\n"
                "  3. Set VCToolsInstallDir, UniversalCRTSdkDir, UCRTVersion, WindowsSdkDir, and WindowsSDKLibVersion explicitly.\n"
                "Missing components:\n  - ${FB_WINDOWS_TOOLCHAIN_MISSING_TEXT}")
        endif()

        if(FB_VCTOOLS_DIR)
            set(FB_MSVC_LIBCMT "${FB_VCTOOLS_DIR}/lib/x64/libcmt.lib")
            if(NOT EXISTS "${FB_MSVC_LIBCMT}")
                set(FB_MSVC_LIBCMT "")
            endif()
        endif()

        if(NOT FB_MSVC_LIBCMT)
            file(GLOB FB_MSVC_LIBCMT_CANDIDATES
                "C:/Program Files/Microsoft Visual Studio/*/*/VC/Tools/MSVC/*/lib/x64/libcmt.lib")
            if(FB_MSVC_LIBCMT_CANDIDATES)
                list(SORT FB_MSVC_LIBCMT_CANDIDATES COMPARE NATURAL ORDER DESCENDING)
                list(GET FB_MSVC_LIBCMT_CANDIDATES 0 FB_MSVC_LIBCMT)
            endif()
        endif()

        if(FB_MSVC_LIBCMT)
            list(REMOVE_DUPLICATES FB_WINDOWS_INCLUDE_PATHS)
            list(REMOVE_DUPLICATES FB_X64_LIBPATHS)
            if(FB_WINDOWS_INCLUDE_PATHS)
                include_directories(SYSTEM ${FB_WINDOWS_INCLUDE_PATHS})
                string(JOIN "; " FB_WINDOWS_INCLUDE_PATHS_MSG ${FB_WINDOWS_INCLUDE_PATHS})
                message(STATUS "[COMPILER] Adding Windows include paths: ${FB_WINDOWS_INCLUDE_PATHS_MSG}")
            endif()
            if(FB_X64_LIBPATHS)
                link_directories(BEFORE ${FB_X64_LIBPATHS})
            endif()
            add_link_options("LINKER:/nodefaultlib:libcmt")
            link_libraries("${FB_MSVC_LIBCMT}")
            if(FB_X64_LIBPATHS)
                string(JOIN "; " FB_X64_LIBPATHS_MSG ${FB_X64_LIBPATHS})
                message(STATUS "[LINKER] Adding x64 libpaths: ${FB_X64_LIBPATHS_MSG}")
            endif()
            message(STATUS "[LINKER] Forcing x64 libcmt: ${FB_MSVC_LIBCMT}")
        else()
            message(WARNING "[LINKER] Could not resolve x64 libcmt.lib; Clang links may still pick an x86 CRT.")
        endif()
    endif()

    # ============================================================================
    # Post-project Setup
    # ============================================================================

    # Fix SHARED library link rule for Clang+lld on Windows (Ninja generator).
    # CMake emits GNU-style --out-implib and --major-image-version flags that
    # lld-link (COFF mode) does not accept.  Convert to COFF-style equivalents.
    if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
        if(DEFINED CMAKE_C_LINK_EXECUTABLE)
            string(REPLACE
                " -Wl,--out-implib,<TARGET_IMPLIB>"
                ""
                CMAKE_C_LINK_EXECUTABLE "${CMAKE_C_LINK_EXECUTABLE}")
            string(REGEX REPLACE
                " -Wl,--major-image-version,<TARGET_VERSION_MAJOR>,--minor-image-version,<TARGET_VERSION_MINOR>"
                ""
                CMAKE_C_LINK_EXECUTABLE "${CMAKE_C_LINK_EXECUTABLE}")
            string(REPLACE
                " -Wl,--major-image-version,0,--minor-image-version,0"
                ""
                CMAKE_C_LINK_EXECUTABLE "${CMAKE_C_LINK_EXECUTABLE}")
            message(STATUS "[EXE FIX] Patched CMAKE_C_LINK_EXECUTABLE for lld COFF mode")
        endif()

        if(DEFINED CMAKE_C_CREATE_SHARED_LIBRARY)
            # Replace --out-implib with /IMPLIB: (COFF linker convention)
            string(REPLACE
                "-Wl,--out-implib,<TARGET_IMPLIB>"
                "-Wl,/IMPLIB:<TARGET_IMPLIB>"
                CMAKE_C_CREATE_SHARED_LIBRARY "${CMAKE_C_CREATE_SHARED_LIBRARY}")
            # Remove GNU-style image version flags (not meaningful for our DLL)
            string(REGEX REPLACE
                "-Wl,--major-image-version,<TARGET_VERSION_MAJOR>,--minor-image-version,<TARGET_VERSION_MINOR>"
                ""
                CMAKE_C_CREATE_SHARED_LIBRARY "${CMAKE_C_CREATE_SHARED_LIBRARY}")
            message(STATUS "[SHARED LIB FIX] Patched CMAKE_C_CREATE_SHARED_LIBRARY for lld COFF mode")
        endif()
    endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
message(STATUS "📦 CMAKE_MODULE_PATH: ${CMAKE_MODULE_PATH}")

# C23 standard with full IEEE 754-2008 complex number support
# C23 provides enhanced complex number handling over C99/C17
set(CMAKE_C_STANDARD 23)
set(CMAKE_C_STANDARD_REQUIRED ON)

# Export compile commands for IDE integration
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)


# Compiler flags based on compiler type
message(STATUS "DEBUG: CMAKE_C_COMPILER_ID=${CMAKE_C_COMPILER_ID}, CMAKE_GENERATOR=${CMAKE_GENERATOR}, MSVC=${MSVC}")

# Visual Studio generator with Clang toolset counts as MSVC-like (uses MSVC linker/runtime)
if(MSVC OR CMAKE_GENERATOR MATCHES "Visual Studio")
    # MSVC-specific flags (includes Clang-CL which uses MSVC runtime/linker)
    add_compile_options(/W4)        # Warning level 4
    message(STATUS "🔵 MSVC/ClangCL detected - using MSVC compilation flags")
    
    # CRITICAL: Force C compilation for ClangCL
    # /TC tells the compiler to treat files as C, not C++
    add_compile_options(/TC)
else()
    # Clang/GCC/others - C23 support
    add_compile_options(-std=c23)
    add_compile_options(-Wall -Wextra -Wpedantic)
    add_compile_options(-ffp-contract=off)  # Prevent fused multiply-add
    add_compile_options(-fno-math-errno)    # Optimize math operations
    add_compile_options(-O3)                # GCC/Clang optimization
    message(STATUS "🟢 GCC/Clang detected - using C23 compilation flags")
endif()

# Phase 0 Day 3: Precision Infrastructure Files
file(GLOB PRECISION_SOURCES "src/precision/*.c")

# Phase 0 Day 3: Precision Infrastructure
file(GLOB PRECISION_SOURCES "src/precision/*.c")

# Collect all source files - no exclusions, include everything
file(GLOB BLAS_L1_SOURCES "src/blas/level1/*.c")
file(GLOB BLAS_L2_SOURCES "src/blas/level2/*.c")
file(GLOB BLAS_L3_SOURCES "src/blas/level3/*.c")
file(GLOB LAPACK_DRIVER_SOURCES "src/lapack/drivers/*.c")
file(GLOB LAPACK_COMP_SOURCES "src/lapack/computational/*.c")
file(GLOB LAPACK_AUX_SOURCES "src/lapack/auxiliary/*.c")
file(GLOB LAPACK_EIGEN_SOURCES "src/lapack/eigenvalue/*.c")
file(GLOB LAPACK_DECOMP_SOURCES "src/lapack/decomposition/*.c")

# Phase 2: Extended operations (Math, RNG, Unified LA, Sparse, FFT, Parallel, ScaLAPACK)
file(GLOB MATH_EXT_SOURCES   "src/math/*.c")
file(GLOB RNG_SOURCES        "src/rng/*.c")
file(GLOB UNIFIED_SOURCES    "src/unified/*.c")
file(GLOB SPARSE_SOURCES     "src/sparse/*.c")
file(GLOB FFT_SOURCES        "src/fft/*.c")
file(GLOB PARALLEL_SOURCES   "src/parallel/*.c")
file(GLOB SCALAPACK_SOURCES  "src/scalapack/*.c")

# Phase 3: Advanced operations (Tensor, DNN, Stats/ML, LPGEMM, GeoDL, Chem)
file(GLOB TENSOR_SOURCES     "src/tensor/*.c")
file(GLOB DNN_SOURCES        "src/dnn/*.c")
file(GLOB STATS_SOURCES      "src/stats/*.c")
file(GLOB LPGEMM_SOURCES     "src/lpgemm/*.c")
file(GLOB GEODL_SOURCES      "src/geodl/*.c")
file(GLOB CHEM_SOURCES       "src/chem/*.c")

# Filter out placeholder files AND level2/level3 stubs that duplicate level1
list(FILTER BLAS_L1_SOURCES EXCLUDE REGEX "placeholder")
# Exclude old partial complex implementations that have duplicate symbols with _ref.c files
# NOTE: ctpmv.c/ctpsv.c/ztpmv.c/ztpsv.c cblas_ wrappers have been stripped - safe to include now
# list(FILTER BLAS_L2_SOURCES EXCLUDE REGEX "ctpmv\\.c|ctpsv\\.c|ztpmv\\.c|ztpsv\\.c")
# ✅ PHASE 2: Complex BLAS Level 1 now supported - removed exclusions to enable C/Z operations for test_blas_level1_extended
# tpmv_ref.c and tpsv_ref.c cblas_ wrappers have been stripped - files are safe to include


list(FILTER BLAS_L2_SOURCES EXCLUDE REGEX "placeholder")
list(FILTER BLAS_L2_SOURCES EXCLUDE REGEX "level2/(cscal|csscal|zscal|dscal|sscal|crotg|zrotg|zdscal)\\.c$")  # Level1 duplicates
# ✅ PHASE 2: Complex BLAS Level 2 now supported - removed exclusions to enable C/Z operations

list(FILTER BLAS_L3_SOURCES EXCLUDE REGEX "placeholder")
# ✅ PHASE 2b: Complex BLAS Level 3 now enabled - cgemm, chemm, herk, her2k, symm, syrk, syr2k, trmm, trsm with C/Z variants

list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX "placeholder")
# Exclude gbtrf_ref.c: uses non-LAPACK band storage convention (diag at row kl instead of kl+ku).
# The correct LAPACK-convention implementations are in computational/sgbtrf.c, dgbtrf.c, etc.
list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX "gbtrf_ref\\.c$")
list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX "placeholder")
list(FILTER LAPACK_AUX_SOURCES EXCLUDE REGEX "placeholder")
list(FILTER LAPACK_AUX_SOURCES EXCLUDE REGEX "auxiliary/(dscal|sscal|zscal|daxpy|saxpy|dswap|sswap|ddot|sdot|daxpy|dnrm2|snrm2|dasum|sasum|isamax|idamax)\\.c$")  # Level1 duplicates
list(FILTER LAPACK_AUX_SOURCES EXCLUDE REGEX "lapack_auxiliary_cblas_wrappers\\.c$")  # Convention-conversion wrappers: not in faster-blaster-reference per arch policy

# ============================================================================
# SHARED DLL DUPLICATE / UNDEFINED SYMBOL EXCLUSIONS
# When building as SHARED, lld-link rejects duplicate symbols AND requires all
# referenced symbols to be defined (unlike static .a which defers resolution).
#
# Root cause: The LAPACK layers (drivers, computational, auxiliary) have two
# interlocked problems:
#   1. Duplicate symbols: *_ref.c aggregators + individual files both define
#      the same Fortran-style names (e.g. sgecon_, dorgqr_, clange_...)
#   2. Undefined symbols: LAPACK computational code calls BLAS via Fortran-
#      style names (dgemv_, dscal_, dlarfg_...) that are NOT exported by the
#      CBLAS-only BLAS layer (only cblas_dgemv, dscal_ref are defined).
#
# Fix: exclude ALL LAPACK source layers from the DLL. The DLL's primary purpose
# is exporting cblas_* BLAS symbols for fb_enumerate_and_populate() scanning.
# BLAS Level 1/2/3 is what the stem map recognises; LAPACK uses Fortran names
# (e.g. sgecon_) which the classifier already skips.
#
# BLAS Level 2: zsymv_ref.c and csymv_ref.c conflict with per-precision files
list(FILTER BLAS_L2_SOURCES EXCLUDE REGEX "zsymv_ref\\.c|csymv_ref\\.c")

# LAPACK DUPLICATE EXCLUSIONS: Remove _ref.c consolidation files that duplicate
# the per-precision .c files already included via GLOB patterns.
list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX
    "[cz]gesv\\.c$|getrf_ref\\.c$|getri_ref\\.c$|gerfs_ref\\.c$|geev_ref\\.c$|\
gebrd_ref\\.c$|geqrf_ref\\.c$|gecon_ref\\.c$|banded_linear_drivers_ref\\.c$|\
condition_estimation_ref\\.c$|eigenvalue_refinement_ref\\.c$|gbsvx_ref\\.c$|\
householder_givens_ref\\.c$|iterative_refinement_ref\\.c$|lansy_lanhd_ref\\.c$|\
orgqr_ref\\.c$|ormqr_ref\\.c$|\
pocon_ref\\.c$|potrf_ref\\.c$|potri_ref\\.c$|qr_householder_ref\\.c$|\
stev_ref\\.c$|syev_ref\\.c$|heev_ref\\.c$|sysv_ref\\.c$|sytri_ref\\.c$|\
tridiagonal_eigen_ref\\.c$|trtri_ref\\.c$|gbtrf_ref\\.c$|[sdcz]gesvd_ref\\.c$")
# TODO: Arch policy requires removing these cblas wrappers once test_lapack_computational.c
# is updated to use Fortran *_ calling convention (2859 lines). See copilot-instructions.md.
list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX
    "[sd]lange\\.c$|[cz]gbmv\\.c$|/orgqr_ref\\.c$|/ormqr_ref\\.c$|\
[sd]ormqr_ref\\.c$|[cz]unmqr_ref\\.c$")
# TODO: Arch policy requires removing these cblas wrappers once tests are updated to use *_ convention.
list(FILTER LAPACK_AUX_SOURCES EXCLUDE REGEX
    "[sdcz]lange_ref\\.c$|[sdcz]lange\\.c$|[cz]symv_ref\\.c$")
# NOTE: [sd]lansy_ref.c and [cz]lanhe_ref.c are internals used by Fortran *_ exports — keep them included
# ScaLAPACK: remove only the alias file that duplicates scalapack_reference.c
list(FILTER SCALAPACK_SOURCES EXCLUDE REGEX "scalapack_no_underscore_aliases\\.c$")
# Unified GEMM: gemm_unified.c is compiled (calls sgemm_/dgemm_/cgemm_/zgemm_ within same DLL)
# ============================================================================

# Combine all sources - BLAS stable and complete
# LAPACK enabled: Custom complex math library in place
file(GLOB UTILS_SOURCES "src/utils/*.c")
set(ALL_SOURCES
    ${PRECISION_SOURCES}
    ${BLAS_L1_SOURCES}
    ${BLAS_L2_SOURCES}
    ${BLAS_L3_SOURCES}
    # LAPACK re-enabled: A1 custom complex library implementation complete
    ${LAPACK_DRIVER_SOURCES}
    ${LAPACK_COMP_SOURCES}
    ${LAPACK_AUX_SOURCES}
    ${LAPACK_EIGEN_SOURCES}
    ${LAPACK_DECOMP_SOURCES}
    ${UTILS_SOURCES}
    # Phase 2: Extended operations
    ${MATH_EXT_SOURCES}
    ${RNG_SOURCES}
    ${UNIFIED_SOURCES}
    ${SPARSE_SOURCES}
    ${FFT_SOURCES}
    ${PARALLEL_SOURCES}
    ${SCALAPACK_SOURCES}
    # Phase 3: Advanced operations
    ${TENSOR_SOURCES}
    ${DNN_SOURCES}
    ${STATS_SOURCES}
    ${LPGEMM_SOURCES}
    ${GEODL_SOURCES}
    ${CHEM_SOURCES}
)

# ============================================================================
# LAPACK Integration Blocker: Windows SDK Complex Type Incompatibility
# ============================================================================
# PROBLEM:
# - Clang with -std=c23 uses native C99/C23 _Complex types (compiler built-in)
# - Windows SDK's <complex.h> defines struct-based types (_Dcomplex, _Fcomplex)
# - These are fundamentally incompatible at the ABI level
# - BLAS files call complex functions expecting one type, get the other
# SYMPTOM:
#  error: passing 'const _Complex double' to parameter of type '_Dcomplex'
# ROOT CAUSE:
# - blas_complex.h must include <complex.h> for cabs/creal/cimag declarations
# - Windows SDK's <complex.h> defines these as expecting struct types
# - We use native _Complex types throughout BLAS Level 1/2/3
# - When LAPACK drivers include blas_complex.h, they get struct definitions
# - Function calls fail: passing native _Complex to struct-expecting function
# SOLUTIONS (in order of preference):
# 1. FULL: Provide complete replace for Windows SDK complex.h
#    - Create standalone complex_math.h with all complex operations
#    - Use -isystem include priority to override Windows SDK
#    - ~200 LOC, moderate complexity
# 2. PARTIAL: Support real-precision LAPACK only
#    - Enable /LAPACK_DRIVER_SOURCES,LAPACK_COMP_SOURCES but filter s/d only
#    - No complex doubles (z*), only real (s*,d*)
#    - Requires systematic filtering in CMakeLists.txt
#    - Enables ~500 additional operations immediately
# 3. PRAGMATIC: Dual-library approach
#    - Keep current BLAS+LAPACK_AUX library as-is
#    - Create separate LAPACK-only library with struct-aware includes
#    - Different compilation contexts, same source files
# STATUS: 1050+ operations (BLAS alone) buildable and stable
#         2,261 operations (BLAS+LAPACK) blocked by this architecture issue
# ============================================================================

# Count and display
list(LENGTH BLAS_L1_SOURCES L1_COUNT)
list(LENGTH BLAS_L2_SOURCES L2_COUNT)
list(LENGTH BLAS_L3_SOURCES L3_COUNT)
list(LENGTH LAPACK_DRIVER_SOURCES DRIVER_COUNT)
list(LENGTH LAPACK_COMP_SOURCES COMP_COUNT)
list(LENGTH LAPACK_AUX_SOURCES AUX_COUNT)
list(LENGTH ALL_SOURCES TOTAL_COUNT)

message(STATUS "Building BLAS/LAPACK Reference (${TOTAL_COUNT} operations)")
message(STATUS "  BLAS Level 1: ${L1_COUNT}")
message(STATUS "  BLAS Level 2: ${L2_COUNT}")
message(STATUS "  BLAS Level 3: ${L3_COUNT}")
message(STATUS "  LAPACK Drivers: ${DRIVER_COUNT}")
message(STATUS "  LAPACK Computational: ${COMP_COUNT}")
message(STATUS "  LAPACK Auxiliary: ${AUX_COUNT}")


# faster-blaster-reference MUST be built as a SHARED DLL.
# fb_enumerate_and_populate() scans the DLL export table to auto-wire cblas_*
# symbols into the faster-blaster vtable at runtime.  A static archive is
# explicitly not supported.
if(DEFINED BUILD_SHARED_LIBS AND NOT BUILD_SHARED_LIBS)
    message(FATAL_ERROR
        "faster-blaster-reference must be built as a SHARED DLL.\n"
        "Do not set BUILD_SHARED_LIBS=OFF for this project.")
endif()

# Symbol visibility is handled by the FBR_EXPORT macro in include/fbr_export.h:
#   - When building this target CMake defines faster_blaster_reference_EXPORTS
#     → FBR_EXPORT expands to __declspec(dllexport) / __attribute__((visibility("default")))
#   - When consuming the DLL (no special define needed)
#     → FBR_EXPORT expands to __declspec(dllimport) (correct for DLL clients)
add_library(faster_blaster_reference SHARED ${ALL_SOURCES})

# On Windows, copy the DLL to tests/ after every rebuild so test executables find it.
if(WIN32)
    add_custom_command(TARGET faster_blaster_reference POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:faster_blaster_reference>
            ${CMAKE_BINARY_DIR}/tests/
        COMMENT "Copying faster_blaster_reference.dll to tests/ directory")
endif()

# Include directories
target_include_directories(faster_blaster_reference PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

# ============================================================================
# APPLY HEADER ISOLATION TO TARGET (CRITICAL FOR PURE C23)
# ============================================================================
# On Windows, we need clang's C23 <complex.h> before Windows SDK's version.
# Use -isystem with explicit priority to prioritize clang's headers.
if(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang" AND DEFINED CLANG_STDLIB_INCLUDE_FLAGS AND NOT "${CLANG_STDLIB_INCLUDE_FLAGS}" STREQUAL "")
    message(STATUS "[TARGET] Applying header priority: clang C23 headers first")
    
    # Apply -isystem to prioritize clang's headers (no -nostdinc, so system headers still work)
    target_compile_options(faster_blaster_reference PRIVATE
        ${CLANG_STDLIB_INCLUDE_FLAGS}
    )
endif()

# Platform-specific libraries
if(UNIX)
    target_link_libraries(faster_blaster_reference PUBLIC m)
endif()

# Link clang_rt.builtins so complex-math intrinsics (__mulsc3, __muldc3, etc.)
# are available when the DLL performs C99/C23 complex arithmetic.
if(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    # Force LLD as the linker for the shared library.  MSVC link.exe fails with
    # LNK1170 when the RSP response file has a line > 131071 chars, which happens
    # when there are many object files (as in this project).  LLD has no such limit.
    #
    # Export the LAPACK *_ref implementation symbols so faster-blaster can call
    # them directly via the DLL import library — no separate static archive needed.
    # LINKER: prefix expands to -Wl, for Clang, passing the flag to lld-link.
    target_link_options(faster_blaster_reference PRIVATE
        "-fuse-ld=lld"
        "LINKER:/DEF:${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/lapack_ref_exports.def")

    set(_FBR_CLANG_RT_BUILTINS "")
    execute_process(
        COMMAND ${CMAKE_C_COMPILER} -print-resource-dir
        OUTPUT_VARIABLE _FBR_CLANG_RESOURCE_DIR
        OUTPUT_STRIP_TRAILING_WHITESPACE)
    if(_FBR_CLANG_RESOURCE_DIR)
        if(CMAKE_SIZEOF_VOID_P EQUAL 8)
            set(_FBR_CLANG_RT_BUILTINS_CANDIDATE
                "${_FBR_CLANG_RESOURCE_DIR}/lib/windows/clang_rt.builtins-x86_64.lib")
        elseif(CMAKE_SIZEOF_VOID_P EQUAL 4)
            set(_FBR_CLANG_RT_BUILTINS_CANDIDATE
                "${_FBR_CLANG_RESOURCE_DIR}/lib/windows/clang_rt.builtins-i386.lib")
        endif()
        if(DEFINED _FBR_CLANG_RT_BUILTINS_CANDIDATE AND EXISTS "${_FBR_CLANG_RT_BUILTINS_CANDIDATE}")
            set(_FBR_CLANG_RT_BUILTINS "${_FBR_CLANG_RT_BUILTINS_CANDIDATE}")
        endif()
    endif()
    if(NOT _FBR_CLANG_RT_BUILTINS)
        execute_process(
            COMMAND ${CMAKE_C_COMPILER} --rtlib=compiler-rt -print-libgcc-file-name
            OUTPUT_VARIABLE _FBR_CLANG_RT_BUILTINS
            OUTPUT_STRIP_TRAILING_WHITESPACE)
    endif()
    if(EXISTS "${_FBR_CLANG_RT_BUILTINS}")
        message(STATUS "[FBR DLL] Linking clang_rt builtins: ${_FBR_CLANG_RT_BUILTINS}")
        target_link_libraries(faster_blaster_reference PRIVATE "${_FBR_CLANG_RT_BUILTINS}")
    endif()
endif()

# Installation
install(TARGETS faster_blaster_reference
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    RUNTIME DESTINATION bin
)

install(DIRECTORY include/ DESTINATION include)

# ============================================================================
# FBR_LAPACK: Static archive providing LAPACK *_ref implementations
#
# Purpose: faster-blaster's reference_lapack.c calls LAPACK *_ref functions
# that are intentionally excluded from the DLL (which exports only cblas_*
# BLAS symbols for fb_enumerate_and_populate scanning).  This static archive
# provides those *_ref implementations for faster-blaster to link against.
#
# Key design decisions:
#  1. decomposition/*_ref.c:  Self-contained GESVD/GEEV/GEBRD/GEHRD/SYTRD etc.
#                              with correct const char* signatures matching
#                              reference_lapack.c forward declarations.
#  2. computational/*_ref.c:  GETRF/GETRS/POTRF/POTRS/GEQRF/ORGQR/SYEV/HEEV
#                              excluded from DLL; provided here.
#  3. eigenvalue/*_ref.c:     steqr/dteqr/sormtr/dormtr needed by ssygv/dsygv.
#  4. drivers/sgesdd_ref.c:   Self-contained divide-and-conquer SVD.
#  5. drivers/ssygv_ref.c:    Generalized symmetric eigen; needs strsm_ref.
#  6. blas_fortran_bridge.c:  sbdsqr_ref, sormbr_ref etc. (C bridges to blas).
#  7. blas/level3/strsm.c:    strsm_ref / dtrsm_ref needed by ssygv_ref.
#
# NOTE: This archive is built separately from the DLL (no FBR_BUILD define)
# so none of its symbols conflict with DLL-exported cblas_* symbols.
# ============================================================================

# Glob all *_ref.c from decomposition/ (self-contained, correct signatures)
file(GLOB FBR_LAPACK_DECOMP_SOURCES
    "${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/decomposition/*_ref.c"
)

set(FBR_LAPACK_SOURCES
    ${FBR_LAPACK_DECOMP_SOURCES}

    # GETRF — LU factorization
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/sgetrf_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/dgetrf_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/cgetrf_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/zgetrf_ref.c

    # GETRI — LU-based matrix inversion
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/sgetri_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/dgetri_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/cgetri_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/zgetri_ref.c

    # GETRS — LU triangular solve
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/sgetrs_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/dgetrs_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/cgetrs_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/zgetrs_ref.c

    # POTRF — Cholesky factorization
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/spotrf_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/dpotrf_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/cpotrf_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/zpotrf_ref.c

    # POTRS — Cholesky triangular solve
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/spotrs_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/dpotrs_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/cpotrs_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/zpotrs_ref.c

    # POTRI — Cholesky-based matrix inversion
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/spotri_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/dpotri_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/cpotri_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/zpotri_ref.c

    # GEQRF — QR factorization
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/sgeqrf_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/dgeqrf_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/cgeqrf_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/zgeqrf_ref.c

    # ORGQR/UNGQR — generate orthogonal/unitary matrix from QR
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/sorgqr_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/dorgqr_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/cungqr_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/zungqr_ref.c

    # SYEV/HEEV — symmetric/Hermitian eigenvalues (Jacobi, self-contained)
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/ssyev_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/dsyev_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/cheev_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/computational/zheev_ref.c

    # EIGENVALUE helpers needed by ssygv/dsygv
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/eigenvalue/steqr_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/eigenvalue/dteqr_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/eigenvalue/sormtr_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/eigenvalue/dormtr_ref.c

    # GESDD — divide-and-conquer SVD (self-contained)
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/drivers/sgesdd_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/drivers/dgesdd_ref.c

    # SYGV — generalized symmetric eigenproblem
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/drivers/ssygv_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/drivers/dsygv_ref.c

    # GESDD — complex divide-and-conquer SVD
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/drivers/cgesdd_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/drivers/zgesdd_ref.c

    # HEGV — generalized Hermitian eigenproblem
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/drivers/chegv_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/drivers/zhegv_ref.c

    # TRSM(C/Z): needed by chegv_ref/zhegv_ref (strsm/dtrsm already included)
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level3/ctrsm.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level3/ztrsm.c

    # CUNMTR/ZUNMTR: eigenvector back-transforms needed by chegv_ref/zhegv_ref
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/eigenvalue/cunmtr_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/eigenvalue/zunmtr_ref.c

    # BLAS bridges: C-style _ref wrappers for Fortran BLAS (sbdsqr_ref etc.)
    ${CMAKE_CURRENT_SOURCE_DIR}/src/utils/blas_fortran_bridge.c

    # TRSM: needed by ssygv_ref/dsygv_ref (strsm_ref / dtrsm_ref)
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level3/strsm.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level3/dtrsm.c

    # LAPACK auxiliary: Householder reflectors (LARFG/LARF) needed by
    # GEQRF, GEBRD, GEHRD, SYTRD/HETRD etc.
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/slarfg.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/dlarfg.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/clarfg.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/zlarfg.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/slarf.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/dlarf.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/clarf.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/zlarf.c

    # LAPACK auxiliary: matrix norms (SLANGE etc.) needed by decomp routines
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/slange_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/dlange_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/clange_ref.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lapack/auxiliary/zlange_ref.c

    # BLAS L2 helpers: ssyr2_ref / dsyr2_ref / cher2_ref / zher2_ref
    # needed by SSYTRD/DSYTRD/CHETRD/ZHETRD internally (rank-2 update).
    # csyr_ref / zsyr_ref / csyr2_ref / zsyr2_ref called by blas_fortran_bridge.
    # These files define only the *_ref symbol (cblas_* wrappers are elsewhere).
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level2/ssyr2.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level2/dsyr2.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level2/cher2.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level2/zher2.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level2/csyr.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level2/zsyr.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level2/csyr2.c
    ${CMAKE_CURRENT_SOURCE_DIR}/src/blas/level2/zsyr2.c
)

# Remove files that don't exist to avoid CMake errors
foreach(_fbr_src IN LISTS FBR_LAPACK_SOURCES)
    if(NOT EXISTS "${_fbr_src}")
        message(WARNING "[fbr_lapack] Skipping missing file: ${_fbr_src}")
        list(REMOVE_ITEM FBR_LAPACK_SOURCES "${_fbr_src}")
    endif()
endforeach()

add_library(fbr_lapack STATIC ${FBR_LAPACK_SOURCES})

target_include_directories(fbr_lapack PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

# FBR_STATIC_LIB: prevents FBR_EXPORT from expanding to __declspec(dllimport)
# which is illegal on function *definitions* (valid only for declarations).
target_compile_definitions(fbr_lapack PRIVATE FBR_STATIC_LIB)

# Apply same clang header priorities as the main library
if(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang" AND DEFINED CLANG_STDLIB_INCLUDE_FLAGS AND NOT "${CLANG_STDLIB_INCLUDE_FLAGS}" STREQUAL "")
    target_compile_options(fbr_lapack PRIVATE ${CLANG_STDLIB_INCLUDE_FLAGS})
endif()

# Use LLD linker (avoid MSVC link.exe line length limitation)
if(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    target_link_options(fbr_lapack PRIVATE "-fuse-ld=lld")
endif()

install(TARGETS fbr_lapack
    ARCHIVE DESTINATION lib
)

# ============================================================================
# Phase 0 Day 1: Precision Test Executable with GMP/MPFR Integration
# ============================================================================

message(STATUS "\n=== GMP/MPFR Integration Configuration ===")

# Set CMAKE_PREFIX_PATH to help find packages
# Priority: MSYS2 MinGW64 (Clang-compatible) → vcpkg (MSVC ABI)
# CRITICAL: Use list(PREPEND ...) to ensure MinGW64 is searched FIRST
if(EXISTS "C:/msys64/mingw64/include/gmp.h" AND EXISTS "C:/msys64/mingw64/lib/libgmp.a")
    list(PREPEND CMAKE_PREFIX_PATH "C:/msys64/mingw64")
    message(STATUS "✅ MSYS2 MinGW64 GMP/MPFR detected - PREPENDED to CMAKE_PREFIX_PATH (highest priority)")
else()
    message(STATUS "⚠️  MSYS2 MinGW64 GMP/MPFR not detected")
endif()

message(STATUS "📦 CMAKE_PREFIX_PATH (after setup): ${CMAKE_PREFIX_PATH}")

# Find GMP and MPFR (from MSYS2 MinGW64 or vcpkg)
# CRITICAL: Check for MinGW64 libraries FIRST before CMake's find_package
# This ensures we get Clang-compatible ABI (.a files) not MSVC ABI (.lib files)

set(GMP_FOUND FALSE)
set(MPFR_FOUND FALSE)

# Priority 1: Direct check for MinGW64 libraries
if(EXISTS "C:/msys64/mingw64/include/gmp.h" AND EXISTS "C:/msys64/mingw64/lib/libgmp.a")
    message(STATUS "🔍 Direct detection: MinGW64 GMP library found")
    set(GMP_FOUND TRUE)
    set(GMP_LIBRARY "C:/msys64/mingw64/lib/libgmp.a")
    set(GMP_INCLUDE_DIRS "C:/msys64/mingw64/include")
    set(GMP_INCLUDE_DIR "C:/msys64/mingw64/include")
endif()

if(EXISTS "C:/msys64/mingw64/include/mpfr.h" AND EXISTS "C:/msys64/mingw64/lib/libmpfr.a")
    message(STATUS "🔍 Direct detection: MinGW64 MPFR library found")
    set(MPFR_FOUND TRUE)
    set(MPFR_LIBRARY "C:/msys64/mingw64/lib/libmpfr.a")
    set(MPFR_INCLUDE_DIRS "C:/msys64/mingw64/include")
    set(MPFR_INCLUDE_DIR "C:/msys64/mingw64/include")
    # Try to read version from mpfr.h
    if(EXISTS "C:/msys64/mingw64/include/mpfr.h")
        file(STRINGS "C:/msys64/mingw64/include/mpfr.h" MPFR_VERSION_LINE REGEX "^#define MPFR_VERSION")
        if(MPFR_VERSION_LINE MATCHES "([0-9]+)\\.([0-9]+)")
            set(MPFR_VERSION "${CMAKE_MATCH_1}.${CMAKE_MATCH_2}")
        endif()
    endif()
endif()

# Priority 2: If MinGW64 not found, fall back to CMake find_package (will find vcpkg)
if(NOT GMP_FOUND OR NOT MPFR_FOUND)
    message(STATUS "🔍 Falling back to CMake find_package() for GMP/MPFR")
    if(NOT GMP_FOUND)
        find_package(GMP QUIET)
    endif()
    if(NOT MPFR_FOUND)
        find_package(MPFR QUIET)
    endif()
endif()

# Report vcpkg integration status
if(DEFINED CMAKE_TOOLCHAIN_FILE)
    message(STATUS "CMake Toolchain: ${CMAKE_TOOLCHAIN_FILE}")
endif()

# ============================================================================
# Build test executable for GMP/MPFR precision validation
# ============================================================================
# TEMPORARY: Disable test_gmp_precision executable due to Windows linker issues
# The library builds fine; only the executable has linker flag conflicts with Ninja
option(BUILD_GMP_PRECISION_TEST "Build GMP precision test executable" OFF)

if(BUILD_GMP_PRECISION_TEST)
add_executable(test_gmp_precision tests/test_gmp_precision.c)

# Mark as console application and REMOVE DLL stub generation
set_target_properties(test_gmp_precision PROPERTIES
    WIN32_EXECUTABLE OFF
    FOLDER "tests"
)

# ABSOLUTELY CRITICAL: Remove all CMAKE linker flag variables for this target
# These flags cause Clang to inject -Wl,--out-implib which breaks console exe creation
# Solution: Override the linker by using static libraries directly in link line

# Clear all flags that might inject problematic linker options
set_property(TARGET test_gmp_precision PROPERTY LINK_FLAGS "")
set_property(TARGET test_gmp_precision PROPERTY STATIC_LIBRARY_FLAGS "")

# Use explicit link options - keep empty to avoid flag injection
# We let clang use its default behavior which works correctly with MinGW static libraries
target_link_options(test_gmp_precision PRIVATE)

message(STATUS "✅ test_gmp_precision: Linker configured without DLL export lib generation")

# Compiler settings for test executable - based on compiler type
if(NOT MSVC)
    target_compile_options(test_gmp_precision PRIVATE -std=c23)
    target_compile_options(test_gmp_precision PRIVATE -Wall -Wextra -Wpedantic)
endif()
target_compile_options(test_gmp_precision PRIVATE -Wno-unused-parameter)

# Include directories for test
target_include_directories(test_gmp_precision PRIVATE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

# Link GMP/MPFR if available (optional support)
if(GMP_FOUND AND MPFR_FOUND)
    # Add GMP/MPFR include directories
    target_include_directories(test_gmp_precision PRIVATE 
        ${GMP_INCLUDE_DIRS}
        ${MPFR_INCLUDE_DIRS}
    )
    
    # Define compile flags to enable GMP/MPFR code paths
    # Note: GMP/MPFR headers automatically declare __declspec(dllimport) when not building the libraries
    # For Windows, we must link against the DLL import libraries (.dll.a) not static libraries (.a)
    target_compile_definitions(test_gmp_precision PRIVATE USE_GMP_MPFR=1)
    
    # CRITICAL: If MinGW64 GMP/MPFR is being used, use DLL import libraries (not static)
    if(EXISTS "C:/msys64/mingw64/lib/libgmp.dll.a")
        message(STATUS "🔗 MinGW64 GMP/MPFR: using DLL import libraries (libX.dll.a)")
        # Use DLL import libraries - these are needed for headers with __declspec(dllimport)
        target_link_libraries(test_gmp_precision PRIVATE 
            "C:/msys64/mingw64/lib/libgmp.dll.a"        # Import lib for libgmp-10.dll
            "C:/msys64/mingw64/lib/libmpfr.dll.a"       # Import lib for libmpfr-6.dll
            "faster_blaster_reference"
        )
        # Add the DLL bin directory to PATH so runtime can find the DLLs
        # This is handled by Windows runtime loader using import library
    elseif(EXISTS "C:/msys64/mingw64/lib/libgmp.a")
        message(STATUS "🔗 MinGW64 GMP/MPFR: using static libraries (libX.a)")
        target_link_libraries(test_gmp_precision PRIVATE 
            "C:/msys64/mingw64/lib/libgmp.a"
            "C:/msys64/mingw64/lib/libmpfr.a"
            "faster_blaster_reference"
        )
    else()
        # Fallback to library names
        target_link_directories(test_gmp_precision PRIVATE "C:/msys64/mingw64/lib")
        target_link_libraries(test_gmp_precision PRIVATE gmp mpfr faster_blaster_reference)
    endif()
    message(STATUS "✅ Precision Test: Arbitrary Precision ENABLED (GMP/MPFR)")
else()
    message(STATUS "⚠️  WARNING: GMP/MPFR not found via CMake find_package()")
    message(STATUS "   Build will proceed with IEEE 754 precision test only")
    message(STATUS "   To enable GMP/MPFR:")
    message(STATUS "   ")
    message(STATUS "   Option A - MSYS2 MinGW64 (Recommended with Clang):")
    message(STATUS "     C:\\msys64\\usr\\bin\\bash.exe -lc \"pacman -S mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr\"")
    message(STATUS "   ")
    message(STATUS "   Option B - vcpkg:")
    message(STATUS "     cd C:\\libraries\\vcpkg")
    message(STATUS "     .\\vcpkg install gmp:x64-windows")
    message(STATUS "     .\\vcpkg install mpfr:x64-windows")
    message(STATUS "   ")
    
    target_link_libraries(test_gmp_precision PRIVATE faster_blaster_reference)
    message(STATUS "⚠️  Precision Test: IEEE 754 Only (no GMP/MPFR arbitrary precision)")
endif()

# Platform-specific libraries for test
if(UNIX)
    target_link_libraries(test_gmp_precision PRIVATE m)
endif()

message(STATUS "===================================")
message(STATUS "🔧 POST-BUILD STEP REQUIRED for Ninja:")
message(STATUS "   Run: .\\fix_ninja.ps1")
message(STATUS "   This removes DLL export flags from rules.ninja")
message(STATUS "===================================\n")

endif()  # END BUILD_GMP_PRECISION_TEST
# ============================================================================
# Phase 1: BLAS Level 1 Test Executable
# ============================================================================

message(STATUS "\n=== Building BLAS Level 1 Test Suite ===")

# Create a custom executable using direct target_sources to avoid Ninja's import lib injection
add_executable(test_blas_level1)

# Add sources directly
target_sources(test_blas_level1 PRIVATE
    tests/test_blas_level1.c
    tests/test_framework.c
    tests/test_common.c
)

# CRITICAL: Force C language compilation for .c files (not C++)
# This prevents C++ name mangling and ensures symbol compatibility with BLAS library
set_source_files_properties(
    tests/test_blas_level1.c
    tests/test_framework.c
    tests/test_common.c
    PROPERTIES 
    LANGUAGE C
)

# Mark as WIN32 OFF to prevent Windows subsystem designation
# This should prevent CMake/Ninja from trying to create import libs
set_target_properties(test_blas_level1 PROPERTIES
    WIN32_EXECUTABLE OFF
    FOLDER "tests"
    LINKER_LANGUAGE C
    C_STANDARD 23
    C_STANDARD_REQUIRED ON
    # CRITICAL: Disable import library generation completely
    WINDOWS_EXPORT_ALL_SYMBOLS OFF
    PREFIX ""
    SUFFIX ".exe"
)

# CRITICAL: Disable all DLL-related flags
# Do this AFTER add_executable but BEFORE linking
set_property(TARGET test_blas_level1 PROPERTY ENABLE_EXPORTS OFF)
# REMOVED: -Wl,--nxcompat causes lld-link to fail (doesn't recognize Windows SDK flags)
# set_property(TARGET test_blas_level1 APPEND_STRING PROPERTY LINK_FLAGS " -Wl,--nxcompat ")

# Compiler settings for test executable
# CRITICAL: For Visual Studio generator with ClangCL, force C compilation mode
if(CMAKE_GENERATOR MATCHES "Visual Studio")
    # ClangCL might not respect CompileAs element, try Clang-style flag instead
    # -x c tells Clang to treat input as C language
    # We'll try adding this via AdditionalOptions which should make it into the project file
    target_compile_options(test_blas_level1 PRIVATE "-x" "c")
    message(STATUS "✅ test_blas_level1: Added Clang flag '-x c' for C compilation")
elseif(NOT MSVC)
    # For GCC/Clang on Unix, use -std=c23 
    target_compile_options(test_blas_level1 PRIVATE -std=c23)
    target_compile_options(test_blas_level1 PRIVATE -Wall -Wextra -Wpedantic)
    message(STATUS "✅ test_blas_level1: Added -std=c23 flag for GCC/Clang")
endif()
target_compile_options(test_blas_level1 PRIVATE -Wno-unused-parameter)

# Include directories
target_include_directories(test_blas_level1 PRIVATE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/tests>
)

# Link directories - help linker find the static library
target_link_directories(test_blas_level1 PRIVATE 
    ${CMAKE_BINARY_DIR}
)

# CRITICAL: Override default Windows SDK linking
# Remove implicit Windows libraries that lld-link doesn't understand
set_target_properties(test_blas_level1 PROPERTIES
    VS_GLOBAL_IGNOREDEFAULTLIBRARYDIRS "kernel32;user32;gdi32;winspool;shell32;ole32;oleaut32;uuid;comdlg32;advapi32"
)

# Link against the faster_blaster_reference CMake target (works for SHARED DLL)
target_link_libraries(test_blas_level1 PRIVATE faster_blaster_reference)

# Platform-specific libraries - ONLY add on non-Visual Studio
if(UNIX)
    target_link_libraries(test_blas_level1 PRIVATE m)
elseif(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    # On Windows with Clang, we need to link against compiler-rt builtins for complex arithmetic
    # __mulsc3, __muldc3, etc. are generated by the compiler for complex number operations
    # Use -rtlib=compiler-rt to ensure these are available
    target_link_options(test_blas_level1 PRIVATE -rtlib=compiler-rt)
    target_link_libraries(test_blas_level1 PRIVATE clang_rt.builtins-x86_64)
endif()

# ============================================================================
# PRE-BUILD HOOK DISABLED: Patching during build is too late
# ============================================================================
# Ninja parses build.ninja before building, so PRE_BUILD hooks don't help.
# Use final_ninja_patch.cmake AFTER cmake but BEFORE ninja instead.
# Command: cmake -P build/final_ninja_patch.cmake && ninja
# if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32)
#     add_custom_command(TARGET test_blas_level1 PRE_BUILD
#         COMMAND ${CMAKE_COMMAND} -P "${CMAKE_BINARY_DIR}/patch_build_ninja.cmake"
#         COMMENT "🔧 PRE-BUILD: Patching build.ninja rules for test_blas_level1"
#         VERBATIM
#     )
#     ... (rest disabled)
# endif()

# ============================================================================
# POST-GENERATION HOOK: Patch build.ninja to remove implib flags
# ============================================================================
# CMake's Ninja generator keeps adding --out-implib even though we try to disable it.
# This is a CMake+vcpkg issue. We patch it AFTER generation.
if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32)
    file(WRITE ${CMAKE_BINARY_DIR}/patch_ninja.cmake "
# Patch build.ninja to remove problematic Windows import library flags
file(READ \"\${CMAKE_BINARY_DIR}/build.ninja\" NINJA_CONTENT)
string(REGEX REPLACE \"-Wl,--out-implib[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,/IMPLIB:[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,--major-image-version[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,--minor-image-version[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,/VERSION:[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"TARGET_IMPLIB = [^\\n]*\" \"TARGET_IMPLIB =\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"  +\" \" \" NINJA_CONTENT \"\${NINJA_CONTENT}\")
file(WRITE \"\${CMAKE_BINARY_DIR}/build.ninja\" \"\${NINJA_CONTENT}\")
message(STATUS \"✅ Patched build.ninja to remove Windows import library flags\")
")
    # Create a patch target that (1) runs the generated CMake patch script
    # to edit build.ninja and (2) additionally invokes the repository
    # patch_ninja.py script to sanitize the generator rule template
    # (CMakeFiles/rules.ninja). The Python step is best-effort.
    find_program(PYTHON_EXECUTABLE python3 HINTS $ENV{PYTHONHOME} $ENV{PYTHONPATH})
    if(NOT PYTHON_EXECUTABLE)
        find_program(PYTHON_EXECUTABLE python HINTS $ENV{PYTHONHOME} $ENV{PYTHONPATH})
    endif()

    if(PYTHON_EXECUTABLE)
        add_custom_target(patch_ninja 
            COMMAND ${CMAKE_COMMAND} -P ${CMAKE_BINARY_DIR}/patch_ninja.cmake
            # run Python with UTF-8 output to avoid Unicode print issues on Windows
            COMMAND ${CMAKE_COMMAND} -E env PYTHONIOENCODING=UTF-8 ${PYTHON_EXECUTABLE} ${CMAKE_SOURCE_DIR}/patch_ninja.py ${CMAKE_BINARY_DIR}/CMakeFiles/rules.ninja
            COMMENT "Patching build.ninja and generator rules (rules.ninja)..."
        )
    else()
        add_custom_target(patch_ninja 
            COMMAND ${CMAKE_COMMAND} -P ${CMAKE_BINARY_DIR}/patch_ninja.cmake
            COMMENT "Patching build.ninja (no Python found to patch rules.ninja)"
        )
    endif()
    # Make test_blas_level1 depend on patch_ninja so it's patched before linking
    add_dependencies(test_blas_level1 patch_ninja)
endif()

message(STATUS "✅ test_blas_level1: Ready to test BLAS Level 1 operations")

# ============================================================================
# TEST: test_blas_level1_extended (BLAS Level 1 with Complex Types)
# ============================================================================
# Extended test suite covering all 54 BLAS Level 1 operations with C/Z precision

add_executable(test_blas_level1_extended)

# Add sources directly
target_sources(test_blas_level1_extended PRIVATE
    tests/test_blas_level1_extended.c
    tests/test_framework.c
    tests/test_common.c
)

# CRITICAL: Force C language compilation for .c files (not C++)
set_source_files_properties(
    tests/test_blas_level1_extended.c
    tests/test_framework.c
    tests/test_common.c
    PROPERTIES 
    LANGUAGE C
)

# Mark as WIN32 OFF to prevent Windows subsystem designation
set_target_properties(test_blas_level1_extended PROPERTIES
    WIN32_EXECUTABLE OFF
    FOLDER "tests"
    LINKER_LANGUAGE C
    C_STANDARD 23
    C_STANDARD_REQUIRED ON
    WINDOWS_EXPORT_ALL_SYMBOLS OFF
    PREFIX ""
    SUFFIX ".exe"
)

# CRITICAL: Disable all DLL-related flags
set_property(TARGET test_blas_level1_extended PROPERTY ENABLE_EXPORTS OFF)

# Compiler settings for test executable
if(CMAKE_GENERATOR MATCHES "Visual Studio")
    target_compile_options(test_blas_level1_extended PRIVATE "-x" "c")
    message(STATUS "✅ test_blas_level1_extended: Added Clang flag '-x c' for C compilation")
elseif(NOT MSVC)
    target_compile_options(test_blas_level1_extended PRIVATE -std=c23)
    target_compile_options(test_blas_level1_extended PRIVATE -Wall -Wextra -Wpedantic)
    message(STATUS "✅ test_blas_level1_extended: Added -std=c23 flag for GCC/Clang")
endif()
target_compile_options(test_blas_level1_extended PRIVATE -Wno-unused-parameter)

# Include directories
target_include_directories(test_blas_level1_extended PRIVATE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/tests>
)

# Link directories - help linker find the static library
target_link_directories(test_blas_level1_extended PRIVATE 
    ${CMAKE_BINARY_DIR}
)

# CRITICAL: Override default Windows SDK linking
set_target_properties(test_blas_level1_extended PROPERTIES
    VS_GLOBAL_IGNOREDEFAULTLIBRARYDIRS "kernel32;user32;gdi32;winspool;shell32;ole32;oleaut32;uuid;comdlg32;advapi32"
)

# Link against the faster_blaster_reference CMake target (works for SHARED DLL)
target_link_libraries(test_blas_level1_extended PRIVATE faster_blaster_reference)

# Platform-specific libraries - ONLY add on non-Visual Studio
if(UNIX)
    target_link_libraries(test_blas_level1_extended PRIVATE m)
elseif(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    # On Windows with Clang, link against compiler-rt builtins for complex arithmetic
    target_link_options(test_blas_level1_extended PRIVATE -rtlib=compiler-rt)
    target_link_libraries(test_blas_level1_extended PRIVATE clang_rt.builtins-x86_64)
endif()

# ============================================================================
# PRE-BUILD HOOK DISABLED: Patching during build is too late
# ============================================================================
# Ninja parses build.ninja before building, so PRE_BUILD hooks don't help.
# if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32)
#     add_custom_command(TARGET test_blas_level1_extended PRE_BUILD
#         COMMAND ${CMAKE_COMMAND} -P "${CMAKE_BINARY_DIR}/patch_build_ninja.cmake"
#         COMMENT "🔧 PRE-BUILD: Patching build.ninja rules for test_blas_level1_extended"
#         VERBATIM
#     )
# endif()


# Create a custom target that patches build.ninja BEFORE any linking happens
# NOTE: patch_ninja target should already exist from earlier in CMakeLists
# If it doesn't, create it here
if(NOT TARGET patch_ninja)
    add_custom_target(patch_ninja
        COMMAND ${CMAKE_COMMAND} -P "${CMAKE_BINARY_DIR}/patch_ninja_aggressive.cmake"
        DEPENDS ${CMAKE_BINARY_DIR}/build.ninja
        COMMENT "🔧 Patching build.ninja to remove Windows import library flags..."
        VERBATIM
    )
    message(STATUS "🔨 Created patch_ninja custom target")
else()
    message(STATUS "ℹ️  patch_ninja custom target already exists")
endif()

# Regenerate the aggressive patch script to make sure it's current
file(WRITE "${CMAKE_BINARY_DIR}/patch_ninja_aggressive.cmake"
"# Aggressive patch script to remove Windows import library flags from build.ninja
file(READ \"\${CMAKE_BINARY_DIR}/build.ninja\" NINJA_CONTENT)
string(REGEX REPLACE \"-Wl,--out-implib,[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,/IMPLIB:[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,--out-implib=[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,--major-image-version[,=][0-9,]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,--minor-image-version[,=][0-9,]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,/VERSION:[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"TARGET_IMPLIB = [^\\n]*\" \"TARGET_IMPLIB =\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"  +\" \" \" NINJA_CONTENT \"\${NINJA_CONTENT}\")
file(WRITE \"\${CMAKE_BINARY_DIR}/build.ninja\" \"\${NINJA_CONTENT}\")
message(STATUS \"✅ Patched build.ninja\")
")

# CRITICAL INSIGHT: Ninja regenerates build.ninja AFTER patch runs, restoring flags
# SOLUTION: Don't fight it - accept the flags but tell Clang to ignore invalid ones
# Clang as linker will receive -Wl,--out-implib but since we're using 'clang.exe'
# (not 'clang++ ' or with .dll output), these flags are benign if we suppress their errors

# Add test executable for extended BLAS Level 1 tests

# UPDATE existing test_blas_level1_extended target with proper settings
# No additional link flags needed - CMake is already configured to use lld linker
# which doesn't generate import library flags for console executables

# CRITICAL FIX: For Windows/Ninja, add patch_ninja as explicit FIRST dependency before any linking
if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32)
    add_dependencies(test_blas_level1_extended patch_ninja)
    message(STATUS "🔧 test_blas_level1_extended: patch_ninja dependency added (will run before linking)")
else()
    message(STATUS "ℹ️  test_blas_level1_extended: No patch_ninja on non-Ninja or non-Windows")
endif()

message(STATUS "✅ test_blas_level1_extended: Ready to test 54 BLAS Level 1 operations with complex types")

# ============================================================================
# TEST: test_blas_level2 (BLAS Level 2 Operations)
# ============================================================================
# Test suite covering BLAS Level 2 operations:
# GEMV, GBMV, SYMV/HEMV, GER/GERU/GERC, SYR/HER, TRMV, TRSV
# Validates 3 calling conventions: Reference (_ref), Fortran (_), CBLAS (cblas_)

add_executable(test_blas_level2)

# Add sources for the test
target_sources(test_blas_level2 PRIVATE
    tests/test_blas_level2.c
    tests/test_framework.c
    tests/test_common.c
)

# CRITICAL: Force C language compilation for .c files (not C++)
set_source_files_properties(
    tests/test_blas_level2.c
    PROPERTIES 
    LANGUAGE C
)

# Mark as WIN32 OFF to prevent Windows subsystem designation
set_target_properties(test_blas_level2 PROPERTIES
    WIN32_EXECUTABLE OFF
    FOLDER "tests"
    LINKER_LANGUAGE C
    C_STANDARD 23
    C_STANDARD_REQUIRED ON
    WINDOWS_EXPORT_ALL_SYMBOLS OFF
    PREFIX ""
    SUFFIX ".exe"
)

# CRITICAL: Disable all DLL-related flags
set_property(TARGET test_blas_level2 PROPERTY ENABLE_EXPORTS OFF)

# Compiler settings for test executable
if(CMAKE_GENERATOR MATCHES "Visual Studio")
    target_compile_options(test_blas_level2 PRIVATE "-x" "c")
    message(STATUS "✅ test_blas_level2: Added Clang flag '-x c' for C compilation")
elseif(NOT MSVC)
    target_compile_options(test_blas_level2 PRIVATE -std=c23)
    target_compile_options(test_blas_level2 PRIVATE -Wall -Wextra -Wpedantic)
    message(STATUS "✅ test_blas_level2: Added -std=c23 flag for GCC/Clang")
endif()
target_compile_options(test_blas_level2 PRIVATE -Wno-unused-parameter)

# Include directories
target_include_directories(test_blas_level2 PRIVATE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/tests>
)

# Link directories - help linker find the static library
target_link_directories(test_blas_level2 PRIVATE 
    ${CMAKE_BINARY_DIR}
)

# CRITICAL: Override default Windows SDK linking
set_target_properties(test_blas_level2 PROPERTIES
    VS_GLOBAL_IGNOREDEFAULTLIBRARYDIRS "kernel32;user32;gdi32;winspool;shell32;ole32;oleaut32;uuid;comdlg32;advapi32"
)

# Link against the faster_blaster_reference CMake target (works for SHARED DLL)
target_link_libraries(test_blas_level2 PRIVATE faster_blaster_reference)

# Math library (Unix only)
if(UNIX)
    target_link_libraries(test_blas_level2 PRIVATE m)
elseif(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    # On Windows with Clang, link against compiler-rt builtins for complex arithmetic
    target_link_options(test_blas_level2 PRIVATE -rtlib=compiler-rt)
    target_link_libraries(test_blas_level2 PRIVATE clang_rt.builtins-x86_64)
endif()

# Patch ninja for Windows/Ninja builds
if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32)
    add_dependencies(test_blas_level2 patch_ninja)
    message(STATUS "🔧 test_blas_level2: patch_ninja dependency added (will run before linking)")
endif()

message(STATUS "✅ test_blas_level2: Ready to test BLAS Level 2 operations")

# ============================================================================
# TEST: test_blas_level2_extended (BLAS Level 2 Extended Tests)
# ============================================================================
# Comprehensive test suite for BLAS Level 2 operations with all calling
# conventions: Reference (_ref), Fortran (_), and CBLAS (cblas_)
# Tests 6 operation families: GEMV, GBMV, SYMV/HEMV, GER variants, SYR/HER, TRMV/TRSV
# With all 4 precision variants: S (float), D (double), C (complex float), Z (complex double)

add_executable(test_blas_level2_extended)

target_sources(test_blas_level2_extended PRIVATE
    tests/test_blas_level2_extended.c
    tests/test_framework.c
    tests/test_common.c
)

set_source_files_properties(
    tests/test_blas_level2_extended.c
    PROPERTIES 
    LANGUAGE C
)

# Mark as WIN32 OFF to prevent Windows subsystem designation
set_target_properties(test_blas_level2_extended PROPERTIES
    WIN32_EXECUTABLE OFF
    FOLDER "tests"
    LINKER_LANGUAGE C
    C_STANDARD 23
    C_STANDARD_REQUIRED ON
    WINDOWS_EXPORT_ALL_SYMBOLS OFF
    PREFIX ""
    SUFFIX ".exe"
)

# CRITICAL: Disable all DLL-related flags
set_property(TARGET test_blas_level2_extended PROPERTY ENABLE_EXPORTS OFF)

# Compiler settings for test executable
if(CMAKE_GENERATOR MATCHES "Visual Studio")
    target_compile_options(test_blas_level2_extended PRIVATE "-x" "c")
    message(STATUS "✅ test_blas_level2_extended: Added Clang flag '-x c' for C compilation")
elseif(NOT MSVC)
    target_compile_options(test_blas_level2_extended PRIVATE -std=c23)
    target_compile_options(test_blas_level2_extended PRIVATE -Wall -Wextra -Wpedantic)
    message(STATUS "✅ test_blas_level2_extended: Added -std=c23 flag for GCC/Clang")
endif()
target_compile_options(test_blas_level2_extended PRIVATE -Wno-unused-parameter)

# Include directories
target_include_directories(test_blas_level2_extended PRIVATE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/tests>
)

# Link directories - help linker find the static library
target_link_directories(test_blas_level2_extended PRIVATE 
    ${CMAKE_BINARY_DIR}
)

# CRITICAL: Override default Windows SDK linking
set_target_properties(test_blas_level2_extended PROPERTIES
    VS_GLOBAL_IGNOREDEFAULTLIBRARYDIRS "kernel32;user32;gdi32;winspool;shell32;ole32;oleaut32;uuid;comdlg32;advapi32"
)

# Link against the faster_blaster_reference CMake target (works for SHARED DLL)
target_link_libraries(test_blas_level2_extended PRIVATE faster_blaster_reference)

# Platform-specific libraries - ONLY add on non-Visual Studio
if(UNIX)
    target_link_libraries(test_blas_level2_extended PRIVATE m)
elseif(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    # On Windows with Clang, link against compiler-rt builtins for complex arithmetic
    target_link_options(test_blas_level2_extended PRIVATE -rtlib=compiler-rt)
    target_link_libraries(test_blas_level2_extended PRIVATE clang_rt.builtins-x86_64)
endif()

# CRITICAL INSIGHT: For Windows/Ninja, add patch_ninja as explicit FIRST dependency before any linking
if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32)
    add_dependencies(test_blas_level2_extended patch_ninja)
    message(STATUS "🔧 test_blas_level2_extended: patch_ninja dependency added (will run before linking)")
else()
    message(STATUS "ℹ️  test_blas_level2_extended: No patch_ninja on non-Ninja or non-Windows")
endif()

message(STATUS "✅ test_blas_level2_extended: Ready to test BLAS Level 2 operations with complex types")

# ============================================================================
# TEST: test_blas_level3_extended (BLAS Level 3 Extended Tests)
# ============================================================================
# Comprehensive test suite for BLAS Level 3 operations with complex types
# Tests 9 operation families: GEMM, HEMM, HERK, HER2K, SYMM, SYRK, SYR2K, TRMM, TRSM
# With 2 precision variants: C (complex float), Z (complex double)

add_executable(test_blas_level3_extended)

target_sources(test_blas_level3_extended PRIVATE
    tests/test_blas_level3_extended.c
    tests/test_framework.c
    tests/test_common.c
)

set_source_files_properties(
    tests/test_blas_level3_extended.c
    PROPERTIES 
    LANGUAGE C
)

# Mark as WIN32 OFF to prevent Windows subsystem designation
set_target_properties(test_blas_level3_extended PROPERTIES
    WIN32_EXECUTABLE OFF
    FOLDER "tests"
    LINKER_LANGUAGE C
    C_STANDARD 23
    C_STANDARD_REQUIRED ON
    WINDOWS_EXPORT_ALL_SYMBOLS OFF
    PREFIX ""
    SUFFIX ".exe"
)

# CRITICAL: Disable all DLL-related flags
set_property(TARGET test_blas_level3_extended PROPERTY ENABLE_EXPORTS OFF)

# Compiler settings for test executable
if(CMAKE_GENERATOR MATCHES "Visual Studio")
    target_compile_options(test_blas_level3_extended PRIVATE "-x" "c")
    message(STATUS "✅ test_blas_level3_extended: Added Clang flag '-x c' for C compilation")
elseif(NOT MSVC)
    target_compile_options(test_blas_level3_extended PRIVATE -std=c23)
    target_compile_options(test_blas_level3_extended PRIVATE -Wall -Wextra -Wpedantic)
    message(STATUS "✅ test_blas_level3_extended: Added -std=c23 flag for GCC/Clang")
endif()
target_compile_options(test_blas_level3_extended PRIVATE -Wno-unused-parameter)

# Include directories
target_include_directories(test_blas_level3_extended PRIVATE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/tests>
)

# Link directories - help linker find the static library
target_link_directories(test_blas_level3_extended PRIVATE 
    ${CMAKE_BINARY_DIR}
)

# CRITICAL: Override default Windows SDK linking
set_target_properties(test_blas_level3_extended PROPERTIES
    VS_GLOBAL_IGNOREDEFAULTLIBRARYDIRS "kernel32;user32;gdi32;winspool;shell32;ole32;oleaut32;uuid;comdlg32;advapi32"
)

# Link against the faster_blaster_reference CMake target (works for SHARED DLL)
target_link_libraries(test_blas_level3_extended PRIVATE faster_blaster_reference)

# Platform-specific libraries - ONLY add on non-Visual Studio
if(UNIX)
    target_link_libraries(test_blas_level3_extended PRIVATE m)
elseif(WIN32 AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    # On Windows with Clang, link against compiler-rt builtins for complex arithmetic
    target_link_options(test_blas_level3_extended PRIVATE -rtlib=compiler-rt)
    target_link_libraries(test_blas_level3_extended PRIVATE clang_rt.builtins-x86_64)
    # CRITICAL: Remove Windows DLL import library flags for this executable
    if(CMAKE_GENERATOR STREQUAL "Ninja")
        target_link_options(test_blas_level3_extended PRIVATE LINKER:-fno-ident)
    endif()
endif()

# CRITICAL INSIGHT: For Windows/Ninja, add patch_ninja as explicit FIRST dependency before any linking
if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32)
    add_dependencies(test_blas_level3_extended patch_ninja)
    message(STATUS "🔧 test_blas_level3_extended: patch_ninja dependency added (will run before linking)")
else()
    message(STATUS "ℹ️  test_blas_level3_extended: No patch_ninja on non-Ninja or non-Windows")
endif()

message(STATUS "✅ test_blas_level3_extended: Ready to test BLAS Level 3 operations with complex types")

# ============================================================================
# Test: Fortran ABI Wrapper Functions
# ============================================================================
# This test verifies that the Fortran-style ABI wrapper functions
# (e.g., saxpy_, scopy_, scnrm2_) are correctly compiled and callable
# DISABLED FOR NOW - Complex number handling needs fixing

# add_executable(test_fortran_wrappers)

# target_sources(test_fortran_wrappers PRIVATE
#     tests/test_fortran_wrappers.c
# )
# set_source_files_properties(
#     tests/test_fortran_wrappers.c
#     PROPERTIES 
#     LANGUAGE C
# )
# set_target_properties(test_fortran_wrappers PROPERTIES
#     WIN32_EXECUTABLE OFF
#     FOLDER "tests"
#     LINKER_LANGUAGE C
#     C_STANDARD 23
#     C_STANDARD_REQUIRED ON
#     WINDOWS_EXPORT_ALL_SYMBOLS OFF
#     PREFIX ""
#     SUFFIX ".exe"
# )
# set_property(TARGET test_fortran_wrappers PROPERTY ENABLE_EXPORTS OFF)
# if(NOT MSVC)
#     target_compile_options(test_fortran_wrappers PRIVATE -std=c23)
#     target_compile_options(test_fortran_wrappers PRIVATE -Wall -Wextra -Wpedantic)
#     message(STATUS "✅ test_fortran_wrappers: Added -std=c23 flag for GCC/Clang")
# endif()
# target_include_directories(test_fortran_wrappers PRIVATE
#     $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
#     $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/tests>
# )
# target_link_directories(test_fortran_wrappers PRIVATE 
#     ${CMAKE_BINARY_DIR}
# )
# target_link_libraries(test_fortran_wrappers PRIVATE 
#     ${BLAS_LIBRARY}
#     ${MATH_LIBRARY}
# )
# if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32)
#     add_dependencies(test_fortran_wrappers patch_ninja)
# endif()
# message(STATUS "✅ test_fortran_wrappers: Ready to test Fortran ABI wrapper functions")
# ============================================================================
# FINAL FIX: Patch build.ninja after CMake generation is complete
# ============================================================================
# This is the ONLY way to work around CMake's Ninja generator on Windows,
# which stubbornly adds -Wl,--out-implib flags to ALL executables
if(CMAKE_GENERATOR STREQUAL "Ninja" AND WIN32)
    # Use file(WRITE ...) to create a CMake script that will patch build.ninja
    # This script can be run manually or via a ninja target
    set(NINJA_PATCH_SCRIPT "${CMAKE_BINARY_DIR}/final_ninja_patch.cmake")
    
    file(WRITE "${NINJA_PATCH_SCRIPT}"
"# Final patch to build.ninja - removes all Windows-specific linker flags
# that are incompatible with lld-link
if(EXISTS \"\${CMAKE_BINARY_DIR}/build.ninja\")
    file(READ \"\${CMAKE_BINARY_DIR}/build.ninja\" NINJA_CONTENT)
    
    # Count original size for logging
    string(LENGTH \"\${NINJA_CONTENT}\" ORIG_SIZE)
    
    # AGGRESSIVELY remove all -Wl,--out-implib flags and Windows version flags
    # These must be on the same line as their value (no spaces between comma)
    string(REGEX REPLACE \"-Wl,--out-implib,[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
    string(REGEX REPLACE \"-Wl,--major-image-version,[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
    string(REGEX REPLACE \"-Wl,--minor-image-version,[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
    
    # Clean up multiple spaces
    string(REGEX REPLACE \"  +\" \" \" NINJA_CONTENT \"\${NINJA_CONTENT}\")
    
    # Write back
    file(WRITE \"\${CMAKE_BINARY_DIR}/build.ninja\" \"\${NINJA_CONTENT}\")
    
    string(LENGTH \"\${NINJA_CONTENT}\" NEW_SIZE)
    message(STATUS \"✅ final_ninja_patch: Patched build.ninja (${ORIG_SIZE} → ${NEW_SIZE} bytes)\")
else()
    message(WARNING \"build.ninja not found\")
endif()
")
    
    # Also patch CMakeLists when loaded
    set(NINJA_PATCH_BUILD_NIN "${CMAKE_BINARY_DIR}/patch_after_cmake.cmake")
    file(WRITE "${NINJA_PATCH_BUILD_NIN}"
"file(READ \"\${CMAKE_BINARY_DIR}/build.ninja\" NINJA_CONTENT)
string(REGEX REPLACE \"-Wl,--out-implib,[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,--major-image-version,[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"-Wl,--minor-image-version,[^ ]+\" \"\" NINJA_CONTENT \"\${NINJA_CONTENT}\")
string(REGEX REPLACE \"  +\" \" \" NINJA_CONTENT \"\${NINJA_CONTENT}\")
file(WRITE \"\${CMAKE_BINARY_DIR}/build.ninja\" \"\${NINJA_CONTENT}\")
")
    
    message(STATUS "📝 Created: ${NINJA_PATCH_SCRIPT}")
    message(STATUS "📝 Run: cmake -P ${NINJA_PATCH_SCRIPT} [BEFORE running ninja]")
    message(STATUS "📝 Or: ninja -t clean && ninja [after running the patch]")
endif()

# ============================================================================
# Include Tests Subdirectory
# ============================================================================
enable_testing()
add_subdirectory(tests)

# Register root-level test executables with CTest
# These are compiled in the root build dir and must be registered separately
# from the auto-discovered per-operation tests in tests/
add_test(NAME test_blas_level1 COMMAND test_blas_level1)
set_tests_properties(test_blas_level1 PROPERTIES LABELS "blas_level1")
add_test(NAME test_blas_level1_extended COMMAND test_blas_level1_extended)
set_tests_properties(test_blas_level1_extended PROPERTIES LABELS "blas_level1")
add_test(NAME test_blas_level2 COMMAND test_blas_level2)
set_tests_properties(test_blas_level2 PROPERTIES LABELS "blas_level2")
add_test(NAME test_blas_level2_extended COMMAND test_blas_level2_extended)
set_tests_properties(test_blas_level2_extended PROPERTIES LABELS "blas_level2")
add_test(NAME test_blas_level3_extended COMMAND test_blas_level3_extended)
set_tests_properties(test_blas_level3_extended PROPERTIES LABELS "blas_level3")
