# Final patch to build.ninja - removes all Windows-specific linker flags
# that are incompatible with lld-link
if(EXISTS "${CMAKE_BINARY_DIR}/build.ninja")
    file(READ "${CMAKE_BINARY_DIR}/build.ninja" NINJA_CONTENT)
    
    # Count original size for logging
    string(LENGTH "${NINJA_CONTENT}" ORIG_SIZE)
    
    # AGGRESSIVELY remove all -Wl,--out-implib flags and Windows version flags
    # These must be on the same line as their value (no spaces between comma)
    string(REGEX REPLACE "-Wl,--out-implib,[^ ]+" "" NINJA_CONTENT "${NINJA_CONTENT}")
    string(REGEX REPLACE "-Wl,--major-image-version,[^ ]+" "" NINJA_CONTENT "${NINJA_CONTENT}")
    string(REGEX REPLACE "-Wl,--minor-image-version,[^ ]+" "" NINJA_CONTENT "${NINJA_CONTENT}")
    
    # Clean up multiple spaces
    string(REGEX REPLACE "  +" " " NINJA_CONTENT "${NINJA_CONTENT}")
    
    # Write back
    file(WRITE "${CMAKE_BINARY_DIR}/build.ninja" "${NINJA_CONTENT}")
    
    string(LENGTH "${NINJA_CONTENT}" NEW_SIZE)
    message(STATUS "✅ final_ninja_patch: Patched build.ninja ( →  bytes)")
else()
    message(WARNING "build.ninja not found")
endif()
