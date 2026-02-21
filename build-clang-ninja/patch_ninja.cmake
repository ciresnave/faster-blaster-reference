
# Patch build.ninja to remove problematic Windows import library flags
file(READ "${CMAKE_BINARY_DIR}/build.ninja" NINJA_CONTENT)
string(REGEX REPLACE "-Wl,--out-implib[^ ]+" "" NINJA_CONTENT "${NINJA_CONTENT}")
string(REGEX REPLACE "-Wl,--major-image-version[^ ]+" "" NINJA_CONTENT "${NINJA_CONTENT}")
string(REGEX REPLACE "-Wl,--minor-image-version[^ ]+" "" NINJA_CONTENT "${NINJA_CONTENT}")
string(REGEX REPLACE "  +" " " NINJA_CONTENT "${NINJA_CONTENT}")
file(WRITE "${CMAKE_BINARY_DIR}/build.ninja" "${NINJA_CONTENT}")
message(STATUS "✅ Patched build.ninja to remove Windows import library flags")

