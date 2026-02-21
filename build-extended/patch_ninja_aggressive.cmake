# Aggressive patch script to remove Windows import library flags from build.ninja
file(READ "${CMAKE_BINARY_DIR}/build.ninja" NINJA_CONTENT)
string(REGEX REPLACE "-Wl,--out-implib,[^ ]+" "" NINJA_CONTENT "${NINJA_CONTENT}")
string(REGEX REPLACE "-Wl,--out-implib=[^ ]+" "" NINJA_CONTENT "${NINJA_CONTENT}")
string(REGEX REPLACE "-Wl,--major-image-version[,=][0-9,]+" "" NINJA_CONTENT "${NINJA_CONTENT}")
string(REGEX REPLACE "-Wl,--minor-image-version[,=][0-9,]+" "" NINJA_CONTENT "${NINJA_CONTENT}")
string(REGEX REPLACE "TARGET_IMPLIB = [^\n]*" "TARGET_IMPLIB =" NINJA_CONTENT "${NINJA_CONTENT}")
string(REGEX REPLACE "  +" " " NINJA_CONTENT "${NINJA_CONTENT}")
file(WRITE "${CMAKE_BINARY_DIR}/build.ninja" "${NINJA_CONTENT}")
message(STATUS "✅ Patched build.ninja")

