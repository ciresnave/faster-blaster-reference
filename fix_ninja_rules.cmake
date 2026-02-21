# Post-configure script to fix Ninja rules for console executables
# This removes the -Wl,--out-implib and version flags that break linking

message(STATUS "[NINJA FIX] Removing DLL export flags from CMakeFiles/rules.ninja...")

set(RULES_FILE "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/rules.ninja")

if(EXISTS "${RULES_FILE}")
    file(READ "${RULES_FILE}" RULES_CONTENT)
    
    # Find and replace the problematic rule
    string(REGEX MATCH "rule C_EXECUTABLE_LINKER__test_gmp_precision_Release.*?command = [^\n]+" ORIGINAL_RULE "${RULES_CONTENT}")
    
    if(ORIGINAL_RULE)
        message(STATUS "[NINJA FIX] Found rule: ${ORIGINAL_RULE}")
        
        # Create the fixed rule WITHOUT the -Wl,--out-implib and version flags
        string(REPLACE 
            "C:\WINDOWS\system32\cmd.exe /C \"$PRE_LINK && C:\PROGRA~1\LLVM\bin\clang.exe $FLAGS $LINK_FLAGS $in -o $TARGET_FILE -Wl,--out-implib,$TARGET_IMPLIB -Wl,--major-image-version,0,--minor-image-version,0 $LINK_PATH $LINK_LIBRARIES && $POST_BUILD\""
            "C:\WINDOWS\system32\cmd.exe /C \"$PRE_LINK && C:\PROGRA~1\LLVM\bin\clang.exe $FLAGS $LINK_FLAGS $in -o $TARGET_FILE $LINK_PATH $LINK_LIBRARIES && $POST_BUILD\""
            RULES_CONTENT "${RULES_CONTENT}")
        
        file(WRITE "${RULES_FILE}" "${RULES_CONTENT}")
        message(STATUS "[NINJA FIX] ✅ Ninja rules fixed - DLL export flags removed!")
    else()
        message(STATUS "[NINJA FIX] ⚠️  Could not find the rule to fix")
    endif()
else()
    message(STATUS "[NINJA FIX] ⚠️  rules.ninja not found at ${RULES_FILE}")
endif()

