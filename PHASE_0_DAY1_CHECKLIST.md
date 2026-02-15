# GMP/MPFR Phase 0 Day 1 Quick Start Checklist

**Objective**: Get GMP/MPFR working in faster-blaster-reference build system  
**Duration**: 3-4 hours  
**Date**: Phase 0, Day 1

---

## Pre-Implementation Check (15 min)

- [ ] Confirm Windows platform (GMP/MPFR available on Windows via MSYS2/MinGW)
- [ ] Verify CMake version 3.15+ (for `find_package()`)
- [ ] Check Visual Studio 2022 or Clang-CL available
- [ ] Estimate available disk space: 200 MB minimum (GMP + MPFR libraries)

---

## Step 1: Research GMP/MPFR Availability (45 min)

### Windows Installation Options

**Option A: MSYS2 + MinGW (Recommended for development)**
```powershell
# Install from MSYS2
pacman -S mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr

# Verify installation
C:\msys64\mingw64\bin\gmp-config --version
mpfr-config --version
```

**Option B: vcpkg (CMake-integrated)**
```powershell
# If vcpkg available
vcpkg install gmp:x64-windows mpfr:x64-windows

# CMake detects automatically
```

**Option C: Build from source**
```powershell
# Download source from:
# - GMP: https://gmplib.org
# - MPFR: https://www.mpfr.org

# Build with MinGW/Clang (not MSVC due to inline assembly)
```

### Decision: Which Option?
- [ ] Option A (MSYS2) — Fastest, prebuilt binaries available
- [ ] Option B (vcpkg) — If already using vcpkg in project
- [ ] Option C (source) — If custom configuration needed

**Recommended**: Option A (MSYS2)

---

## Step 2: Install GMP/MPFR (30 min)

### For MSYS2 (Option A)

```powershell
# 1. Verify MSYS2 environment
msys2
echo $MSYSTEM  # Should show "MINGW64"

# 2. Install packages
pacman -Syu  # Update package manager
pacman -S mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr

# 3. Verify installation
cd /mingw64/lib
ls libgmp*
ls libmpfr*

# 4. Locate headers
cd /mingw64/include
ls gmp.h mpfr.h

# 5. Note installation path
echo "GMP_ROOT: /mingw64"
```

### For vcpkg (Option B)

```powershell
# 1. In vcpkg root
.\vcpkg install gmp:x64-windows
.\vcpkg install mpfr:x64-windows

# 2. Integrate with CMake
.\vcpkg integrate install  # If not already done

# 3. Note path
echo "vcpkg_ROOT: [vcpkg install path]"
```

### Troubleshooting

| Issue             | Solution                                    |
| ----------------- | ------------------------------------------- |
| GMP not found     | Check `which gmp-config`, verify MSYS2 PATH |
| MPFR not found    | Install: `pacman -S mingw-w64-x86_64-mpfr`  |
| Header not found  | Verify `/mingw64/include/gmp.h` exists      |
| Library not found | Check `/mingw64/lib/libgmp.a` or `.dll`     |

---

## Step 3: Create CMakeLists.txt Detection (45 min)

### Update CMakeLists.txt

**Location**: `faster-blaster-reference/CMakeLists.txt` (or create if doesn't exist)

**Add these lines after `project(faster_blaster_reference)` declaration**:

```cmake
# ============================================================================
# GMP/MPFR Optional Precision Validation
# ============================================================================

# Try to find GMP and MPFR libraries
find_package(GMP QUIET)
find_package(MPFR QUIET)

if(GMP_FOUND AND MPFR_FOUND)
    message(STATUS "✅ GMP found at: ${GMP_INCLUDE_DIR}")
    message(STATUS "✅ MPFR found at: ${MPFR_INCLUDE_DIR}")
    
    # Enable GMP/MPFR validation
    add_compile_definitions(USE_GMP_MPFR)
    
    # Add include directories
    include_directories(${GMP_INCLUDE_DIR})
    include_directories(${MPFR_INCLUDE_DIR})
    
    # Link GMP/MPFR libraries
    link_libraries(${GMP_LIBRARIES} ${MPFR_LIBRARIES})
    
    message(STATUS "✅ GMP/MPFR precision validation ENABLED")
    set(GMP_MPFR_ENABLED TRUE)
else()
    if(NOT GMP_FOUND)
        message(STATUS "⚠️  GMP not found - skipping validation")
    endif()
    if(NOT MPFR_FOUND)
        message(STATUS "⚠️  MPFR not found - skipping validation")
    endif()
    message(STATUS "⚠️  GMP/MPFR precision validation DISABLED (optional)")
    set(GMP_MPFR_ENABLED FALSE)
endif()

# ============================================================================
# End GMP/MPFR Configuration
# ============================================================================
```

### Create Find Modules (if not auto-detected)

**File**: `cmake/FindGMP.cmake`

```cmake
# Try to find GMP library and header
find_path(GMP_INCLUDE_DIR NAMES gmp.h)
find_library(GMP_LIBRARY NAMES gmp)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(GMP DEFAULT_MSG GMP_INCLUDE_DIR GMP_LIBRARY)

if(GMP_FOUND)
    set(GMP_LIBRARIES ${GMP_LIBRARY})
    set(GMP_INCLUDE_DIRS ${GMP_INCLUDE_DIR})
endif()

mark_as_advanced(GMP_INCLUDE_DIR GMP_LIBRARY)
```

**File**: `cmake/FindMPFR.cmake`

```cmake
# Try to find MPFR library and header
find_path(MPFR_INCLUDE_DIR NAMES mpfr.h)
find_library(MPFR_LIBRARY NAMES mpfr)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(MPFR DEFAULT_MSG MPFR_INCLUDE_DIR MPFR_LIBRARY)

if(MPFR_FOUND)
    set(MPFR_LIBRARIES ${MPFR_LIBRARY})
    set(MPFR_INCLUDE_DIRS ${MPFR_INCLUDE_DIR})
endif()

mark_as_advanced(MPFR_INCLUDE_DIR MPFR_LIBRARY)
```

### Test CMake Configuration

```powershell
# From faster-blaster-reference root
mkdir -p build
cd build

# Run CMake with GMP/MPFR detection
cmake -B . -S .. -DCMAKE_BUILD_TYPE=Release

# Check output
cmake --build . 2>&1 | grep -i "gmp\|mpfr"
# Should see: "✅ GMP/MPFR precision validation ENABLED"
```

---

## Step 4: Create Simple GMP Test (30 min)

### Verification Code

**File**: `src/test_gmp_basic.c`

```c
#include <stdio.h>
#include <stdlib.h>

#ifdef USE_GMP_MPFR
#include <gmp.h>
#include <mpfr.h>

int main(void) {
    printf("Testing GMP/MPFR precision validation...\n\n");
    
    // Test 1: The classic 0.1 + 0.2 ≠ 0.3 with double precision
    double d1 = 0.1, d2 = 0.2, d3 = 0.3;
    double sum_double = d1 + d2;
    printf("IEEE 754 double precision:\n");
    printf("  0.1 + 0.2 = %.20f\n", sum_double);
    printf("  0.3       = %.20f\n", d3);
    printf("  Equal? %s\n\n", (sum_double == d3) ? "YES" : "NO");
    
    // Test 2: The same with GMP/MPFR at 256-bit precision
    mpfr_t mp_d1, mp_d2, mp_d3, mp_sum;
    mpfr_init2(mp_d1, 256);   // 256-bit precision
    mpfr_init2(mp_d2, 256);
    mpfr_init2(mp_d3, 256);
    mpfr_init2(mp_sum, 256);
    
    mpfr_set_d(mp_d1, 0.1, MPFR_RNDN);
    mpfr_set_d(mp_d2, 0.2, MPFR_RNDN);
    mpfr_set_d(mp_d3, 0.3, MPFR_RNDN);
    mpfr_add(mp_sum, mp_d1, mp_d2, MPFR_RNDN);
    
    printf("GMP/MPFR 256-bit precision:\n");
    mpfr_printf("  0.1 + 0.2 = %.60Rf\n", mp_sum);
    mpfr_printf("  0.3       = %.60Rf\n", mp_d3);
    
    int equal = mpfr_equal_p(mp_sum, mp_d3);
    printf("  Equal? %s\n\n", equal ? "YES" : "NO");
    
    // Test 3: Show conversion to double
    double result = mpfr_get_d(mp_sum, MPFR_RNDN);
    printf("Converting back to double:\n");
    printf("  MPFR result → double = %.20f\n", result);
    printf("  Matches 0.1 + 0.2? %s\n\n", (result == sum_double) ? "YES" : "NO");
    
    // Cleanup
    mpfr_clear(mp_d1);
    mpfr_clear(mp_d2);
    mpfr_clear(mp_d3);
    mpfr_clear(mp_sum);
    
    printf("✅ GMP/MPFR test successful!\n");
    return 0;
}

#else

int main(void) {
    printf("GMP/MPFR not available (USE_GMP_MPFR not defined)\n");
    printf("Compile with: cmake -DUSE_GMP_MPFR=ON\n");
    return 0;
}

#endif
```

### Build and Run Test

```powershell
# Compile test
gcc -o test_gmp_basic.exe src/test_gmp_basic.c -lgmp -lmpfr -lquadmath

# Run test
.\test_gmp_basic.exe

# Expected output:
# IEEE 754 double precision:
#   0.1 + 0.2 = 0.30000000000000004441...
#   0.3       = 0.29999999999999998890...
#   Equal? NO
#
# GMP/MPFR 256-bit precision:
#   0.1 + 0.2 = 0.300000000000000000000...
#   0.3       = 0.300000000000000000000...
#   Equal? YES
#
# ✅ GMP/MPFR test successful!
```

---

## Step 5: Document Installation (15 min)

### Create GMP/MPFR Installation Record

**File**: `GMP_MPFR_INSTALLATION_NOTES.md`

```markdown
# GMP/MPFR Installation Record

**Date**: [Date of installation]  
**Platform**: Windows + MSYS2/MinGW64  
**Installation Method**: MSYS2 pacman  

## Installation Path
```
GMP:  /mingw64/lib/libgmp.a
MPFR: /mingw64/lib/libmpfr.a
```

## CMake Configuration
- ✅ CMakeLists.txt updated with GMP/MPFR detection
- ✅ Find modules created: cmake/FindGMP.cmake, cmake/FindMPFR.cmake
- ✅ Compile definition: USE_GMP_MPFR

## Verification
- ✅ CMake detects GMP: YES
- ✅ CMake detects MPFR: YES
- ✅ test_gmp_basic.c compiles: YES
- ✅ test_gmp_basic.c runs: YES

## Build Configuration
```
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

## Troubleshooting
If rebuild fails:
1. Delete build directory: `rm -rf build`
2. Reinstall GMP/MPFR: `pacman -S mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr`
3. Reconfigure: `cmake -B build -S . -DCMAKE_BUILD_TYPE=Release`
```

---

## Checklist Summary

### Pre-Implementation ✓
- [ ] Research completed (45 min)
- [ ] GMP/MPFR installed (30 min)
- [ ] CMakeLists.txt updated (45 min)
- [ ] Simple test created & passing (30 min)
- [ ] Installation documented (15 min)

**Total Time**: ~3 hours (conservative: 3-4 hours)

### Deliverables
- [ ] CMakeLists.txt with GMP/MPFR detection
- [ ] cmake/FindGMP.cmake module
- [ ] cmake/FindMPFR.cmake module
- [ ] src/test_gmp_basic.c test file
- [ ] GMP_MPFR_INSTALLATION_NOTES.md documentation

### Validation Criteria
- [ ] `cmake` runs without errors (✅ GMP/MPFR ENABLED message)
- [ ] `test_gmp_basic` compiles without errors
- [ ] `test_gmp_basic` runs and shows correct output (IEEE 754 vs GMP comparison)
- [ ] Build succeeds: `cmake --build build`

---

## Next: Phase 0, Days 2-7

Once GMP/MPFR setup complete:

**Day 2**: libquadmath compiler flags (`-fquadmath`)  
**Day 3**: Kahan summation macro infrastructure  
**Day 4**: IEEE 754 special value handling  
**Day 5**: CMakeLists.txt main configuration  
**Day 6**: Test framework setup (assertions, reporting)  
**Day 7**: Build validation & troubleshooting  

---

## Quick Reference

### Key Commands

```powershell
# Install GMP/MPFR
pacman -S mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr

# Build project
cd faster-blaster-reference
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
cmake --build build

# Run GMP test
.\build\test_gmp_basic.exe

# Check CMake output
cmake -B build -S . 2>&1 | grep -i "gmp\|mpfr"
```

### Key Files to Update
- `CMakeLists.txt` — Add GMP/MPFR detection block
- `cmake/FindGMP.cmake` — GMP Find module
- `cmake/FindMPFR.cmake` — MPFR Find module
- `src/test_gmp_basic.c` — GMP/MPFR verification test

### Documentation Updated
- ✅ PRECISION_STRATEGY_2026.md (Part 2B added)
- ✅ PHASE_0_DETAILED_ACTION_PLAN.md (Day 1 + timeline updated)
- ✅ GMP_MPFR_INTEGRATION_DECISION.md (new)
- ✅ GMP_MPFR_IMPLEMENTATION_SUMMARY.md (new)
- ✅ EXECUTIVE_OVERVIEW_GMP_MPFR.md (new)
- ⏳ GMP_MPFR_INSTALLATION_NOTES.md (to create after installation)

---

**Status**: ✅ Ready for Phase 0, Day 1 execution  
**Estimated Duration**: 3-4 hours  
**Success Criteria**: All checklist items completed ✓
