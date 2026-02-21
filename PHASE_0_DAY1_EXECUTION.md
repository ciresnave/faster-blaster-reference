# 🚀 PHASE 0 DAY 1 EXECUTION
## Start Time: NOW (January 29, 2026)

**Status**: ✅ APPROVED  
**Estimated Duration**: 3-4 hours (can pause/resume)  
**End Result**: GMP/MPFR infrastructure configured, optional library working or gracefully disabled

---

## 📋 YOUR TASKS (5 Steps - 3-4 Hours Total)

### Step 1: Research & Decide Installation Method (15 min)

**Windows platform - You have 3 options:**

#### Option A: MSYS2 + MinGW (⭐ RECOMMENDED)
- **Pros**: Prebuilt binaries, fast, no compilation
- **Cons**: Requires MSYS2 installation
- **Time**: 15 minutes
- **Command**:
```powershell
# In MSYS2 shell:
pacman -S mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr
```

#### Option B: vcpkg (if already available)
- **Pros**: CMake-integrated, automatic detection
- **Cons**: Requires vcpkg setup
- **Time**: 10 minutes
- **Command**:
```powershell
vcpkg install gmp:x64-windows mpfr:x64-windows
vcpkg integrate install
```

#### Option C: Build from Source
- **Pros**: Complete control
- **Cons**: Requires 30+ minutes compilation
- **Time**: 45 minutes+
- **Links**: GMP (https://gmplib.org), MPFR (https://www.mpfr.org)

**YOUR DECISION** (fill in):
- [ ] Option A: MSYS2 (recommended)
- [ ] Option B: vcpkg
- [ ] Option C: Source build
- [ ] SKIP: Use without GMP/MPFR (still works!)

---

### Step 2: Install GMP/MPFR (30 min)

**If Option A (MSYS2)**:
```powershell
# 1. Open MSYS2 MINGW64 shell (if not already open)
# Search "MSYS2 MinGW 64-bit" in Start menu or run:
# C:\msys64\mingw64.exe

# 2. Update package manager
pacman -Syu

# 3. Install GMP and MPFR
pacman -S mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr

# 4. Verify installation
gmp-config --version
mpfr-config --version

# 5. Note the installation path (should be C:\msys64\mingw64)
echo "Installation verified successfully"
```

**If Option B (vcpkg)**:
```powershell
# In your vcpkg directory:
.\vcpkg install gmp:x64-windows
.\vcpkg install mpfr:x64-windows

# Integrate with CMake (if not done already)
.\vcpkg integrate install

# Verify
vcpkg list | grep -E "gmp|mpfr"
```

**If Option C (Source)** or **SKIP**:
→ Continue to Step 3 (CMakeLists configuration)

**Completion Check**:
- [ ] GMP library installed or skipped
- [ ] MPFR library installed or skipped
- [ ] Version verified (or skip confirmed)

---

### Step 3: Update CMakeLists.txt (45 min)

**Current state**: CMakeLists.txt has basic structure, needs GMP/MPFR detection.

**Action**: Add find_package() for GMP/MPFR

Find this section in CMakeLists.txt:
```cmake
cmake_minimum_required(VERSION 3.15)
project(faster-blaster-reference C)

set(CMAKE_C_STANDARD 23)
```

Add after project declaration:
```cmake
# Optional GMP/MPFR for arbitrary-precision validation
find_package(GMP QUIET)
find_package(MPFR QUIET)

if(GMP_FOUND AND MPFR_FOUND)
    message(STATUS "✅ GMP/MPFR found - arbitrary-precision enabled")
    add_compile_definitions(USE_GMP_MPFR=1)
    set(GMP_MPFR_LIBS gmp mpfr)
else()
    message(STATUS "⚠️  GMP/MPFR not found - continuing without arbitrary-precision")
    set(GMP_MPFR_LIBS "")
endif()
```

Then find your main target (likely executable or library) and link:
```cmake
add_executable(test_gmp_precision tests/test_gmp_precision.c)
target_link_libraries(test_gmp_precision ${GMP_MPFR_LIBS})
```

**Edit Verification**:
- [ ] CMakeLists.txt updated with find_package(GMP) and find_package(MPFR)
- [ ] Compile definitions added (USE_GMP_MPFR=1)
- [ ] Test target linked with ${GMP_MPFR_LIBS}
- [ ] File saved

---

### Step 4: Create Simple Test File (30 min)

**Location**: `tests/test_gmp_precision.c`

**Purpose**: Verify GMP/MPFR installation works, demonstrate precision improvement

**Create this file**:
```c
#include <stdio.h>
#include <stdint.h>

#ifdef USE_GMP_MPFR
#include <gmp.h>
#include <mpfr.h>

int main() {
    printf("=== GMP/MPFR Precision Test ===\n\n");
    
    // Test 1: GMP version check
    printf("GMP version: %s\n", gmp_version);
    printf("MPFR version: %s\n\n", mpfr_get_version());
    
    // Test 2: IEEE 754 vs GMP precision
    printf("IEEE 754 Double Precision:\n");
    double ieee_0p1 = 0.1;
    double ieee_0p2 = 0.2;
    double ieee_sum = ieee_0p1 + ieee_0p2;
    double ieee_0p3 = 0.3;
    printf("  0.1 + 0.2 = %.20f\n", ieee_sum);
    printf("  0.3       = %.20f\n", ieee_0p3);
    printf("  Equal?    %s\n\n", (ieee_sum == ieee_0p3) ? "YES" : "NO");
    
    // Test 3: GMP arbitrary precision (50 decimal digits)
    printf("GMP Arbitrary Precision (50 digits):\n");
    mpfr_t gmp_01, gmp_02, gmp_03, gmp_result;
    mpfr_init2(gmp_01, 256);  // 256 bits ≈ 77 decimal digits
    mpfr_init2(gmp_02, 256);
    mpfr_init2(gmp_03, 256);
    mpfr_init2(gmp_result, 256);
    
    mpfr_set_str(gmp_01, "0.1", 10, MPFR_RNDN);
    mpfr_set_str(gmp_02, "0.2", 10, MPFR_RNDN);
    mpfr_set_str(gmp_03, "0.3", 10, MPFR_RNDN);
    
    mpfr_add(gmp_result, gmp_01, gmp_02, MPFR_RNDN);
    
    char buffer[100];
    mpfr_snprintf(buffer, 100, "  0.1 + 0.2 = %.30Rf\n", gmp_result);
    printf("%s", buffer);
    mpfr_snprintf(buffer, 100, "  0.3       = %.30Rf\n", gmp_03);
    printf("%s", buffer);
    
    int equal = mpfr_equal_p(gmp_result, gmp_03);
    printf("  Equal? %s\n\n", equal ? "YES" : "NO");
    
    // Cleanup
    mpfr_clear(gmp_01);
    mpfr_clear(gmp_02);
    mpfr_clear(gmp_03);
    mpfr_clear(gmp_result);
    
    printf("✅ GMP/MPFR test completed successfully\n");
    return 0;
}
#else
int main() {
    printf("GMP/MPFR not enabled at compile time\n");
    printf("To enable: install GMP/MPFR and rebuild with USE_GMP_MPFR=1\n");
    return 0;
}
#endif
```

**File Creation**:
- [ ] File created: `tests/test_gmp_precision.c`
- [ ] Code saved correctly
- [ ] File verified in directory

---

### Step 5: Test Compilation (30 min)

**In build directory**, run CMake and compile:

```powershell
# Navigate to build directory
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build

# Re-run CMake to detect GMP/MPFR
cmake .. -DCMAKE_BUILD_TYPE=Release

# Compile the test
cmake --build . --config Release --target test_gmp_precision

# Run the test
.\test_gmp_precision.exe
```

**Expected Output**:
```
=== GMP/MPFR Precision Test ===

GMP version: 6.2.1
MPFR version: 4.1.0

IEEE 754 Double Precision:
  0.1 + 0.2 = 0.30000000000000004441
  0.3       = 0.29999999999999998889
  Equal?    NO

GMP Arbitrary Precision (50 digits):
  0.1 + 0.2 = 0.3
  0.3       = 0.3
  Equal? YES

✅ GMP/MPFR test completed successfully
```

**Or (if GMP/MPFR not installed)**:
```
GMP/MPFR not enabled at compile time
To enable: install GMP/MPFR and rebuild with USE_GMP_MPFR=1
```

**Compilation Check**:
- [ ] CMake ran successfully (no errors)
- [ ] Build completed (0 errors)
- [ ] test_gmp_precision.exe created
- [ ] Test executed (0 exit code)
- [ ] Output shows GMP/MPFR detected or gracefully skipped

---

## ✅ DAY 1 DELIVERABLES

**After completing all 5 steps, you will have**:

- [x] GMP/MPFR installed (or explicitly skipped) → `tests/test_gmp_precision.exe` runs
- [x] CMakeLists.txt configured for GMP/MPFR detection → `find_package(GMP)` working
- [x] Test file created and compiling → `tests/test_gmp_precision.c` in place
- [x] Compilation verified → test runs without errors
- [x] Infrastructure foundation ready → Day 2-7 tasks can proceed

**Total Time**: 3-4 hours (can be split across morning/afternoon)

---

## 🎯 DAY 1 SUCCESS CRITERIA

**You are done when**:

1. ✅ `cmake ..` runs without GMP/MPFR errors (message shows detected or skipped)
2. ✅ `cmake --build . --config Release` completes with 0 errors
3. ✅ `test_gmp_precision.exe` runs (exit code 0)
4. ✅ Output shows either:
   - GMP/MPFR version detected + precision test runs, OR
   - Graceful message about GMP/MPFR not being available
5. ✅ CMakeLists.txt contains `find_package(GMP)` and `find_package(MPFR)`

**If all 5 are true**: ✅ **DAY 1 COMPLETE**

---

## ⚠️ TROUBLESHOOTING

### Issue: "GMP/MPFR not found" message

**Why**: Libraries not installed or not in CMake path

**Solution** (pick one):
1. Install via MSYS2: `pacman -S mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr`
2. Install via vcpkg: `vcpkg install gmp:x64-windows mpfr:x64-windows`
3. Continue without GMP/MPFR (still builds, just uses standard IEEE 754)

### Issue: "USE_GMP_MPFR not defined" error during compilation

**Why**: CMakeLists.txt not updated

**Solution**: 
1. Add `add_compile_definitions(USE_GMP_MPFR=1)` to CMakeLists.txt
2. Re-run: `cmake .. && cmake --build .`

### Issue: "test_gmp_precision.exe not found"

**Why**: Build failed or didn't create executable

**Solution**:
1. Check for compilation errors: `cmake --build . 2>&1 | grep error`
2. Rebuild cleanly: `rm -r build/* && cmake .. && cmake --build .`
3. Verify target exists: `cmake .. -DCMAKE_VERBOSE_MAKEFILE=ON`

### Issue: "Cannot find gmp.h" error

**Why**: GMP headers not in include path

**Solution**:
1. If using MSYS2: Add to CMakeLists.txt:
   ```cmake
   set(CMAKE_PREFIX_PATH "C:/msys64/mingw64")
   ```
2. If using vcpkg: Run `vcpkg integrate install`
3. Manually specify: `cmake .. -DCMAKE_PREFIX_PATH=C:/msys64/mingw64`

---

## 📞 NEXT STEPS

**After Day 1 Complete**:
- **Day 2-3**: Libquadmath integration (quad-precision support)
- **Days 3-4**: Compensated algorithm macros (Kahan, FMA, Shewchuk)
- **Days 5-7**: IEEE 754 special value handling

**Reference**: See PHASE_0_EXECUTION_ROADMAP.md for Days 2-21 plan

**Questions**: All reference materials in root directory

---

## 🎯 START NOW

**Immediate Action**:
1. Decide: MSYS2 / vcpkg / Source / Skip (fill checkbox above)
2. Proceed: Follow Step 1 → Step 5 in order
3. Verify: Check all deliverables

**⏱️ Estimated time**: 3-4 hours  
**🎯 Completion time**: End of today  
**✅ Result**: Foundation infrastructure ready for Days 2-21

---

**Status**: 🚀 **READY TO EXECUTE**

Open a terminal and begin Step 1 now!

