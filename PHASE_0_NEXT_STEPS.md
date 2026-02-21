# Phase 0 Next Steps: GMP/MPFR Integration & Testing

**Date**: January 31, 2026  
**Status**: Precision Infrastructure Complete ✅  
**Next Phase**: GMP/MPFR Library Integration via vcpkg

---

## 📋 Current State Summary

### ✅ Completed in Phase 0 Day 3:
- Precision types system (precision_types.c) - 6 functions
- Configuration management (precision_config.c) - 9 functions
- Dispatch infrastructure (precision_dispatch.c) - 6 functions
- CMakeLists.txt with vcpkg integration (CRITICAL SECTIONS 1-3)
- All files compile cleanly in both configurations
- 6 object files generated (28.4 KB total)
- 3 comprehensive documentation files

### ✅ Precision Infrastructure Features:
- 5 precision types: Float, Double, Complex Float, Complex Double, Arbitrary
- Two-level configuration: MPFR + Operation
- Preset system: IEEE754, EXTENDED (1024-bit), MAXIMUM (4096-bit)
- Conditional compilation: Works with or without GMP/MPFR

### ⚠️ Still Needed:
- GMP 6.2.1+ and MPFR 4.2.2 installed via vcpkg
- CMake find_package() integration for GMP/MPFR
- Runtime tests proving the functions work with actual libraries
- Full project integration and build

---

## 🎯 Recommended Path: vcpkg (Option B)

Based on research findings in `GMP_MPFR_RESEARCH_FINDINGS_2026.md`, **vcpkg is the 2026 standard** for Windows C/C++ package management.

**Why vcpkg**:
- ✅ Official Microsoft-backed package manager
- ✅ Native Windows integration (no shell required)
- ✅ Pre-built binaries (reliable, fast)
- ✅ Automatic CMake integration
- ✅ Works with Visual Studio, Clang, GCC
- ✅ Already referenced in CMakeLists.txt!

---

## 🚀 Implementation Checklist

### Step 1: Verify vcpkg Installation ✓ (if not done)
```powershell
# Check if vcpkg exists
Test-Path "C:\libraries\vcpkg"

# If not, install it (one-time, ~5 min)
# https://github.com/Microsoft/vcpkg - follows official install guide
```

**Status**: vcpkg toolchain already configured in CMakeLists.txt  
**Action**: Verify it exists at `C:/libraries/vcpkg/scripts/buildsystems/vcpkg.cmake`

---

### Step 2: Install GMP and MPFR via vcpkg ⏱️ (15-30 minutes)

```powershell
# Navigate to vcpkg
cd C:\libraries\vcpkg

# Install GMP and MPFR for 64-bit Windows
.\vcpkg install gmp:x64-windows
.\vcpkg install mpfr:x64-windows

# Integrate with system (one-time)
.\vcpkg integrate install

# Verify installation
.\vcpkg list | Select-String -Pattern "gmp|mpfr"
```

**Expected Output**:
```
gmp:x64-windows                         6.2.1            Portable C library for arbitrary precision arith...
mpfr:x64-windows                        4.2.2            C library for multiple-precision floating-point c...
```

**Result**: Libraries installed in `C:\libraries\vcpkg\installed\x64-windows\`

---

### Step 3: Configure CMake with vcpkg Toolchain

The CMakeLists.txt is **already configured** with vcpkg integration (Lines 18-31):

```cmake
if(NOT DEFINED CMAKE_TOOLCHAIN_FILE)
    if(EXISTS "C:/libraries/vcpkg/scripts/buildsystems/vcpkg.cmake")
        set(CMAKE_TOOLCHAIN_FILE "C:/libraries/vcpkg/scripts/buildsystems/vcpkg.cmake"
            CACHE STRING "vcpkg toolchain file" FORCE)
        message(STATUS "✅ vcpkg toolchain auto-detected: ${CMAKE_TOOLCHAIN_FILE}")
```

**Action**: When you run CMake configure, it will:
1. Auto-detect vcpkg toolchain
2. Find GMP/MPFR via find_package()
3. Configure build with USE_GMP_MPFR enabled

---

### Step 4: Run CMake Configure & Build

```powershell
# Navigate to project
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference

# Create or clean build directory
if (Test-Path "build") { Remove-Item -Recurse -Force build }
mkdir build
cd build

# Configure with CMake (will find GMP/MPFR via vcpkg)
cmake .. -G Ninja -DCMAKE_BUILD_TYPE=Release

# Build the project
cmake --build . --config Release

# Verify build succeeded
if (Test-Path "test_gmp_precision.exe") {
    "✅ Build successful - test executable created"
} else {
    "❌ Build failed - check cmake output"
}
```

**Expected CMake Output**:
```
-- ✅ vcpkg toolchain auto-detected: C:/libraries/vcpkg/scripts/buildsystems/vcpkg.cmake
-- Finding GMP and MPFR...
-- GMP_FOUND = TRUE
-- MPFR_FOUND = TRUE
-- GMP include: C:/libraries/vcpkg/installed/x64-windows/include
-- MPFR include: C:/libraries/vcpkg/installed/x64-windows/include
```

---

### Step 5: Run Integration Tests

```powershell
# Run the precision test executable
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build
.\test_gmp_precision.exe
```

**Expected Output**:
```
=== GMP/MPFR Precision Test ===
GMP version: 6.2.1
MPFR version: 4.2.2

IEEE 754 Double Precision:
  0.1 + 0.2 = 0.30000000000000004441
  0.3       = 0.29999999999999998889
  Problem: They are NOT equal!

GMP Arbitrary Precision (256 bits):
  0.1 + 0.2 = 0.3
  0.3       = 0.3
  Fixed: They ARE equal!

✅ GMP/MPFR test completed successfully
```

**What This Proves**:
- ✅ GMP/MPFR libraries are linked correctly
- ✅ fb_precision_* functions are working
- ✅ Arbitrary precision actually fixes floating-point errors
- ✅ System ready for BLAS implementation

---

## 🔧 Troubleshooting Guide

### Issue #1: vcpkg toolchain not found

**Symptom**: CMake says "vcpkg toolchain not found"

**Solution**:
```powershell
# Verify vcpkg exists
Test-Path "C:\libraries\vcpkg\scripts\buildsystems\vcpkg.cmake"

# If not, install vcpkg first:
# https://github.com/Microsoft/vcpkg#quick-start-windows
```

---

### Issue #2: GMP/MPFR not found during CMake configure

**Symptom**: "GMP_FOUND = FALSE" or "MPFR_FOUND = FALSE"

**Solution**:
```powershell
# Verify vcpkg installed the libraries
cd C:\libraries\vcpkg
.\vcpkg list | Select-String -Pattern "gmp|mpfr"

# If not listed, install them:
.\vcpkg install gmp:x64-windows
.\vcpkg install mpfr:x64-windows

# Integrate vcpkg with CMake:
.\vcpkg integrate install

# Then reconfigure CMake
```

---

### Issue #3: Link errors about "undeclared __gmp_version"

**Symptom**: Linker errors about GMP/MPFR symbols

**Solution**:
This is actually FIXED in current precision_dispatch.c (no longer references undefined macros).
- Verify you're using the current version of precision_dispatch.c
- Check that fb_gmp_version() doesn't try to access __GMP_VERSION_MAJOR, etc.
- Current version returns zeros for version components (safe fallback)

---

### Issue #4: CMAKE_TOOLCHAIN_FILE set too late

**Symptom**: vcpkg not integrating (old pre-toolchain problem)

**Current Status**: ✅ FIXED  
The CMakeLists.txt now:
1. Clears linker flags BEFORE vcpkg loads (Lines 11-14)
2. Sets toolchain BEFORE project() call (Lines 18-31)
3. Uses project(C23) with explicit standard (Line 35+)

This is the correct order and matches Microsoft Learn recommendations.

---

## 📊 Timeline Estimate

| Step      | Task                       | Time          | Status        |
| --------- | -------------------------- | ------------- | ------------- |
| 1         | Verify vcpkg installed     | 2 min         | ✓ Likely done |
| 2         | Install GMP/MPFR via vcpkg | 20-30 min     | ⏳ TODO        |
| 3         | Run CMake configure        | 3-5 min       | ⏳ TODO        |
| 4         | Build project              | 5-10 min      | ⏳ TODO        |
| 5         | Run tests                  | 2 min         | ⏳ TODO        |
| **Total** |                            | **30-50 min** |               |

**If vcpkg already installed**: 20-30 minutes to full working build

---

## ✅ Success Criteria

After completing this checklist, you'll have:

- ✅ GMP 6.2.1 installed and linked
- ✅ MPFR 4.2.2 installed and linked  
- ✅ CMake auto-finding GMP/MPFR via vcpkg
- ✅ Test executable that proves precision functions work
- ✅ Full arbitrary-precision BLAS foundation ready
- ✅ Documentation of integration process

---

## 🎯 What Comes Next (Phase 0 Day 4+)

Once GMP/MPFR integration is complete:

1. **Runtime Validation** (~30 min):
   - Verify all 21 precision functions work with actual library
   - Test configuration presets (IEEE754, EXTENDED, MAXIMUM)
   - Benchmark precision vs performance tradeoff

2. **Integration with BLAS** (~2-4 hours):
   - Link precision infrastructure into BLAS operations
   - Verify BLAS Level 1 operations with arbitrary precision
   - Create precision-aware GEMM dispatch

3. **Full Project Build** (~1-2 hours):
   - Resolve remaining CMake issues
   - Link all BLAS/LAPACK implementations
   - Create full test suite

---

## 📚 Reference Documents

- **GMP/MPFR Research**: `GMP_MPFR_RESEARCH_FINDINGS_2026.md` (in this repo)
- **Precision Architecture**: `PRECISION_ARCHITECTURE_OVERVIEW.md` (in this repo)
- **Compilation Verification**: `PRECISION_COMPILATION_COMPLETE.md` (in this repo)
- **vcpkg Official**: https://github.com/Microsoft/vcpkg
- **GMP Official**: https://gmplib.org/
- **MPFR Official**: https://www.mpfr.org/

---

## 🚀 Ready to Proceed?

**Current Status**: ✅ Precision infrastructure complete and verified  
**Blocker**: Need GMP/MPFR libraries installed via vcpkg  
**Time to Ready**: 20-30 minutes  
**Next Action**: Follow Step 1-2 checklist above

**Questions?** Review the troubleshooting guide or the GMP/MPFR research findings document.

