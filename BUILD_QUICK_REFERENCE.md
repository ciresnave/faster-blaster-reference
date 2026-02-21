# Build Quick Reference - Phase 0 Day 2 Complete

## One-Command Build

```powershell
# Full reproducible build (copy-paste ready)
cd "c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build" ; `
  cmake .. -GNinja ; `
  python ../patch_ninja.py CMakeFiles/rules.ninja ; `
  cmake --build . --config Release ; `
  $env:PATH = "C:\msys64\mingw64\bin;" + $env:PATH ; `
  .\test_gmp_precision.exe
```

## Step-by-Step Manual Build

### 1. Configure CMake
```powershell
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build
cmake .. -GNinja
```
**Expected output**: `✓ MinGW64 GMP/MPFR libraries detected`

### 2. Patch Ninja Rules
```powershell
python ../patch_ninja.py CMakeFiles/rules.ninja
```
**Expected output**: `✓ Patched CMakeFiles/rules.ninja - DLL flags removed`

### 3. Build
```powershell
cmake --build . --config Release
```
**Expected output**:
```
[1/2] Building C object ...
[2/2] Linking C executable test_gmp_precision.exe
✓ 100%
```

### 4. Execute Tests
```powershell
$env:PATH = "C:\msys64\mingw64\bin;" + $env:PATH
.\test_gmp_precision.exe
```

**Expected output** (first few lines):
```
FASTER-BLASTER REFERENCE - PHASE 0 DAY 1 PRECISION TEST
January 31, 2026

TEST 1: IEEE 754 Decimal Limitation
  Result: ✅ a + b != c (5.551115e-17 error)

TEST 2: Hilbert Matrix (Ill-Conditioning)
  Result: ✅ Condition numbers properly computed
...
TEST 4: MPFR Arbitrary Precision (256 bits)
  a + b == c? ✅ EXACT
...
PHASE 0 DAY 1 STATUS: ✅ COMPLETE
```

---

## Troubleshooting

### Problem: `fatal error LNK1181: cannot open input file`
**Solution**: Run `patch_ninja.py` after CMake generates, before build

### Problem: `error LNK2019: unresolved external symbol __imp_mpfr_*`
**Solution**: Check that CMakeLists.txt links to `.dll.a` import libraries, not `.a` static libraries

### Problem: `libgmp-10.dll not found` at runtime
**Solution**: Add MinGW64 bin to PATH:
```powershell
$env:PATH = "C:\msys64\mingw64\bin;" + $env:PATH
```

### Problem: `GMP/MPFR NOT AVAILABLE` in test output
**Solution**: Check that `USE_GMP_MPFR=1` compile definition is in CMakeLists.txt:
```cmake
target_compile_definitions(test_gmp_precision PRIVATE USE_GMP_MPFR=1)
```

---

## Key Files

| File                             | Purpose          | Status                    |
| -------------------------------- | ---------------- | ------------------------- |
| CMakeLists.txt (lines 290-310)   | GMP/MPFR linking | ✅ Working                 |
| patch_ninja.py                   | Remove DLL flags | ✅ Essential               |
| test_gmp_precision.exe (148 KB)  | Test executable  | ✅ Built & tested          |
| test_gmp_precision.c (691 lines) | Test source      | ✅ Compiling with GMP/MPFR |

---

## Critical Path

✅ GMP 6.3.0 (MinGW64) → libgmp.dll.a (import library)  
✅ MPFR 4.2.2 (MinGW64) → libmpfr.dll.a (import library)  
✅ CMake detects both libraries  
✅ patch_ninja.py removes vcpkg DLL flags  
✅ Linker resolves __imp_* symbols from .dll.a import libraries  
✅ Runtime loads libgmp-10.dll and libmpfr-6.dll from PATH  
✅ All tests execute and pass  

---

## Last Verified

- **Date**: January 31, 2026 2:18:00 PM
- **Executable**: test_gmp_precision.exe (148,480 bytes)
- **Tests Passed**: 6/6 ✅
- **GMP Version**: 6.3.0 ✅
- **MPFR Version**: 4.2.2 ✅
- **Precision Validation**: 0.1 + 0.2 = 0.3 EXACT ✅

---

**Status**: 🎉 **Phase 0 Day 2 COMPLETE - Production Ready**

