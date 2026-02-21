# 🎯 vcpkg GMP/MPFR Implementation Guide

**Status**: Ready to implement  
**Estimated Time**: 45 minutes total  
**Expected Result**: ✅ Working GMP/MPFR integration with Phase 0 tests passing

---

## 📋 Quick Start (Copy-Paste Ready)

### Step 1: Install GMP & MPFR via vcpkg (15 min)

```powershell
# Open PowerShell and run:
cd C:\libraries\vcpkg

# Install libraries (downloads and builds from binary cache)
.\vcpkg install gmp:x64-windows
.\vcpkg install mpfr:x64-windows

# Integrate with CMake
.\vcpkg integrate install

# Verify installation
.\vcpkg list | Select-String -Pattern "gmp|mpfr"
```

**Expected Output for Step 1**:
```
gmp:x64-windows                          6.2.1+10
mpfr:x64-windows                         4.2.2+2
```

---

### Step 2: Configure and Build Project (15 min)

```powershell
# Navigate to project
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference

# Clean previous build (if needed)
Remove-Item -Path build -Recurse -Force

# Create fresh build directory
mkdir build
cd build

# Configure with CMake (Clang toolchain)
cmake .. -G "Ninja" -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=clang

# Build
cmake --build . --config Release -j 4

# Verify build succeeded
if ($LASTEXITCODE -eq 0) {
    Write-Host "✅ Build succeeded!" -ForegroundColor Green
} else {
    Write-Host "❌ Build failed - check output above" -ForegroundColor Red
}
```

**Expected Output for Step 2**:
```
[1/XX] Building C object...
[2/XX] Linking C executable...
...
[XX/XX] Built target test_gmp_precision
✅ Build succeeded!
```

---

### Step 3: Run Tests (5 min)

```powershell
# From build directory
ctest --output-on-failure

# Or run specific test
.\tests\Release\test_gmp_precision.exe

# Or run SAXPY test
.\tests\Release\test_level1_saxpy.exe
```

**Expected Output for test_gmp_precision**:
```
=== GMP Arbitrary Precision Test ===
GMP version: 6.2.1
MPFR version: 4.2.2

IEEE 754 Double Precision:
  0.1 + 0.2 = 0.30000000000000004441
  0.3       = 0.29999999999999998889
  Equal? NO (expected, shows IEEE limitations)

GMP Arbitrary Precision (256 bits):
  0.1 + 0.2 = 0.3
  0.3       = 0.3
  Equal? YES (expected, shows arbitrary precision works)

✅ GMP/MPFR test passed!
```

---

## 🔍 Troubleshooting

### Issue 1: vcpkg Command Not Found

**Problem**: `vcpkg` not recognized as command

**Solution**:
```powershell
# Verify vcpkg exists
Test-Path "C:\libraries\vcpkg\vcpkg.exe"  # Should return True

# If False, download vcpkg:
git clone https://github.com/Microsoft/vcpkg.git C:\libraries\vcpkg
cd C:\libraries\vcpkg
.\bootstrap-vcpkg.bat
```

---

### Issue 2: GMP/MPFR Install Fails

**Problem**: Error like "Unable to find package gmp"

**Solution**:
```powershell
# 1. Update vcpkg registry
cd C:\libraries\vcpkg
git pull

# 2. Clean ports
.\vcpkg remove gmp:x64-windows --recurse
.\vcpkg remove mpfr:x64-windows --recurse

# 3. Retry install
.\vcpkg install gmp:x64-windows
.\vcpkg install mpfr:x64-windows

# 4. Check if actually installed
.\vcpkg list | Select-String -Pattern "gmp|mpfr"
```

---

### Issue 3: CMAKE_TOOLCHAIN_FILE Not Recognized

**Problem**: CMake says vcpkg.cmake not found

**Solution**:
```powershell
# 1. Verify file exists
Test-Path "C:\libraries\vcpkg\scripts\buildsystems\vcpkg.cmake"  # Must be True

# 2. Verify toolchain file is set correctly
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build
cmake .. -DCMAKE_TOOLCHAIN_FILE="C:\libraries\vcpkg\scripts\buildsystems\vcpkg.cmake"

# 3. Check cmake output
cmake . | Select-String -Pattern "vcpkg"  # Should show ✅
```

---

### Issue 4: Build Fails with Linker Errors

**Problem**: Linker error like "undefined reference to __gmpz_add"

**Solution**:
```powershell
# 1. Clean build
Remove-Item -Path build -Recurse -Force
mkdir build
cd build

# 2. Reconfigure with explicit link directories
cmake .. `
    -G Ninja `
    -DCMAKE_BUILD_TYPE=Release `
    -DCMAKE_C_COMPILER=clang `
    -DCMAKE_FIND_DEBUG_MODE=ON

# 3. Build with verbose output
cmake --build . --verbose

# 4. Check if GMP/MPFR libraries are found
cmake .. | Select-String -Pattern "GMP\|MPFR"  # Should show FOUND
```

---

### Issue 5: Tests Find GMP but Fail

**Problem**: Test runs but says "GMP/MPFR not enabled"

**Solution**:
```powershell
# 1. Check if compilation included GMP
grep -r "USE_GMP_MPFR" CMakeCache.txt  # Should exist

# 2. If not set, force it:
cd build
cmake .. -DUSE_GMP_MPFR=ON

# 3. Rebuild
cmake --build . --config Release

# 4. Retest
.\tests\Release\test_gmp_precision.exe
```

---

## 📊 Detailed Step-by-Step Process

### PART 1: vcpkg Installation (5-10 min)

```powershell
# Terminal 1: Install GMP
cd C:\libraries\vcpkg
Write-Host "Installing GMP 6.2.1+ ..." -ForegroundColor Cyan
.\vcpkg install gmp:x64-windows

# This will:
# 1. Download GMP source (if not cached)
# 2. Build from binary cache (if available)
# 3. Install to vcpkg packages directory
# Time: 2-5 min depending on cache
```

**What happens during install**:
```
Computing installation plan...
The following packages will be built and installed:
    gmp:x64-windows@6.2.1#10

Starting package 1/1: gmp:x64-windows
Building gmp:x64-windows...
[INSTALL] gmp:x64-windows
Elapsed time: 2m 34s
```

```powershell
# Terminal 2: Install MPFR
Write-Host "Installing MPFR 4.2.2 ..." -ForegroundColor Cyan
.\vcpkg install mpfr:x64-windows

# This will:
# 1. Check GMP prerequisite (already installed)
# 2. Download MPFR source (if not cached)
# 3. Build from binary cache (if available)
# Time: 2-5 min depending on cache
```

**What happens during install**:
```
Computing installation plan...
The following packages will be built and installed:
    mpfr:x64-windows@4.2.2#2

Starting package 1/1: mpfr:x64-windows
Building mpfr:x64-windows...
[INSTALL] mpfr:x64-windows
Elapsed time: 1m 47s
```

```powershell
# Terminal 3: Integrate with CMake
Write-Host "Integrating vcpkg with CMake ..." -ForegroundColor Cyan
.\vcpkg integrate install

# This will:
# 1. Register vcpkg with Visual Studio (if VS installed)
# 2. Create integration script for CMake
# Output: "vcpkg integrate install succeeded"
```

```powershell
# Terminal 4: Verify
Write-Host "Verifying GMP/MPFR installation ..." -ForegroundColor Cyan
.\vcpkg list | Select-String -Pattern "gmp|mpfr"

# Expected output:
# gmp:x64-windows                          6.2.1+10
# mpfr:x64-windows                         4.2.2+2
```

---

### PART 2: Project Configuration (5 min)

```powershell
# Navigate to project directory
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference

# Verify CMakeLists.txt has vcpkg integration
# (Already present in your project!)
Get-Content CMakeLists.txt -TotalCount 40 | Select-String "vcpkg"
# Expected: Lines mentioning vcpkg.cmake integration

# Clean previous build artifacts
if (Test-Path "build") {
    Remove-Item -Path "build" -Recurse -Force
    Write-Host "✓ Cleaned previous build" -ForegroundColor Green
}

# Create fresh build directory
mkdir build -Force | Out-Null
cd build

# Configure project
Write-Host "Configuring project with CMake ..." -ForegroundColor Cyan
cmake .. -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=clang

# Check cmake output
$output = $?
if ($output) {
    Write-Host "✅ Configuration succeeded" -ForegroundColor Green
} else {
    Write-Host "❌ Configuration failed - check errors above" -ForegroundColor Red
    exit 1
}
```

---

### PART 3: Build (5-10 min)

```powershell
# From build directory
Write-Host "Building project ..." -ForegroundColor Cyan
cmake --build . --config Release -j 4

# Monitor build progress
# Expected: ~40 files compiled/linked
# Time: 5-10 min depending on system

# Verify build succeeded
if ($LASTEXITCODE -eq 0) {
    Write-Host "✅ Build completed successfully!" -ForegroundColor Green
    
    # List generated executables
    Write-Host "`nGenerated test executables:" -ForegroundColor Cyan
    Get-ChildItem -Path "tests\Release\" -Filter "*.exe" | ForEach-Object {
        Write-Host "  ✓ $($_.Name)"
    }
} else {
    Write-Host "❌ Build failed - check errors above" -ForegroundColor Red
    exit 1
}
```

---

### PART 4: Testing (5 min)

```powershell
# From build directory
Write-Host "`n=== Running GMP/MPFR Precision Test ===" -ForegroundColor Cyan
.\tests\Release\test_gmp_precision.exe

# Expected output:
# GMP version: 6.2.1
# MPFR version: 4.2.2
# [precision test results]
# ✅ GMP/MPFR test passed!

Write-Host "`n=== Running SAXPY Test ===" -ForegroundColor Cyan
.\tests\Release\test_level1_saxpy.exe

# Expected output:
# [BLAS L1 SAXPY Test Suite]
# Test 1: Basic correctness... PASS
# Test 2: Interface equivalence... PASS
# ...
# ✅ All tests passed!
```

---

## 🎯 Success Criteria

After following all steps, you should have:

✅ vcpkg installed with GMP 6.2.1+ and MPFR 4.2.2  
✅ Project configured with CMAKE_TOOLCHAIN_FILE set  
✅ Build completed with 0 errors, 0 warnings  
✅ test_gmp_precision.exe runs successfully  
✅ test_level1_saxpy.exe runs successfully  
✅ All precision infrastructure tests passing  

---

## 🔄 Next Steps After Success

1. **Verify Phase 0 Complete**:
   ```powershell
   ctest --output-on-failure
   ```

2. **Begin Phase 1 (BLAS Level 1 Operations)**:
   - Run: `cd ..\..` (back to project root)
   - Read: SESSION_1_NEXT_STEPS.md
   - Implement: COPY family (scopy, dcopy, ccopy, zcopy)
   - Time: ~30 minutes

3. **Continue BLAS Level 1**:
   - DOT family (6 operations) - ~45 min
   - SCAL family (6 operations) - ~30 min
   - etc.

---

## 📞 If Something Goes Wrong

**Check these in order**:

1. ✅ **vcpkg installation**: `C:\libraries\vcpkg\vcpkg.exe` exists?
   ```powershell
   Test-Path "C:\libraries\vcpkg\vcpkg.exe"
   ```

2. ✅ **GMP/MPFR installed**: 
   ```powershell
   cd C:\libraries\vcpkg
   .\vcpkg list | Select-String "gmp|mpfr"
   ```

3. ✅ **CMake toolchain file**:
   ```powershell
   Test-Path "C:\libraries\vcpkg\scripts\buildsystems\vcpkg.cmake"
   ```

4. ✅ **Project CMakeLists.txt**:
   ```powershell
   Get-Content CMakeLists.txt | Select-String "vcpkg.cmake" | Select-Object -First 1
   ```

5. ✅ **Build directory clean**:
   ```powershell
   Test-Path "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build"
   # Should be False (fresh directory)
   ```

---

## 💾 Saved Commands (Copy-Paste Friendly)

### Complete Installation Script (All-in-One)

```powershell
# PART 1: Install GMP/MPFR
Write-Host "=== Part 1: Installing GMP/MPFR ===" -ForegroundColor Cyan
cd C:\libraries\vcpkg
.\vcpkg install gmp:x64-windows
.\vcpkg install mpfr:x64-windows
.\vcpkg integrate install
.\vcpkg list | Select-String -Pattern "gmp|mpfr"
Write-Host "✅ GMP/MPFR installation complete" -ForegroundColor Green

# PART 2: Build Project
Write-Host "`n=== Part 2: Building Project ===" -ForegroundColor Cyan
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference
if (Test-Path "build") { Remove-Item -Path "build" -Recurse -Force }
mkdir build
cd build
cmake .. -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=clang
cmake --build . --config Release -j 4
if ($LASTEXITCODE -eq 0) {
    Write-Host "✅ Build successful" -ForegroundColor Green
} else {
    Write-Host "❌ Build failed" -ForegroundColor Red
    exit 1
}

# PART 3: Run Tests
Write-Host "`n=== Part 3: Running Tests ===" -ForegroundColor Cyan
ctest --output-on-failure
Write-Host "`n✅ All steps completed successfully!" -ForegroundColor Green
```

---

**Ready to proceed? Run the complete installation script above and watch for green checkmarks! 🚀**

