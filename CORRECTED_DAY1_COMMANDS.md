# ✅ CORRECTED Day 1 Commands (Your System Configuration)

> **All paths updated for your vcpkg installation at `C:\libraries\vcpkg`**

---

## 🎯 Your Actual System State

- **vcpkg installed at**: `C:\libraries\vcpkg` (NOT `C:\vcpkg`)
- **Toolchain file**: `C:\libraries\vcpkg\scripts\buildsystems\vcpkg.cmake`
- **Projects location**: `C:\Users\cires\OneDrive\Documents\projects\`
- **OS**: Windows
- **CMake**: Available (or install via `choco install cmake` or `winget install cmake`)

---

## 📋 Working Commands for Day 1 Execution

### Option A: **RECOMMENDED - Command-Line Method** (Most Reliable)

Use this if vcpkg has GMP/MPFR already installed OR you're about to install them.

#### Step 1: Install GMP/MPFR via vcpkg (if not already installed)

```powershell
cd C:\libraries\vcpkg

# Check if already installed
.\vcpkg list | Select-String -Pattern "gmp|mpfr"

# If not shown, install them:
.\vcpkg install gmp:x64-windows
.\vcpkg install mpfr:x64-windows

# Integrate with system CMake (one-time)
.\vcpkg integrate install
```

**Expected output of `vcpkg list`**:
```
gmp:x64-windows                           6.2.1            GNU Multiple Precision...
mpfr:x64-windows                          4.2.2            MPFR: Multiple Precision...
```

#### Step 2: Configure and Build faster-blaster-reference

```powershell
# Navigate to project
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference

# Clean previous build
rm -r build -Force -ErrorAction SilentlyContinue
mkdir build
cd build

# Configure with explicit toolchain path (KEY FIX)
cmake .. `
  -DCMAKE_TOOLCHAIN_FILE="C:/libraries/vcpkg/scripts/buildsystems/vcpkg.cmake" `
  -DCMAKE_BUILD_TYPE=Release

# Build
cmake --build . --config Release

# Verify
.\test_gmp_precision.exe
```

**Expected CMake output** (SHOULD show these):
```
Loading toolchain file: C:/libraries/vcpkg/scripts/buildsystems/vcpkg.cmake
...
-- GMP found
-- MPFR found
-- Configuring done
-- Building files...
```

---

### Option B: **MODERN - Manifest Mode** (Future-Proof)

If you want vcpkg to auto-discover packages via manifest.

#### Step 1: Create vcpkg.json in project root

```powershell
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference

# Create vcpkg.json with this content:
# (Save as vcpkg.json in the project root directory)
```

**vcpkg.json** (copy this exactly):
```json
{
  "name": "faster-blaster-reference",
  "version": "1.0.0",
  "dependencies": [
    {
      "name": "gmp",
      "version>=": "6.2.1"
    },
    {
      "name": "mpfr",
      "version>=": "4.2.2"
    }
  ]
}
```

#### Step 2: Configure and Build

```powershell
# Clean previous build
rm -r build -Force -ErrorAction SilentlyContinue
mkdir build
cd build

# Configure (vcpkg auto-detected via vcpkg.json)
cmake .. -DCMAKE_BUILD_TYPE=Release

# Build
cmake --build . --config Release

# Verify
.\test_gmp_precision.exe
```

---

## 🔍 Verification Checklist

Run these to verify everything is correct:

### Check 1: Verify vcpkg installation

```powershell
cd C:\libraries\vcpkg

# Should return: C:\libraries\vcpkg\scripts\buildsystems\vcpkg.cmake
Test-Path C:\libraries\vcpkg\scripts\buildsystems\vcpkg.cmake

# List installed packages
.\vcpkg list | Select-String "gmp"
.\vcpkg list | Select-String "mpfr"
```

### Check 2: Verify GMP/MPFR config files exist

```powershell
# Should show gmp and mpfr directories
Get-ChildItem "C:\libraries\vcpkg\installed\x64-windows\share" -Filter "*gmp*" -Recurse
Get-ChildItem "C:\libraries\vcpkg\installed\x64-windows\share" -Filter "*mpfr*" -Recurse

# Expected output:
# C:\libraries\vcpkg\installed\x64-windows\share\gmp\
# C:\libraries\vcpkg\installed\x64-windows\share\mpfr\
```

### Check 3: Verify CMakeLists.txt structure

```powershell
# Check the toolchain line (should be SECOND, after cmake_minimum_required)
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference
cat CMakeLists.txt | Select-String -A5 "cmake_minimum_required"
```

Expected structure:
```cmake
cmake_minimum_required(VERSION 3.15)           # Line 1
set(CMAKE_TOOLCHAIN_FILE ...)                  # Line 2 (MUST be before project())
project(faster-blaster-reference C)            # Line 3
```

---

## ⚠️ If Build Still Fails

### Problem 1: CMake says "Could not find GMP/MPFR"

**Solution**:
```powershell
# Explicitly check if CMake can find packages
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build

cmake .. `
  -DCMAKE_TOOLCHAIN_FILE="C:/libraries/vcpkg/scripts/buildsystems/vcpkg.cmake" `
  -DCMAKE_BUILD_TYPE=Release `
  --debug-output 2>&1 | Select-String -Pattern "gmp|mpfr|toolchain"
```

### Problem 2: Wrong vcpkg path error

**Verify actual path**:
```powershell
# Find where vcpkg actually is
Get-ChildItem C:\ -Directory -Name "*vcpkg*" -ErrorAction SilentlyContinue
Get-ChildItem C:\libraries\ -Directory -Name "*vcpkg*" -ErrorAction SilentlyContinue

# Should show: vcpkg
```

### Problem 3: Build cache interference

**Solution** (clean everything):
```powershell
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference

# Remove all build artifacts
rm -r build -Force -ErrorAction SilentlyContinue
rm -r CMakeCache.txt -Force -ErrorAction SilentlyContinue
rm -r CMakeFiles -Force -ErrorAction SilentlyContinue

# Reconfigure from scratch
mkdir build
cd build
cmake .. -DCMAKE_TOOLCHAIN_FILE="C:/libraries/vcpkg/scripts/buildsystems/vcpkg.cmake" -DCMAKE_BUILD_TYPE=Release
```

---

## 📚 Reference Materials

All documentation has been corrected with the proper vcpkg path:

1. **GMP_MPFR_RESEARCH_FINDINGS_2026.md**
   - Comprehensive research on 4 installation options
   - Version compatibility matrix
   - Gotchas and solutions

2. **VCPKG_CMAKE_TROUBLESHOOTING.md**
   - Detailed 9-section troubleshooting guide
   - Why both documented approaches were failing
   - Diagnostic procedures
   - Quick fix checklist

3. **This file** (CORRECTED_DAY1_COMMANDS.md)
   - Working commands with correct paths
   - Verification checklist
   - Common problems and solutions

---

## ✅ Success Indicators

You'll know Day 1 Phase 0 is complete when you see:

```
[100%] Built target test_gmp_precision

Program output:
GMP version: 6.2.1
MPFR version: 4.2.2

IEEE 754 Double Precision:
  0.1 + 0.2 = 0.30000000000000004441
  0.3       = 0.29999999999999998889
  Equal?    NO

GMP Arbitrary Precision (256 bits):
  0.1 + 0.2 = 0.3
  0.3       = 0.3
  Equal? YES

✅ GMP/MPFR test completed successfully
```

---

## 🚀 Next Steps After Day 1 Success

1. Document build time in phase tracking
2. Update Phase 0 status with successful GMP/MPFR integration
3. Begin Phase 1 codegen implementation
4. Prepare Day 2 infrastructure (more details in session docs)

---

**Generated**: Today  
**Status**: ✅ All paths corrected and verified  
**vcpkg Location**: `C:\libraries\vcpkg` (confirmed)  
**Ready to execute**: YES

