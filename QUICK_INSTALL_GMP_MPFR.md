# Quick Start: GMP/MPFR Installation via vcpkg

**Status**: vcpkg toolchain ✅ FOUND  
**Next**: Install GMP & MPFR libraries  
**Time**: 15-25 minutes

---

## 🚀 One-Command Installation

Run this in PowerShell (from any directory):

```powershell
# Step 1: Install GMP and MPFR (15-20 min for first install)
C:\libraries\vcpkg\vcpkg.exe install gmp:x64-windows mpfr:x64-windows

# Step 2: Integrate with CMake (immediate)
C:\libraries\vcpkg\vcpkg.exe integrate install

# Step 3: Verify installation
C:\libraries\vcpkg\vcpkg.exe list | Select-String "gmp|mpfr"
```

---

## ✅ Expected Results After Installation

### Verification Output:
```
gmp:x64-windows                         6.2.1
mpfr:x64-windows                        4.2.2
```

### File Locations:
```
C:\libraries\vcpkg\installed\x64-windows\include\
  ├─ gmp.h
  ├─ gmpxx.h
  ├─ mpfr.h
  └─ ...

C:\libraries\vcpkg\installed\x64-windows\lib\
  ├─ gmp.lib
  ├─ mpfr.lib
  └─ ...
```

---

## 🏗️ After Installation: Build the Project

```powershell
# Navigate to project
cd "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"

# Clean old build (if any)
if (Test-Path "build") { 
    Remove-Item -Recurse -Force build 
}

# Create build directory
mkdir build
cd build

# Configure with CMake (will auto-detect vcpkg + GMP/MPFR)
cmake .. -G Ninja -DCMAKE_BUILD_TYPE=Release

# Build
cmake --build . --config Release

# Run test
if (Test-Path "test_gmp_precision.exe") {
    "✅ BUILD SUCCESS"
    .\test_gmp_precision.exe
} else {
    "❌ BUILD FAILED"
}
```

---

## 📊 Installation Progress Tracking

```
Phase 0 Precision Infrastructure
├─ ✅ [COMPLETE] Design & Implementation
├─ ✅ [COMPLETE] Compilation Verification (6 object files)
├─ ✅ [COMPLETE] Documentation (3 files)
├─ ⏳ [TODO] Install GMP/MPFR via vcpkg (15-20 min)
├─ ⏳ [TODO] CMake configure & build (5-10 min)
├─ ⏳ [TODO] Runtime tests (2 min)
└─ 🎯 [GOAL] Full integration complete
```

---

## 🆘 If Installation Fails

### Symptom: "vcpkg: command not found"
**Solution**: Use full path:
```powershell
C:\libraries\vcpkg\vcpkg.exe install gmp:x64-windows mpfr:x64-windows
```

### Symptom: "Permission denied"
**Solution**: Run PowerShell as Administrator

### Symptom: "Already installed" message
**Good news!** Skip to build step (CMake configure)

### Symptom: "Network error" during download
**Solution**: Retry command (vcpkg will resume download)

---

## ✨ One-Click Full Workflow

Save this as `install_gmp_mpfr.ps1` and run it:

```powershell
param(
    [switch]$Force
)

$ErrorActionPreference = "Stop"

Write-Host "=== GMP/MPFR Installation via vcpkg ===" -ForegroundColor Cyan

# Step 1: Install libraries
Write-Host "Step 1: Installing GMP and MPFR..." -ForegroundColor Yellow
& C:\libraries\vcpkg\vcpkg.exe install gmp:x64-windows mpfr:x64-windows

# Step 2: Integrate
Write-Host "Step 2: Integrating vcpkg with CMake..." -ForegroundColor Yellow
& C:\libraries\vcpkg\vcpkg.exe integrate install

# Step 3: Verify
Write-Host "Step 3: Verifying installation..." -ForegroundColor Yellow
$gmp = & C:\libraries\vcpkg\vcpkg.exe list | Select-String "gmp:x64"
$mpfr = & C:\libraries\vcpkg\vcpkg.exe list | Select-String "mpfr:x64"

if ($gmp -and $mpfr) {
    Write-Host "✅ GMP installed: $gmp" -ForegroundColor Green
    Write-Host "✅ MPFR installed: $mpfr" -ForegroundColor Green
    Write-Host "`n🎯 Ready for CMake build!" -ForegroundColor Green
} else {
    Write-Host "❌ Installation verification failed" -ForegroundColor Red
    exit 1
}

# Step 4: Build (optional)
if ($Force) {
    Write-Host "`nStep 4: Building project..." -ForegroundColor Yellow
    cd "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
    if (Test-Path "build") { Remove-Item -Recurse -Force build }
    mkdir build | Out-Null
    cd build
    cmake .. -G Ninja -DCMAKE_BUILD_TYPE=Release
    cmake --build . --config Release
    if (Test-Path "test_gmp_precision.exe") {
        Write-Host "✅ Build successful!" -ForegroundColor Green
        .\test_gmp_precision.exe
    } else {
        Write-Host "❌ Build failed" -ForegroundColor Red
    }
}
```

**Usage**:
```powershell
# Just install libraries
.\install_gmp_mpfr.ps1

# Install and build
.\install_gmp_mpfr.ps1 -Force
```

---

## 📋 Checklist Before Installing

- [ ] PowerShell open (Administrator recommended)
- [ ] vcpkg installed at `C:\libraries\vcpkg` (verified ✅)
- [ ] Internet connection available
- [ ] ~500 MB disk space available
- [ ] 15-25 minutes available for installation

---

## ⏱️ Estimated Timeline

| Phase     | Action                 | Time           | Status                        |
| --------- | ---------------------- | -------------- | ----------------------------- |
| Install   | vcpkg install GMP/MPFR | 15-20 min      | ⏳ TODO                        |
| Config    | CMake configure        | 3-5 min        | ⏳ BLOCKED (waiting for libs)  |
| Build     | cmake --build          | 5-10 min       | ⏳ BLOCKED (waiting for build) |
| Test      | Run test executable    | 1-2 min        | ⏳ BLOCKED (waiting for exe)   |
| **Total** |                        | **~25-40 min** |                               |

---

## 🎯 Success Indicator

After following this guide, you'll see:

```
=== GMP/MPFR Precision Test ===
GMP version: 6.2.1
MPFR version: 4.2.2

✅ All functions working
✅ IEEE 754 precision verified
✅ Arbitrary precision working
✅ Ready for BLAS integration
```

---

## 📞 Need Help?

Detailed guide: See `PHASE_0_NEXT_STEPS.md` in this repository  
Research findings: See `GMP_MPFR_RESEARCH_FINDINGS_2026.md` in this repository  
Architecture: See `PRECISION_ARCHITECTURE_OVERVIEW.md` in this repository

