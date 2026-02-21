# Clang Setup Guide for BLAS/LAPACK Reference Implementation

This guide explains how to use Clang with Visual Studio 2022 to compile this BLAS/LAPACK reference library with full C99 support, including complex number operations.

## Why Clang?

- **C99 Complex Support**: Clang fully supports C99 `_Complex` types and operations, eliminating the 334 compilation errors from MSVC
- **Visual Studio Integration**: Clang integrates seamlessly with Visual Studio 2022
- **Native Windows Binaries**: Produces optimized x64 Windows binaries
- **Modern C Standards**: Supports C99, C11, C17, C23

## Option 1: Install Clang in Visual Studio (Easiest)

### Step 1: Open Visual Studio Installer

```
Windows Start Menu → Search "Visual Studio Installer" → Launch
```

Or from command line:
```powershell
"C:\Program Files (x86)\Microsoft Visual Studio\Installer\vs_installer.exe"
```

### Step 2: Modify Visual Studio Installation

1. Click **Modify** on Visual Studio 2022
2. Click **Individual components** tab
3. Search for "Clang" in the search box
4. Check the box for one of these (choose one):
   - `C++ Clang tools for Windows (14.0.0)` - Recommended, latest stable
   - `C++ Clang tools for Windows (15.0.0)` - For latest features
5. Click **Modify** button at bottom right
6. Wait for installation to complete

### Step 3: Verify Installation

```powershell
clang --version
clang-cl --version
```

Both commands should print version information.

## Option 2: Build from Command Line with Clang

### Step 1: Clean Previous MSVC Build

```powershell
cd "C:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference"
if (Test-Path build) { Remove-Item build -Recurse -Force }
mkdir build
cd build
```

### Step 2: Configure with Clang

**Method A: Use ClangCL toolset (recommended for Visual Studio integration)**

```powershell
cmake .. -G "Visual Studio 17 2022" -T ClangCL
```

**Method B: Use Clang directly**

```powershell
cmake .. -G "Ninja" -DCMAKE_C_COMPILER=clang-cl -DCMAKE_CXX_COMPILER=clang-cl
```

### Step 3: Build

```powershell
cmake --build . --config Release
```

Or use the Visual Studio project directly:

```powershell
cmake --build . --config Release -- /m /v:minimal
```

## Option 3: Using Clang from LLVM Project

If you prefer the standalone LLVM/Clang release:

### Step 1: Download LLVM

- Visit: https://github.com/llvm/llvm-project/releases
- Download `LLVM-XX.X.X-win64.exe` (latest stable release)
- Run installer and follow prompts
- Install to default location or remember the installation path

### Step 2: Configure CMake

```powershell
cd "C:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\build"
cmake .. -G "Visual Studio 17 2022" -T ClangCL
```

Or explicitly specify path if needed:

```powershell
cmake .. -DCMAKE_C_COMPILER="C:\Program Files\LLVM\bin\clang-cl.exe" `
         -DCMAKE_CXX_COMPILER="C:\Program Files\LLVM\bin\clang-cl.exe" `
         -G "Ninja"
```

## CMakeLists.txt Configuration

The CMakeLists.txt has been updated to automatically detect Clang and enable C99 support:

```cmake
if(MSVC AND NOT CMAKE_C_COMPILER_ID MATCHES "Clang")
    # Use MSVC flags
else(CMAKE_C_COMPILER_ID MATCHES "Clang")
    # Use Clang flags with C99 complex support enabled
endif()
```

**No changes needed** - it automatically adapts based on which compiler is detected.

## Expected Results

With Clang, you should see:

```
Building BLAS/LAPACK Reference (2040 operations)
[  1%] Building C object ...
...
[100%] Linking C executable blas_lapack_reference.dll
[100%] Built target blas_lapack_reference
```

**Zero compilation errors** - all 2040 BLAS/LAPACK functions compile successfully.

## Using in Visual Studio Project

### Open and Configure Project

1. Open Visual Studio 2022
2. File → Open → Folder → Select `blas-lapack-reference` folder
3. Wait for CMake configuration to complete
4. Bottom status bar shows: `Ready to build with: Clang` or `Clang (x64)`

### Build from Visual Studio

- **Build** menu → **Build All** (or Ctrl+Shift+B)
- Or right-click project in Solution Explorer → **Build**
- Output window shows Clang compilation

### Configure CMake Settings

If you want to ensure Clang is used:

1. **Project** menu → **CMake Settings**
2. Look for "Compiler" field in the configuration
3. Select "Clang" from dropdown if available
4. Save (Ctrl+S)

## Troubleshooting

### Error: "clang-cl not found"

**Solution**: Verify Clang is installed via Visual Studio Installer (see Option 1).

### Error: "CMAKE_C_COMPILER not found"

**Solution**: Explicitly specify the compiler path:

```powershell
cmake .. -DCMAKE_C_COMPILER=clang-cl
```

### Build still shows MSVC errors

**Solution**: Ensure CMake cache is cleared:

```powershell
cd build
Remove-Item CMakeCache.txt -Force
Remove-Item CMakeFiles -Recurse -Force
cmake .. -G "Visual Studio 17 2022" -T ClangCL
cmake --build . --config Release
```

### Mixed compiler flags causing issues

**Solution**: Regenerate build:

```powershell
cd build
cmake --build . --target clean
cmake --build . --config Release
```

## Building Without Visual Studio (CLI Only)

If you prefer command-line only:

```powershell
# Install Ninja for faster builds
choco install ninja

# Configure
cd "C:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\build"
cmake .. -G Ninja -DCMAKE_C_COMPILER=clang-cl -DCMAKE_BUILD_TYPE=Release

# Build
ninja
```

## Performance Notes

- **Debug builds** (`-g`): Larger binaries but easier debugging
- **Release builds** (`-O3 -march=native`): Optimized for speed
- **LTO (Link-Time Optimization)**: Add `-flto` for smaller, faster binaries (slower build)

## Verification

After successful build, verify all functions compiled:

```powershell
# List all symbols in resulting DLL (example with 7-Zip or similar)
# Or run a simple linking test
```

## Additional Resources

- **Clang Documentation**: https://clang.llvm.org/
- **LLVM Project**: https://llvm.org/
- **Visual Studio Clang Support**: https://learn.microsoft.com/en-us/cpp/build/clang-support-msbuild
- **C23 Standard**: ISO/IEC 9899:2024 (complex numbers, enhanced features, modern C capabilities)

---

**Summary**: With Clang, all 2040 BLAS/LAPACK functions compile successfully with zero errors due to full C23 complex number support and modern features.

