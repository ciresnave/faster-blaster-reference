# GMP/MPFR Compilation Quick Reference

## Quick Test Execution

### Step 1: Navigate to build directory
```powershell
cd C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build
```

### Step 2: Verify DLLs are present
```powershell
Get-ChildItem gmp-10.dll, mpfr-6.dll
```

### Step 3: Run test
```powershell
.\test_gmp_precision.exe
```

## Recompilation (if test file modified)

### Full Compilation with GMP/MPFR Support
```powershell
cd "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build"
clang -std=c23 -O3 -Wall -Wextra -Wno-unused-parameter -Wno-declaration-after-statement `
  -I../include `
  -IC:\libraries\vcpkg\installed\x64-windows\include `
  ../tests/test_gmp_precision.c `
  libblas_lapack_reference.a `
  "C:\libraries\vcpkg\installed\x64-windows\lib\gmp.lib" `
  "C:\libraries\vcpkg\installed\x64-windows\lib\mpfr.lib" `
  -o test_gmp_precision.exe `
  -DUSE_GMP_MPFR
```

### IEEE 754 Only (no GMP/MPFR)
```powershell
clang -std=c23 -O3 -Wall -Wextra -Wno-unused-parameter -Wno-declaration-after-statement `
  -I../include `
  ../tests/test_gmp_precision.c `
  libblas_lapack_reference.a `
  -o test_gmp_precision.exe
```

## Important Files

| File                               | Purpose                                        |
| ---------------------------------- | ---------------------------------------------- |
| `tests/test_gmp_precision.c`       | Test source (695 lines)                        |
| `build/test_gmp_precision.exe`     | Compiled test executable                       |
| `build/libblas_lapack_reference.a` | Static library (all 217 BLAS/LAPACK units)     |
| `build/gmp-10.dll`                 | GMP runtime (must be in build/ for execution)  |
| `build/mpfr-6.dll`                 | MPFR runtime (must be in build/ for execution) |

## Troubleshooting

### DLL Not Found
**Error**: Exit code -1073741515 (0xC0000135)

**Fix**: Copy DLLs from vcpkg
```powershell
Copy-Item "C:\libraries\vcpkg\installed\x64-windows\bin\*.dll" build/ -Force
```

### Compilation Errors with Undefined Macros
**Error**: `use of undeclared identifier '__GMP_VERSION'`

**Fix**: Ensure macro usage is guarded:
```c
#ifdef __GMP_VERSION
    printf("%d.%d.%d\n", __GMP_VERSION, __GMP_VERSION_MINOR, __GMP_VERSION_PATCHLEVEL);
#else
    printf("Version unavailable\n");
#endif
```

### Linker Errors via CMake
**Error**: `LNK1181: cannot open input file 'libtest_gmp_precision.dll.a'`

**Fix**: Use direct clang compilation (bypasses CMake incompatibility):
```powershell
clang -std=c23 ... (see full compilation command above)
```

## Library Versions

- **GMP**: 6.3.0#3 (installed via vcpkg at `C:\libraries\vcpkg\installed\x64-windows`)
- **MPFR**: 4.2.2 (installed via vcpkg at `C:\libraries\vcpkg\installed\x64-windows`)

## Performance Notes

- **Compilation Time**: ~3 seconds (first build with full optimization)
- **Test Execution Time**: < 1 second
- **Executable Size**: 147 KB (stripped, optimized)
- **Static Library Size**: 254 KB

## Verification Checklist

- [ ] Executable exists: `build/test_gmp_precision.exe`
- [ ] DLLs present: `build/gmp-10.dll`, `build/mpfr-6.dll`
- [ ] Test runs without error (exit code 0)
- [ ] Output shows "✅ COMPLETE"
- [ ] Shows "0.1 + 0.2 = 0.3 (EXACT in arbitrary precision)"

---

*Last Updated: January 31, 2026*

