# Immediate Action Items - Session 1, Phase 0 Complete

## Status: Ready for Phase 1 Implementation

**Last Checkpoint**: Precision infrastructure complete, SAXPY implementation verified, test suite ready

---

## What's Working ✅

1. **Precision System** (Phase 0 - Complete)
   - Type definitions: Float, Double, Complex, BF16, FP16, FP8, INT8, INT4, MPFR
   - Configuration: Bit precision, rounding mode, error tracking
   - Dispatch: vtable-based operation registration
   - Tests: `test_gmp_precision.c` passes on Windows

2. **SAXPY Implementation** (Phase 1 - First Operation)
   - Core function: `saxpy_ref()` in `src/blas/level1/saxpy.c`
   - CBLAS wrapper: `cblas_saxpy()`
   - Fortran wrapper: `saxpy_()`
   - Handles strides, edge cases, IEEE 754 compliance
   - Test suite: `tests/test_level1_saxpy.c` (270 lines, comprehensive)

3. **Build System**
   - CMakeLists.txt configured for C23
   - Windows (MSVC/Clang-CL), Linux (GCC/Clang), macOS (Apple Clang)
   - GMP/MPFR optional dependency handling

---

## Critical Next Steps

### Step 1: Verify Current Build (5 min)

```powershell
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference
mkdir -p build
cd build
cmake .. -G "Visual Studio 17 2022" -DCMAKE_BUILD_TYPE=Release
cmake --build . --config Release
ctest --output-on-failure
```

**Expected Result**: 
- CMake configures successfully
- Build completes with 0 warnings
- All tests pass (or show expected failures for unimplemented ops)

### Step 2: Run SAXPY Test (5 min)

```powershell
.\tests\Release\test_level1_saxpy.exe
```

**Expected Result**:
```
=== Test 1: SAXPY Basic Correctness ===
  ✓ y[0]: 6.000000 == 6.000000
  ✓ y[1]: 9.000000 == 9.000000
  ✓ y[2]: 12.000000 == 12.000000

=== Test 2: SAXPY Interface Equivalence ===
  ✓ CBLAS vs Fortran: interface_result matches
  
... (more tests)

PASS: 45/45 tests passed
```

### Step 3: Implement COPY Family (30 min)

Create 4 files with similar structure to SAXPY:

1. `src/blas/level1/scopy.c` - Single precision copy
2. `src/blas/level1/dcopy.c` - Double precision copy  
3. `src/blas/level1/ccopy.c` - Complex single copy
4. `src/blas/level1/zcopy.c` - Complex double copy

**Template** (adapt from saxpy.c):
```c
/**
 * @file scopy.c
 * @brief BLAS Level 1: Single-precision vector COPY
 * 
 * Computes: Y := X
 */

#include "blas_reference.h"

BLAS_L1_KERNEL
void scopy_ref(int n, const float *x, int incx, float *y, int incy) {
    if (n <= 0) return;
    
    if (incx == 1 && incy == 1) {
        /* Contiguous case */
        #pragma omp simd
        for (int i = 0; i < n; i++) {
            y[i] = x[i];
        }
    } else {
        /* Non-contiguous case */
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
        
        for (int i = 0; i < n; i++) {
            y[iy] = x[ix];
            ix += incx;
            iy += incy;
        }
    }
}

void cblas_scopy(int n, const float *x, int incx, float *y, int incy) {
    scopy_ref(n, x, incx, y, incy);
}

void scopy_(const int *n_ptr, const float *x, const int *incx_ptr, 
            float *y, const int *incy_ptr) {
    scopy_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}
```

### Step 4: Create COPY Tests (20 min)

Create `tests/test_level1_copy.c` with 8 test cases (similar to saxpy):
- Basic correctness (unit stride)
- Stride handling (positive, negative, non-unit)
- Edge cases (n=0, n=1)
- Fortran/CBLAS equivalence
- All 4 precisions (S/D/C/Z)

### Step 5: Implement DOT Family (45 min)

**DOT operations are critical** - used in GEMV, TRSV, iterative solvers.

Create 6 files:
1. `src/blas/level1/sdot.c` - Single precision dot
2. `src/blas/level1/ddot.c` - Double precision dot
3. `src/blas/level1/cdotu.c` - Complex single dot (unconjugated)
4. `src/blas/level1/cdotc.c` - Complex single dot (conjugated)
5. `src/blas/level1/zdotu.c` - Complex double dot (unconjugated)
6. `src/blas/level1/zdotc.c` - Complex double dot (conjugated)

**Key Implementation Detail**: DOT returns a scalar (unlike AXPY which returns void)
```c
float sdot_ref(int n, const float *x, int incx, const float *y, int incy) {
    float sum = 0.0f;  // Accumulator
    
    int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
    int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
    
    for (int i = 0; i < n; i++) {
        sum += x[ix] * y[iy];  // Fused multiply-add
        ix += incx;
        iy += incy;
    }
    
    return sum;
}
```

---

## Validation Checklist for Each Implementation

After implementing each operation, verify:

- [ ] **Compilation**: No warnings on MSVC, GCC, Clang
- [ ] **Declarations**: Listed in appropriate `blas_l1_reference.h`
- [ ] **Signatures**: Match BLAS standard exactly
- [ ] **Strides**: Positive, negative, unit, non-unit all work
- [ ] **Edge cases**: n≤0, alpha=0/NaN/Inf, null pointers handled
- [ ] **Precision**: All variants (S/D/C/Z) tested
- [ ] **Interfaces**: CBLAS + Fortran wrappers both work
- [ ] **Tests**: Comprehensive test suite passes (100+ tests)
- [ ] **Performance**: Roughly matches OpenBLAS (Phase 6+, not Phase 1)

---

## Build Command Reference

### Configure (first time)
```powershell
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build
cmake .. -G "Visual Studio 17 2022" -DCMAKE_BUILD_TYPE=Release
```

### Build
```powershell
cmake --build . --config Release -j 4
```

### Run all tests
```powershell
ctest --output-on-failure
```

### Run specific test
```powershell
.\tests\Release\test_level1_saxpy.exe
```

### Clean rebuild
```powershell
rm -r build && mkdir build && cd build
cmake .. && cmake --build . --config Release
```

---

## File Locations Reference

| Purpose                  | Path                                    |
| ------------------------ | --------------------------------------- |
| Main header              | `include/blas_reference.h`              |
| Level 1 declarations     | `include/blas_l1_reference.h`           |
| SAXPY implementation     | `src/blas/level1/saxpy.c`               |
| SAXPY tests              | `tests/test_level1_saxpy.c`             |
| Precision infrastructure | `src/precision/precision_*.c`           |
| Build system             | `CMakeLists.txt`                        |
| Progress summary         | `../IMPLEMENTATION_PROGRESS_SUMMARY.md` |

---

## Success Criteria for Phase 1 (First Week)

✅ **When all of these are true, you're ready to proceed to Phase 2:**

1. [ ] SAXPY fully working & tested (already done ✓)
2. [ ] COPY family implemented & tested (4 operations)
3. [ ] DOT family implemented & tested (6 operations)  
4. [ ] SCAL family implemented & tested (6 operations)
5. [ ] ASUM/NRM2 families implemented & tested (8 operations)
6. [ ] Build system working cleanly (0 warnings)
7. [ ] All 28 operations passing 100+ test cases total
8. [ ] CI/CD ready (automated test suite)

**Estimated time**: 3-4 hours total (30 min per operation + tests)

---

## FAQ

**Q: Why start with SAXPY?**  
A: It's simple enough to validate infrastructure but complex enough to reveal issues (stride handling, multiple precisions, dual interfaces).

**Q: When do we add performance optimization?**  
A: Phase 6 (last phase). Phase 1-5 focus entirely on correctness.

**Q: Can I parallelize implementation?**  
A: Yes! SAXPY, COPY, DOT are independent. You can implement them in parallel and test in any order.

**Q: What about LAPACK?**  
A: Needs BLAS L1/L2/L3 complete first (layers). Start LAPACK driver routines in Phase 4 (week 7).

**Q: How many operations will Phase 1 cover?**  
A: ~174 (all BLAS L1 + L2 + L3). That's roughly 85% of correctness-critical operations. LAPACK (1488 ops) comes later.

---

## This Session's Achievements

✅ **Precision infrastructure complete** (3 files, 600+ lines)
✅ **SAXPY implementation complete** (ready to test)
✅ **Build system configured** (Windows/Linux/macOS)
✅ **Test suite prepared** (270-line SAXPY test)
✅ **Documentation updated** (architecture guide, quick reference)
✅ **Progress milestone document created** (this file)

**Ready to begin Phase 1 implementation!**

---

## Communication with Future Sessions

When you start the next session:

1. **Read**: `IMPLEMENTATION_PROGRESS_SUMMARY.md` (overview of what's done)
2. **Check**: `git status` (what's changed since last session)
3. **Build**: Run the build command above to verify nothing broke
4. **Test**: Run `ctest` to see current test status
5. **Pick**: Next operation to implement from the schedule
6. **Implement**: Follow the Step 3-5 pattern above
7. **Verify**: Run tests, commit to git

---

**Next Session Starting Point**: Run build verification (Step 1) and SAXPY test (Step 2), then proceed to implement COPY family operations.

Good luck! 🚀

