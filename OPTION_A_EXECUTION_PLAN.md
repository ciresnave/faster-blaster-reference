# 🎯 Option A: BLAS Level 1 Expansion to Complex Types

**Objective**: Expand from 27 → 54 operations by adding complex single (C) and complex double (Z) precision variants  
**Estimated Time**: 2-3 hours  
**Difficulty**: Low (template-based extension)  
**Status**: 🟢 READY TO EXECUTE

---

## Phase Breakdown

### Phase 1: Understanding Current Test (10 minutes)

**Current Coverage** (27 operations):
```
Single Precision (S):      Double Precision (D):
├─ SAXPY                   ├─ DAXPY
├─ SSCAL                   ├─ DSCAL
├─ SCOPY                   ├─ DCOPY
├─ SSWAP                   ├─ DSWAP
├─ SDOT                    ├─ DDOT
├─ SNRM2                   ├─ DNRM2
├─ SASUM                   ├─ DASUM
├─ ISAMAX                  ├─ IDAMAX
├─ SROT                    ├─ DROT
└─ SROTG                   └─ DROTG
```

**Test Structure**:
- `test_blas_level1.c` has 10 test functions (one per operation category)
- Each function has 2-4 test cases (basic + edge cases)
- Total: 27 test cases currently

### Phase 2: Complex Type Declarations (15 minutes)

**Add to test_blas_level1.c**:

Complex number type support (C23):
```c
#include <complex.h>

typedef float complex scomplex;        /* Single precision complex */
typedef double complex dcomplex;       /* Double precision complex */

/* Complex utility macros */
#define CREAL(c) (creal((c)))
#define CIMAG(c) (cimag((c)))
#define MAKE_COMPLEX(r, i) ((r) + I * (i))
```

**External declarations for complex operations**:
```c
extern void caxpy_(int *n, void *ca, void *cx, int *incx, void *cy, int *incy);
extern void zaxpy_(int *n, void *za, void *zx, int *incx, void *zy, int *incy);
extern void cscal_(int *n, void *ca, void *cx, int *incx);
extern void zscal_(int *n, void *za, void *zx, int *incx);
/* ... etc for all C/Z variants ... */
```

### Phase 3: Extend Each Test Function (90 minutes)

**For each of 10 operation categories**:

1. **test_scal_operations()**: Add CSCAL and ZSCAL test cases
2. **test_copy_operations()**: Add CCOPY and ZCOPY test cases
3. **test_swap_operations()**: Add CSWAP and ZSWAP test cases
4. **test_dot_operations()**: Add CDOTU, CDOTC, ZDOTU, ZDOTC test cases
5. **test_norm_operations()**: Add SCNRM2, DZNRM2 test cases
6. **test_asum_operations()**: Add SCASUM, DZASUM test cases
7. **test_amax_operations()**: Add ICAMAX, IZAMAX test cases
8. **test_axpy_operations()**: Add CAXPY and ZAXPY test cases
9. **test_rot_operations()**: Add CSROT and ZDROT test cases
10. **test_rotg_operations()**: Add CROTG and ZROTG test cases

**Template for adding complex test**:

```c
/* Test CAXPY (single precision complex) */
TEST_CASE("CAXPY: Single precision complex AXPY");
{
    int n = 5, incx = 1, incy = 1;
    scomplex x[] = {
        MAKE_COMPLEX(1.0f, 0.5f),
        MAKE_COMPLEX(2.0f, 1.0f),
        MAKE_COMPLEX(3.0f, 1.5f),
        MAKE_COMPLEX(4.0f, 2.0f),
        MAKE_COMPLEX(5.0f, 2.5f)
    };
    scomplex y[] = {
        MAKE_COMPLEX(1.0f, 0.0f),
        MAKE_COMPLEX(2.0f, 0.0f),
        MAKE_COMPLEX(3.0f, 0.0f),
        MAKE_COMPLEX(4.0f, 0.0f),
        MAKE_COMPLEX(5.0f, 0.0f)
    };
    scomplex alpha = MAKE_COMPLEX(2.0f, 0.0f);
    scomplex expected[] = {
        MAKE_COMPLEX(3.0f, 1.0f),      /* 1 + 2*1 + i*1 */
        MAKE_COMPLEX(6.0f, 2.0f),      /* 2 + 2*2 + i*2 */
        MAKE_COMPLEX(9.0f, 3.0f),      /* 3 + 2*3 + i*3 */
        MAKE_COMPLEX(12.0f, 4.0f),     /* 4 + 2*4 + i*4 */
        MAKE_COMPLEX(15.0f, 5.0f)      /* 5 + 2*5 + i*5 */
    };

    caxpy_(&n, &alpha, x, &incx, y, &incy);
    
    for (int i = 0; i < n; i++) {
        float real_err = fabsf(CREAL(y[i]) - CREAL(expected[i]));
        float imag_err = fabsf(CIMAG(y[i]) - CIMAG(expected[i]));
        ASSERT_TRUE(real_err < 1e-5 && imag_err < 1e-5,
                   "CAXPY element correct");
    }
}
```

### Phase 4: Compilation & Testing (30 minutes)

**Commands to execute**:

```powershell
# 1. Rebuild library and tests
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build
cmake --build . --target test_blas_level1

# 2. Run tests
.\test_blas_level1.exe

# 3. Expected output:
# ========================================
# BLAS Level 1 Test Suite
# ========================================
# Total:  54 (27 S/D + 27 C/Z)
# Passed: 54
# Failed: 0
# Success Rate: 100.0%
```

### Phase 5: Validation & Documentation (15 minutes)

**Verify**:
- [ ] All 54 tests passing
- [ ] Complex operations correct (match mathematical expectations)
- [ ] Tolerance values appropriate for float/double
- [ ] No memory errors or crashes

**Update**:
- [ ] PHASE_1_TEST_BASELINE.md with new 54-operation results
- [ ] Todo list marking this task complete
- [ ] Create commit with clear message

---

## Detailed Implementation Checklist

### Add Complex Declarations

- [ ] Add `#include <complex.h>` at top of test_blas_level1.c
- [ ] Define `scomplex` and `dcomplex` types
- [ ] Define CREAL, CIMAG, MAKE_COMPLEX macros
- [ ] Add all extern declarations for C/Z variants

### Extend test_scal_operations()

- [ ] Add CSCAL test case (basic)
- [ ] Add CSCAL test case (zero scalar edge case)
- [ ] Add ZSCAL test case (basic)
- [ ] Add ZSCAL test case (zero scalar edge case)

### Extend test_copy_operations()

- [ ] Add CCOPY test case (basic)
- [ ] Add CCOPY test case (stride variant)
- [ ] Add ZCOPY test case (basic)
- [ ] Add ZCOPY test case (zero size edge case)

### Extend test_swap_operations()

- [ ] Add CSWAP test case (basic)
- [ ] Add ZSWAP test case (basic)

### Extend test_dot_operations()

- [ ] Add CDOTU test case (unconjugated - basic)
- [ ] Add CDOTC test case (conjugated - basic)
- [ ] Add ZDOTU test case (unconjugated - basic)
- [ ] Add ZDOTC test case (conjugated - basic)
- [ ] Validate conjugation: CDOTC should conjugate first argument

### Extend test_norm_operations()

- [ ] Add SCNRM2 test case (returns float)
- [ ] Add DZNRM2 test case (returns double)

### Extend test_asum_operations()

- [ ] Add SCASUM test case (returns float)
- [ ] Add DZASUM test case (returns double)

### Extend test_amax_operations()

- [ ] Add ICAMAX test case
- [ ] Add IZAMAX test case

### Extend test_axpy_operations()

- [ ] Add CAXPY test case (basic)
- [ ] Add CAXPY test case (zero scalar)
- [ ] Add ZAXPY test case (basic)
- [ ] Add ZAXPY test case (zero scalar)

### Extend test_rot_operations()

- [ ] Add CSROT test case (rotate complex with real c,s)
- [ ] Add ZDROT test case (rotate complex double with real c,s)

### Extend test_rotg_operations()

- [ ] Add CROTG test case
- [ ] Add ZROTG test case

### Compilation & Testing

- [ ] Clean rebuild: `cmake --build . --target test_blas_level1`
- [ ] Execute: `.\test_blas_level1.exe`
- [ ] Verify: All 54 tests pass
- [ ] Check: No memory errors

### Documentation

- [ ] Update test results table in PHASE_1_TEST_BASELINE.md
- [ ] Update todo list (mark Phase 1 Week 1 complete)
- [ ] Commit with message: "Option A: Expand BLAS Level 1 to 54 operations (add C/Z precision)"

---

## Important Notes

### Complex Number Handling

**Fortran BLAS Convention**:
- Fortran passes complex numbers by reference (address of array)
- C complex needs to match: pass address of array as `void*`
- Example:
  ```c
  scomplex ca = MAKE_COMPLEX(2.0f, 0.0f);
  cscal_(&n, &ca, x, &incx);  /* &ca is void* to complex */
  ```

### Conjugation in Dot Products

- **CDOTU**: Dot product UNCONJUGATED: sum(x[i] * y[i])
- **CDOTC**: Dot product CONJUGATED: sum(conj(x[i]) * y[i])
- Validate that CDOTC gives different result from CDOTU when imaginary parts differ

### Tolerance Values

- **Single Precision (C)**: 1e-5 (float)
- **Double Precision (Z)**: 1e-14 (double)
- For complex: Check both real and imaginary parts separately

### Potential Pitfalls

⚠️ **Issue**: CMake --out-implib linking failure  
✅ **Solution**: Use direct clang linking if CMake fails (documented workaround)

⚠️ **Issue**: Complex.h not available in older C standards  
✅ **Solution**: Using C23 flag (-std=c23) in CMake, should work

⚠️ **Issue**: Fortran complex calling convention differs between compilers  
✅ **Solution**: Test incrementally, add one precision variant at a time

---

## Timeline Estimate

| Task                   | Time           | Cumulative |
| ---------------------- | -------------- | ---------- |
| Complex declarations   | 15 min         | 15 min     |
| Extend SCAL operations | 10 min         | 25 min     |
| Extend COPY operations | 10 min         | 35 min     |
| Extend SWAP operations | 5 min          | 40 min     |
| Extend DOT operations  | 15 min         | 55 min     |
| Extend NORM operations | 10 min         | 65 min     |
| Extend ASUM operations | 10 min         | 75 min     |
| Extend AMAX operations | 10 min         | 85 min     |
| Extend AXPY operations | 10 min         | 95 min     |
| Extend ROT operations  | 10 min         | 105 min    |
| Extend ROTG operations | 10 min         | 115 min    |
| Compilation & testing  | 30 min         | 145 min    |
| Documentation & commit | 15 min         | 160 min    |
| **TOTAL**              | **~2.5 hours** | -          |

---

## Success Criteria

✅ **Phase 1 Week 1 Complete When**:
- All 54 test cases passing (27 existing + 27 new C/Z)
- 100% pass rate maintained
- No compiler errors or warnings (beyond existing)
- Test execution time < 2 seconds
- Documentation updated with new metrics
- Code committed with clear message

---

## After Option A Succeeds

**Recommended Next Steps**:

1. **Quick Review**: Run test suite 3-4 times to ensure stability
2. **Commit to Repository**: `git commit -m "Option A: BLAS L1 complex type support - 54/54 tests passing"`
3. **Update Documentation**: PHASE_1_TEST_BASELINE.md with expanded metrics
4. **Choose Phase 1 Week 2**: Option B (BLAS Level 2) or Option D (performance benchmarking)

---

**Ready to Begin?** ✅ All prerequisites met. Execute Step 1 now.

