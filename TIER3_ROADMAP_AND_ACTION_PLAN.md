# TIER 3 BLAS LEVEL 2 - ACTION PLAN & ROADMAP

**Status**: 🟢 READY TO BEGIN (Session 6)

**Objective**: Implement and test all BLAS Level 2 operations (90 operations)

**Expected Duration**: 2-3 weeks

**Build Status**: ✅ Static library model proven stable from Session 5

---

## What is BLAS Level 2?

**Definition**: Matrix-vector operations with O(n²) arithmetic on O(n²) data (memory bandwidth bound).

**Categories**:
1. **General Matrix** (GEMV, GER) - 8 operations
2. **Symmetric Matrix** (SYMV, SYR, SYR2, SPMV, SPR, SPR2) - 16 operations
3. **Hermitian Matrix** (CHEMV, CHER, CHER2, CHPMV, CHPR, CHPR2) - 12 operations (complex only)
4. **Triangular Matrix** (TRMV, TRSV, TPMV, TPSV, TBMV, TBSV) - 24 operations
5. **Banded Matrices** (GBMV, SBMV, TBMV, TBSV) - covered in triangular/symmetric

**Total**: 90 operations across 4 precisions (S/D/C/Z)

---

## Implementation Strategy

### Phase 1: Real-Valued Operations (Week 1-2)
Focus on S (single) and D (double) precision first:
- SGEMV, DGEMV (general matrix-vector)
- SGER, DGER (general rank-1 update)  
- SSYMV, DSYMV (symmetric matrix-vector)
- SSYR, DSYR, SSYR2, DSYR2 (symmetric rank updates)
- STRMV, DTRMV, STRSV, DTRSV (triangular operations)
- SBMV, DGBMV, SGBMV, DGBMV (banded operations)
- SPMV, DPMV, SPSV, DPSV, SPR, DSPR, SPR2, DSPR2 (packed storage)

**Why This Approach?**
- Real operations don't have Windows CRT compatibility issues
- Build infrastructure from Level 1 already works for real types
- Can test with simple dot/axpy from Level 1
- Complex operations can come later if needed

### Phase 2: Complex-Valued Operations (Week 3)
If Phase 1 succeeds, address complex variants:
- CGEMV, ZGEMV (complex general)
- CGERU, ZGERU, CGERC, ZGERC (complex rank-1)
- CHEMV, ZHEMV (Hermitian)
- CHER, ZHER, CHER2, ZHER2 (Hermitian rank updates)
- (and packed/banded complex variants)

---

## TIER 3 Implementation Checklist

### ✅ Already Complete (Session 4-5)
- [x] SROT, DROT (rotation - Level 1)
- [x] SROTM, DROTM, SROTMG, DROTMG (modified rotation - Level 1)
- [x] Build system stable (STATIC library)
- [x] Test infrastructure working
- [x] Rotation tests passing (10/10)

### ⏳ TODO: Phase 1 - Real Operations (Start Session 6)

#### Task 1.1: General Matrix Operations (2-3 days)
```
[ ] SGEMV.c - Single precision matrix-vector (122 lines, status: EXISTS)
[ ] DGEMV.c - Double precision matrix-vector
[ ] SGER.c  - Single precision rank-1 update
[ ] DGER.c  - Double precision rank-1 update

Verification:
[ ] Create test_gemv_real.c
[ ] Test correctness: y = alpha*A*x + beta*y
[ ] Test transpose: y = alpha*A^T*x + beta*y
[ ] Test stride handling (incx, incy not 1)
[ ] Compile against static library
[ ] Run all tests (expect 8+ test cases)
```

**Key Test Pattern**:
```c
// Test SGEMV: y := 0.5*A*x + 0.3*y
float A[3*3] = {1,2,3, 4,5,6, 7,8,9};  // 3x3, column-major
float x[3] = {1,2,3};
float y[3] = {0.1, 0.2, 0.3};
float alpha = 0.5, beta = 0.3;

sgemv_ref('N', 3, 3, alpha, A, 3, x, 1, beta, y, 1);

// Expected: y = 0.5 * [14, 32, 50] + 0.3 * [0.1, 0.2, 0.3]
//           y = [7, 16, 25] + [0.03, 0.06, 0.09]
//           y = [7.03, 16.06, 25.09]
```

#### Task 1.2: Symmetric Operations (2-3 days)
```
[ ] SSYMV.c - Single precision symmetric matrix-vector
[ ] DSYMV.c - Double precision symmetric matrix-vector
[ ] SSYR.c  - Single precision symmetric rank-1 update
[ ] DSYR.c  - Double precision symmetric rank-1 update
[ ] SSYR2.c - Single precision symmetric rank-2 update
[ ] DSYR2.c - Double precision symmetric rank-2 update

Verification:
[ ] Create test_symmetric_real.c
[ ] Test SSYMV with symmetric matrix
[ ] Test SYR (A := alpha*x*x^T + A)
[ ] Test SYR2 (A := alpha*x*y^T + alpha*y*x^T + A)
[ ] Test with both upper and lower storage
[ ] Run all tests
```

#### Task 1.3: Triangular Operations (2-3 days)
```
[ ] STRMV.c - Single precision triangular matrix-vector multiply
[ ] DTRMV.c - Double precision triangular matrix-vector multiply
[ ] STRSV.c - Single precision triangular system solve
[ ] DTRSV.c - Double precision triangular system solve
[ ] STBMV.c - Single precision banded triangular matrix-vector
[ ] DTBMV.c - Double precision banded triangular matrix-vector
[ ] STBSV.c - Single precision banded triangular solve
[ ] DTBSV.c - Double precision banded triangular solve

Verification:
[ ] Create test_triangular_real.c
[ ] Test STRMV with upper/lower triangular matrices
[ ] Test STRSV (triangular solve: T*x = b)
[ ] Test unit/non-unit diagonal
[ ] Test transpose variants
[ ] Test banded storage (band width parameter)
[ ] Run all tests
```

#### Task 1.4: Packed Storage Operations (2-3 days)
```
[ ] SSPMV.c - Single precision symmetric packed matrix-vector
[ ] DSPMV.c - Double precision symmetric packed matrix-vector
[ ] SSPR.c  - Single precision symmetric packed rank-1 update
[ ] DSPR.c  - Double precision symmetric packed rank-1 update
[ ] SSPR2.c - Single precision symmetric packed rank-2 update
[ ] DSPR2.c - Double precision symmetric packed rank-2 update
[ ] STPMV.c - Single precision triangular packed matrix-vector
[ ] DTPMV.c - Double precision triangular packed matrix-vector
[ ] STPSV.c - Single precision triangular packed solve
[ ] DTPSV.c - Double precision triangular packed solve

Verification:
[ ] Create test_packed_real.c
[ ] Test packed storage conversion (full → packed)
[ ] Test SSPMV with packed symmetric matrix
[ ] Test SPR/SPR2 with various vectors
[ ] Test with both upper/lower packing
[ ] Verify results match non-packed versions
[ ] Run all tests
```

#### Task 1.5: Banded Operations (2 days)
```
[ ] SGBMV.c - Single precision general banded matrix-vector
[ ] DGBMV.c - Double precision general banded matrix-vector
[ ] SBMV.c  - Single precision symmetric banded matrix-vector
[ ] DBMV.c  - Double precision symmetric banded matrix-vector

Verification:
[ ] Create test_banded_real.c
[ ] Test with various band widths (kl, ku parameters)
[ ] Test general banded (both upper and lower)
[ ] Test symmetric banded (1 band parameter)
[ ] Verify correct handling of band storage
[ ] Run all tests
```

#### Task 1.6: Integration & Real Operations Complete (2 days)
```
[ ] Build CMakeLists.txt update (add Level 2 real sources)
[ ] Rebuild static library with all Level 2 real ops
[ ] Run comprehensive test suite (all real operations)
[ ] Update TIER 3 completion report
[ ] Verify no regressions in Level 1

Result Target: ✅ 40+ real-valued Level 2 operations tested & working
```

### ⏸️ TODO: Phase 2 - Complex Operations (Later, if time permits)

```
[ ] CGEMV, ZGEMV (complex general matrix-vector)
[ ] CGERU, ZGERU, CGERC, ZGERC (complex rank-1)
[ ] CHEMV, ZHEMV (Hermitian matrix-vector)
[ ] CHER, ZHER, CHER2, ZHER2 (Hermitian rank updates)
[ ] CHPMV, ZHPMV, CHPR, ZHPR, CHPR2, ZHPR2 (Hermitian packed)
[ ] CTRMV, ZTRMV, CTRSV, ZTRSV (triangular complex)
[ ] etc...

Note: Deferred until Windows CRT compatibility layer implemented
```

---

## Files to Check / Potentially Already Exist

**Already confirmed exist**:
- ✅ sgemv.c (122 lines - seen above)

**Need to verify**:
```bash
# Check which Level 2 operations already exist
ls -la src/blas/level2/*.c

# Expected: Should see many already implemented from previous sessions
# If so: Just need to test and verify they're in build
```

---

## Build Integration Steps

### Step 1: Add Level 2 to CMakeLists.txt
```cmake
# In CMakeLists.txt, after Level 1 sources, add:

set(BLAS_L2_SOURCES
    src/blas/level2/sgemv.c
    src/blas/level2/dgemv.c
    src/blas/level2/sger.c
    src/blas/level2/dger.c
    # ... add all 40+ real operations
)

# Append to target_sources
target_sources(blas_lapack_reference PRIVATE ${BLAS_L2_SOURCES})
```

### Step 2: Add Level 2 Headers to blas_reference.h
```c
// Add declarations:
void sgemv_ref(char trans, int m, int n, float alpha, const float *A, int lda,
               const float *x, int incx, float beta, float *y, int incy);
void dgemv_ref(char trans, int m, int n, double alpha, const double *A, int lda,
               const double *x, int incx, double beta, double *y, int incy);
// ... etc
```

### Step 3: Rebuild
```bash
cd build
cmake --build . --config Release
```

### Step 4: Test Program
```c
// test_level2_real.c
#include <blas_reference.h>
#include <stdio.h>

void test_sgemv(void) {
    // Test matrix-vector multiply
    float A[9] = {1,2,3, 4,5,6, 7,8,9};  // 3x3 column-major
    float x[3] = {1,2,3};
    float y[3] = {0,0,0};
    
    sgemv_ref('N', 3, 3, 1.0f, A, 3, x, 1, 0.0f, y, 1);
    
    printf("SGEMV result: y=[%.1f, %.1f, %.1f]\n", y[0], y[1], y[2]);
    // Expected: y=[14, 32, 50]
}

int main(void) {
    test_sgemv();
    return 0;
}
```

---

## Success Criteria

### Tier 3 Phase 1 Complete When:
1. ✅ All 40 real-valued Level 2 operations exist in src/blas/level2/
2. ✅ CMakeLists.txt includes all Level 2 sources
3. ✅ Static library builds cleanly (0 errors)
4. ✅ Test program compiles and links successfully
5. ✅ All Level 2 tests pass (correctness verified)
6. ✅ No regressions in Level 1 operations
7. ✅ Documentation updated (TIER3_COMPLETION_REPORT.md)

### Performance Goals (Secondary):
- ✅ SGEMV: Achieves > 50% peak memory bandwidth on typical CPU
- ✅ STRMV: Correct triangular multiplication
- ⚠️ Note: Reference implementation prioritizes correctness over performance

---

## Dependency Map

**Level 2 depends on Level 1**:
- GEMV uses AXPY internally
- SYR/SYR2 use AXPY for update
- TRSV uses TRMV + scaling

**Level 2 required by Level 3/LAPACK**:
- GEMM often uses GEMV for edge cases
- GETRF (LU) uses GEMV for pivot selection
- QRFACTORIZATION uses TRSV/TRMV

---

## Recommendations

### Do This First (Session 6)
1. ✅ Verify which Level 2 operations already exist in codebase
2. ✅ Check if any are already integrated in CMakeLists.txt
3. ✅ If existing: Just add to build, test, verify
4. ✅ If missing: Implement following template from SGEMV above

### Resource: SGEMV as Template
All Level 2 real operations follow similar pattern:
```c
BLAS_L2_KERNEL
void operation_ref(char trans, int m, int n, float alpha, const float *A, int lda,
                   const float *x, int incx, float beta, float *y, int incy) {
    if (m <= 0 || n <= 0) return;
    if (alpha == 0.0f && beta == 1.0f) return;
    
    // Handle transpose
    if (trans == 'N' || trans == 'n') {
        // Non-transposed path
    } else {
        // Transposed path
    }
}
```

### Testing Strategy
1. Create one test program per category (gemv, symmetric, triangular, packed, banded)
2. Each test verifies correctness with known results
3. Run all tests against static library
4. Verify results match numerical expectations

---

## Time Breakdown (Estimate)

| Task                            | Duration               | Output                                 |
| ------------------------------- | ---------------------- | -------------------------------------- |
| Verify existing implementations | 1 day                  | Knowledge of what already exists       |
| Implement missing Level 2 ops   | 5 days                 | ~40 operations, test templates         |
| Create comprehensive test suite | 3 days                 | 5 test programs (100+ test cases)      |
| Integration & CMakeLists update | 1 day                  | Clean build, all Level 2 in static lib |
| Run full test suite             | 1 day                  | All tests passing, metrics             |
| Documentation                   | 2 days                 | TIER3_COMPLETION_REPORT.md             |
| **TOTAL**                       | **13 days (~2 weeks)** | **✅ TIER 3 COMPLETE**                  |

---

## Handoff Notes for Next Developer

- [ ] Previous session (Session 5) completed TIER 2 rotation operations
- [ ] Static library model proven working
- [ ] No build system issues in Level 1
- [ ] SGEMV already exists (122 lines) - use as reference
- [ ] Complex operations deferred (Windows CRT compatibility)
- [ ] Ready to proceed with Level 2 implementation

---

## Session 6 Day 1 TODO

1. **Check what Level 2 operations already exist**:
   ```bash
   ls -la src/blas/level2/ | wc -l
   ```

2. **Check CMakeLists.txt for Level 2**:
   ```bash
   grep -n "level2" CMakeLists.txt
   ```

3. **Identify which need implementation vs already done**:
   ```bash
   # List all expected Level 2 operations
   # Cross-check against src/blas/level2/ directory
   ```

4. **Quick decision**:
   - If 40+ already exist: Integrate into build, test
   - If <20 exist: Implement rest following SGEMV template

5. **Start with SGEMV verification**:
   - Test that existing sgemv.c is working correctly
   - Extend test to DGEMV (just need precision change)

---

**Document Status**: ✅ READY FOR SESSION 6

**Approved By**: Session 5 completion

**Review Date**: Session 6 kickoff

**Next Handoff**: After TIER 3 Phase 1 complete (2-3 weeks)

