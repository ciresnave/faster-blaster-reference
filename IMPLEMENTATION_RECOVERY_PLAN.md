# Implementation Recovery Plan: faster-blaster-reference

**Status**: POST-MORTEM RECOVERY - Systematic 1-op-at-a-time rebuild with test+commit safeguards

**Date Started**: 2025-02-14

**Problem**: Previous LLM session generated 1,810 skeleton C files, overwriting working BLAS L2/L3 and LAPACK implementations. Only BLAS L1 (~45 ops) remains functional.

**Solution**: Implement operations in dependency order, with immediate testing and git commits for each operation to prevent future data loss.

---

## 📊 Current Implementation Status

| Category              | Target        | Implemented | Status            |
| --------------------- | ------------- | ----------- | ----------------- |
| **BLAS L1**           | 56 ops        | ~45 ops     | ✅ 80% Complete    |
| **BLAS L2**           | 90 ops        | 0 ops       | ❌ 0% (All stubs)  |
| **BLAS L3**           | 30 ops        | 0 ops       | ❌ 0% (All stubs)  |
| **LAPACK**            | 1,486 ops     | 0 ops       | ❌ 0% (All stubs)  |
| **TOTAL BLAS/LAPACK** | **1,662 ops** | **~45 ops** | **2.7% Complete** |

---

## 🎯 Phase 1: BLAS L2 (90 operations)

### Priority Order (by dependency chain)

**Stage 1: Foundation Level 2 Operations**
1. ✅ **SGEMV, DGEMV, CGEMV, ZGEMV** (4 ops) - General matrix-vector multiply
2. ⏳ **SGER, DGER, CGERU, CGERU, ZGER, ZGERU** (6 ops) - General rank-1 update
3. ⏳ **SSYMV, DSYMV, CSYMV, ZSYMV** (4 ops) - Symmetric matrix-vector multiply
4. ⏳ **SSYR, DSYR, CSYR, ZSYR** (4 ops) - Symmetric rank-1 update
5. ⏳ **STRMV, DTRMV, CTRMV, ZTRMV** (4 ops) - Triangular matrix-vector multiply
6. ⏳ **STRSV, DTRSV, CTRSV, ZTRSV** (4 ops) - Triangular matrix solve

**Stage 2: Banded & Specialized Operations**
7. ⏳ **SGBMV, DGBMV, CGBMV, ZGBMV** (4 ops) - General banded matrix-vector
8. ⏳ **SBMV, DBMV, CHBMV, ZHBMV** (4 ops) - Banded symmetric/Hermitian
9. ⏳ **STBMV, DTBMV, CTBMV, ZTBMV** (4 ops) - Banded triangular matrix-vector
10. ⏳ **STBSV, DTBSV, CTBSV, ZTBSV** (4 ops) - Banded triangular solve

**Stage 3: Packed Storage Format Operations**
11. ⏳ **SSPMV, DSPMV, CSPMV, ZSPMV** (4 ops) - Packed symmetric matrix-vector
12. ⏳ **STPMV, DTPMV, CTPMV, ZTPMV** (4 ops) - Packed triangular matrix-vector
13. ⏳ **STPSV, DTPSV, CTPSV, ZTPSV** (4 ops) - Packed triangular solve

**Stage 4: Rank Updates & Complex Variations**
14. ⏳ **SSYR2, DSYR2, CSYR2, ZSYR2** (4 ops) - Symmetric rank-2 update
15. ⏳ **SSPR, DSPR, CSPR, ZSPR** (4 ops) - Packed symmetric rank-1 update
16. ⏳ **SSPR2, DSPR2, CSPR2, ZSPR2** (4 ops) - Packed symmetric rank-2 update
17. ⏳ **SDOT (CBLAS variant), DDOT (CBLAS variant)** etc. - CBLAS wrappers

**Remaining**: ~18 additional operations

---

## 🛠️ Workflow for Each Operation

### Example: Implementing SGEMV (Single Precision General Matrix-Vector Multiply)

#### Step 1: Verify Source Implementation
```bash
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\blas\level2\
cat sgemv.c  # Verify implementation exists
```

#### Step 2: Clean Build to Regenerate Symbols
```bash
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\
rm -rf build-extended
mkdir build-extended
cd build-extended
cmake .. -G Ninja -DCMAKE_BUILD_TYPE=Release
ninja libblas_lapack_reference.a
```

#### Step 3: Verify Symbol Compiled
```bash
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build-extended
llvm-nm libblas_lapack_reference.a | Select-String "sgemv_ref"
# Should show non-zero size, e.g.: "00001234 T sgemv_ref"
# NOT "00000000 T sgemv_ref" (zero size = stub)
```

#### Step 4: Create Test File
Create `tests/test_sgemv_basic.c`:
```c
#include <stdio.h>
#include <math.h>
#include <blas_reference.h>

void test_sgemv_basic() {
    /* Test: y := alpha*A*x + beta*y */
    int m = 3, n = 2, lda = 3;
    float A[9] = {1, 2, 3, 4, 5, 6, 7, 8, 9};  // 3x3 column-major
    float x[2] = {1, 2};
    float y[3] = {0, 0, 0};
    float alpha = 1.0, beta = 0.0;
    
    sgemv_ref('N', m, n, alpha, A, lda, x, 1, beta, y, 1);
    
    /* Expected: A*x = [1*1 + 4*2, 2*1 + 5*2, 3*1 + 6*2] = [9, 12, 15] */
    printf("Result: [%f, %f, %f]\n", y[0], y[1], y[2]);
    printf("Expected: [9.000000, 12.000000, 15.000000]\n");
    
    /* Simple assertions */
    float tol = 1e-6;
    if (fabs(y[0] - 9.0) < tol && fabs(y[1] - 12.0) < tol && fabs(y[2] - 15.0) < tol) {
        printf("✅ TEST PASSED\n");
        return 0;
    } else {
        printf("❌ TEST FAILED\n");
        return 1;
    }
}

int main() {
    return test_sgemv_basic();
}
```

#### Step 5: Build & Run Test
```bash
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build-extended
gcc -I../include -L. tests/test_sgemv_basic.c -o test_sgemv_basic -lblas_lapack_reference
./test_sgemv_basic
# Should output: ✅ TEST PASSED
```

#### Step 6: Verify with llvm-nm
```bash
llvm-nm libblas_lapack_reference.a | Select-String "sgemv_ref"
# Must show non-zero size (successful compilation)
```

#### Step 7: Git Commit
```bash
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\
git add src/blas/level2/sgemv.c tests/test_sgemv_basic.c
git commit -m "Implement SGEMV (single precision BLAS L2) with correctness test

- sgemv_ref: y := alpha*A*x + beta*y
- Supports transpose (trans='N', 'T', 'C')
- Tested for correctness with unit test
- Symbol verified non-zero in compiled library"
```

#### Step 8: Move to Next Precision Variant
Repeat for DGEMV, CGEMV, ZGEMV (double, complex single, complex double)

---

## 📋 Checklist for Each Operation

- [ ] Source file exists and contains real implementation (not stub)
- [ ] `llvm-nm` shows non-zero symbol size AFTER build
- [ ] Test file created with basic correctness cases
- [ ] Test compiles without errors
- [ ] Test runs and passes locally
- [ ] Git commit created with clear message
- [ ] No warnings in build output
- [ ] Proceed to next operation

---

## 🚨 Prevention: Why This Matters

**Previous Disaster**:
- 1,810 skeleton files generated without testing
- Overwrite working implementations
- No git commits between generation and discovery (1 month later)
- Only old `.bak` files exist for recovery (~1 month old)
- **Result**: ~1,600 operations lost, must rebuild from scratch

**This Time - Safeguards**:
1. **Immediate Testing**: Each operation tested locally BEFORE commit
2. **Immediate Commits**: Git commit after every successful test
3. **Symbol Verification**: `llvm-nm` validates actual compilation
4. **One Operation Per Commit**: Small, focused commits for easy rollback
5. **Test Preservation**: Tests stay in repo for regression checking

---

## 📈 Progress Tracking

### BLAS L2 Implementation Progress

| Operation | Single | Double | Complex Single | Complex Double | Status   | Notes                   |
| --------- | ------ | ------ | -------------- | -------------- | -------- | ----------------------- |
| GEMV      | ⏳      | ⏳      | ⏳              | ⏳              | Planning | 4 variants to implement |
| GER       | ⏳      | ⏳      | ⏳              | ⏳              | Planning | 6 variants (GERU, GERC) |
| SYMV      | ⏳      | ⏳      | ⏳              | ⏳              | Planning | 4 variants              |
| SYR       | ⏳      | ⏳      | ⏳              | ⏳              | Planning | 4 variants              |
| TRMV      | ⏳      | ⏳      | ⏳              | ⏳              | Planning | 4 variants              |
| TRSV      | ⏳      | ⏳      | ⏳              | ⏳              | Planning | 4 variants              |
| ...       | ...    | ...    | ...            | ...            | ...      | ...                     |

---

## 🔄 Implementation Order Rationale

1. **GEMV first**: Foundation for other operations
2. **GER/SYR/SYMV next**: Rank updates and symmetric operations build on GEMV
3. **TRMV/TRSV after**: Triangular operations can reuse GEMV logic
4. **Banded & Packed**: More specialized variants
5. **BLAS L3 after L2**: Matrix-matrix ops need solid L2 foundation
6. **LAPACK after BLAS**: All LAPACK depends on complete BLAS

---

## ✅ Success Criteria

- [ ] All BLAS L2 operations implemented and tested
- [ ] All source files show non-zero symbol size in `llvm-nm`
- [ ] All tests pass locally
- [ ] Each operation has dedicated test file
- [ ] Git history shows atomic commits per operation
- [ ] No regressions in BLAS L1 (still all passing)
- [ ] Build succeeds with zero warnings
- [ ] Ready to begin BLAS L3 implementation

---

## 📅 Timeline Estimate

- **BLAS L2 (90 ops, 4 precisions each)**: ~40-50 hours
  - ~30 min per operation (implementation already exists, just needs rebuild + test + commit)
  - 4 precision variants = 4 tests per operation
  
- **BLAS L3 (30 ops)**: ~15-20 hours
  - Fewer operations, can reuse L2 patterns

- **LAPACK (1,486 ops)**: ~200-300 hours
  - Much larger, will process in batches (drivers → computational → auxiliary)

- **Total Phase 1 (Standard BLAS/LAPACK)**: ~250-370 hours
  - Conservative estimate: 5-7 weeks full-time development

---

**Next Action**: Begin implementing SGEMV (first of BLAS L2)

