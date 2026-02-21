# Phase 0 Day 2 Tier 1 LAPACK Operations - Implementation Checklist

**Status**: Ready for Implementation  
**Total Tier 1 Operations**: 22 core operations  
**Estimated Phase 0 Day 2 Coverage**: 5-10 operations (foundational layer)  
**Estimated Phase 1 Completion**: All 22 operations

---

## Quick Reference

### Legend
- ✅ = Completed
- ⏳ = In Progress  
- ⬜ = Not Started
- 🔴 = Blocked
- ⭐ = High Priority (Phase 0 Day 2 focus)

---

## Tier 1A: Linear System Solving (8 operations)

Essential operations for solving Ax = b across precision levels.

### GETRF - LU Factorization (⭐ **HIGHEST PRIORITY**)

| Property                    | Value                                                                                                                                                                                          |
| --------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Significance**            | Foundational for all linear system solving                                                                                                                                                     |
| **LAPACK File**             | `src/lapack/computational/dgetrf.c` (53 lines)                                                                                                                                                 |
| **Current Status**          | ⬜ Implemented in double precision                                                                                                                                                              |
| **Precision Dependency**    | ✅ HIGH - Backward error O(ε κ(A))                                                                                                                                                              |
| **Tier 1 Tasks**            | 1. Create wrapper in `precision_dispatch.c` for IEEE 64 path<br/>2. Create MPFR 128-bit version stub<br/>3. Auto-select based on condition number<br/>4. Create tests: Hilbert, random, banded |
| **Phase 0 Day 2 Target**    | ✅ YES - Wire IEEE+MPFR dispatch                                                                                                                                                                |
| **Dependencies**            | GECON (condition estimation)                                                                                                                                                                   |
| **Test Matrix Types**       | Random (κ~100), Hilbert (κ~1e5), Vandermonde (κ~1e8)                                                                                                                                           |
| **Expected Phase 0 Output** | Wrapper routing IEEE 64 → precision dispatch framework                                                                                                                                         |

```c
// Implementation sketch
fb_status_t fb_lapack_getrf(
    const fb_precision_context_t* ctx,
    int m, int n, void* a, int lda, int* ipiv
) {
    switch (ctx->precision) {
        case FB_PREC_DOUBLE:
            return fb_lapack_getrf_ieee64(m, n, (double*)a, lda, ipiv);
        case FB_PREC_MPFR:
            return fb_lapack_getrf_mpfr(ctx, m, n, a, lda, ipiv);
        default:
            return FB_STATUS_PRECISION_NOT_SUPPORTED;
    }
}
```

### GETRS - Triangular Solve (⭐ **PRIORITY 2**)

| Property                 | Value                                                                                                                                                          |
| ------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Significance**         | Uses LU factors from GETRF to solve Ax = b                                                                                                                     |
| **LAPACK File**          | `src/lapack/computational/dgetrs.c` (68 lines)                                                                                                                 |
| **Precision Dependency** | ✅ HIGH - Forward error compounds from GETRF                                                                                                                    |
| **Tier 1 Tasks**         | 1. Create wrapper routing to IEEE 64 or MPFR<br/>2. Link to GETRF precision context<br/>3. Test backward/forward errors<br/>4. Validate condition number usage |
| **Phase 0 Day 2 Target** | ✅ YES - Wire along with GETRF                                                                                                                                  |
| **Dependencies**         | GETRF (must use consistent precision)                                                                                                                          |
| **Phase 0 Output**       | Wrapper with context threading                                                                                                                                 |

### GECON - Condition Number Estimation (⭐ **PRIORITY 3**)

| Property                 | Value                                                                                                                               |
| ------------------------ | ----------------------------------------------------------------------------------------------------------------------------------- |
| **Significance**         | Estimates κ(A) → drives precision selection decision                                                                                |
| **Current Status**       | ⬜ Implemented                                                                                                                       |
| **Precision Dependency** | ⚠️ MEDIUM-HIGH - κ estimation itself can overflow                                                                                    |
| **Tier 1 Tasks**         | 1. Wrap for IEEE 64<br/>2. Handle κ > 10^15 gracefully<br/>3. Test against exact eigenvalue bounds<br/>4. Return overflow indicator |
| **Phase 0 Day 2 Target** | ✅ YES - Core to auto-precision dispatch                                                                                             |
| **Dependencies**         | GETRF (uses LU factors)                                                                                                             |
| **Phase 0 Output**       | Wrapper returning precision recommendation                                                                                          |

```c
// Pseudo-implementation
fb_precision_level_t fb_recommend_precision(double estimated_kappa) {
    if (estimated_kappa < 1e6)    return FB_PREC_IEEE64;
    if (estimated_kappa < 1e12)   return FB_PREC_MPFR_128;
    return FB_PREC_MPFR_256;
}
```

### POTRF - Cholesky Factorization (⭐ **PRIORITY 4**)

| Property                 | Value                                                                                                                                                    |
| ------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Significance**         | Specialized for positive definite systems (faster than LU)                                                                                               |
| **LAPACK File**          | `src/lapack/computational/dpotrf.c` (62 lines)                                                                                                           |
| **Precision Dependency** | ✅ HIGH - Similar error bounds to LU                                                                                                                      |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Detect indefiniteness (info > 0)<br/>3. Auto-promote to MPFR if nearly indefinite<br/>4. Test with ill-conditioned SPD matrices |
| **Phase 0 Day 2 Target** | ⏳ MAYBE - If time permits after GETRF/GETRS                                                                                                              |
| **Dependencies**         | POTRF (self) - can detect indefiniteness                                                                                                                 |
| **Phase 0 Output**       | Wrapper for IEEE 64 + indefiniteness detection                                                                                                           |

### POTRS - Cholesky Solve (⭐ **PRIORITY 5**)

| Property                 | Value                                                                              |
| ------------------------ | ---------------------------------------------------------------------------------- |
| **Significance**         | Solve using Cholesky factor                                                        |
| **Dependencies**         | POTRF                                                                              |
| **Tier 1 Tasks**         | 1. Link to POTRF precision<br/>2. Test consistency<br/>3. Compare with GETRF+GETRS |
| **Phase 0 Day 2 Target** | ⏳ With POTRF if implemented                                                        |
| **Phase 0 Output**       | Wrapper routing to POTRF context                                                   |

### GESV - Full Solver (⭐ **PRIORITY 1 ALTERNATIVE**)

| Property                 | Value                                                                                                                                     |
| ------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------- |
| **Significance**         | One-call interface: factor + solve                                                                                                        |
| **Current Status**       | ⬜ Likely thin wrapper calling GETRF + GETRS                                                                                               |
| **Precision Dependency** | ✅ HIGH - Combines both operations                                                                                                         |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Estimate condition number before solve<br/>3. Automatically select precision<br/>4. Test with benchmark problems |
| **Phase 0 Day 2 Target** | ✅ ALTERNATIVE to individual GETRF/GETRS                                                                                                   |
| **Dependencies**         | GETRF, GETRS, GECON                                                                                                                       |
| **Phase 0 Output**       | High-level wrapper with auto-precision                                                                                                    |

**Strategic Note**: GESV is excellent for initial implementation - single operation demonstrating full precision dispatch pipeline.

### POSV - SPD Solver (⭐ **PRIORITY 6**)

| Property                 | Value                                                                                         |
| ------------------------ | --------------------------------------------------------------------------------------------- |
| **Significance**         | Equivalent to GESV but for positive definite                                                  |
| **Precision Dependency** | ✅ HIGH - Similar to GESV                                                                      |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Link condition estimation to POSV<br/>3. Test with SPD test matrices |
| **Phase 0 Day 2 Target** | ⏳ If time after GESV                                                                          |
| **Phase 0 Output**       | Wrapper with SPD-specific error handling                                                      |

### GTSV - Tridiagonal Solver (⭐ **PRIORITY 7**)

| Property                 | Value                                                                                            |
| ------------------------ | ------------------------------------------------------------------------------------------------ |
| **Significance**         | Specialized for tridiagonal systems (banded)                                                     |
| **Precision Dependency** | ⚠️ MEDIUM - Specialized structure                                                                 |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test on finite difference matrices<br/>3. Compare with GESV performance |
| **Phase 0 Day 2 Target** | ⬜ Phase 1 (nice-to-have)                                                                         |
| **Phase 0 Output**       | Placeholder wrapper                                                                              |

---

## Tier 1B: QR Decomposition & Least Squares (4 operations)

Least squares solving via numerically stable QR decomposition.

### GEQRF - QR Factorization (⭐ **PRIORITY 8**)

| Property                 | Value                                           |
| ------------------------ | ----------------------------------------------- |
| **Significance**         | Backward stable factorization for least squares |
| **LAPACK File**          | `src/lapack/computational/dgeqrf.c` (63 lines)  |
| **Precision Dependency** | ✅ MEDIUM-HIGH - Loss of orthogonality in Q      |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test orthogonality:    |  | Q^T Q - I |  | _F<br/>3. Use for rank-deficient systems<br/>4. Test tall-thin matrices (m >> n) |
| **Phase 0 Day 2 Target** | ⏳ MAYBE - If time after linear solvers          |
| **Dependencies**         | None (standalone)                               |
| **Phase 0 Output**       | Wrapper + orthogonality test                    |

### ORGQR - Generate Q from QR (⭐ **PRIORITY 9**)

| Property                 | Value                                  |
| ------------------------ | -------------------------------------- |
| **Significance**         | Reconstruct orthogonal Q matrix        |
| **Precision Dependency** | ✅ MEDIUM - Accumulation of reflections |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test          |  | Q^T Q - I |  | after ORGQR<br/>3. Link to GEQRF precision |
| **Phase 0 Day 2 Target** | ⏳ With GEQRF                           |
| **Phase 0 Output**       | Wrapper with orthogonality validation  |

### GELS - Least Squares Solver (⭐ **PRIORITY 10**)

| Property                 | Value                                                                                                                                       |
| ------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------- |
| **Significance**         | Complete least squares: QR factorization + solve                                                                                            |
| **Current Status**       | ⬜ Likely calls GEQRF + TRSM                                                                                                                 |
| **Precision Dependency** | ✅ HIGH - Combines factorization + solve                                                                                                     |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test on underdetermined/overdetermined systems<br/>3. Compare residuals: IEEE vs MPFR<br/>4. Benchmark against SVD |
| **Phase 0 Day 2 Target** | ⏳ MAYBE - High-level operation                                                                                                              |
| **Dependencies**         | GEQRF, TRSM                                                                                                                                 |
| **Phase 0 Output**       | Wrapper with precision routing                                                                                                              |

### GELSY - Rank-Revealing QR (⭐ **PRIORITY 11**)

| Property                 | Value                                                                                                                |
| ------------------------ | -------------------------------------------------------------------------------------------------------------------- |
| **Significance**         | Least squares with rank determination                                                                                |
| **Precision Dependency** | ✅ HIGH - Rank detection sensitive to threshold                                                                       |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test rank detection with ill-conditioned matrices<br/>3. Set precision-aware rank threshold |
| **Phase 0 Day 2 Target** | ⬜ Phase 1                                                                                                            |
| **Phase 0 Output**       | Placeholder                                                                                                          |

---

## Tier 1C: Eigenvalue Problems (6 operations)

Symmetric and general eigenvalue problems with emphasis on eigenvector accuracy.

### SYEV - Dense Symmetric Eigenvalues (⭐ **PRIORITY 12**)

| Property                 | Value                                                  |
| ------------------------ | ------------------------------------------------------ |
| **Significance**         | Most common eigenvalue problem                         |
| **LAPACK File**          | `src/lapack/computational/dsyev.c` (may be dispatcher) |
| **Precision Dependency** | ✅ HIGH - Eigenvectors sensitive to clustering          |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test orthogonality:           |  | V^T A V - Λ |  | <br/>3. Test on matrices with clustered λ<br/>4. Compare with SYEVD (divide-and-conquer)<br/>5. Measure eigenvector perturbation |
| **Phase 0 Day 2 Target** | ⏳ MAYBE - Time permitting                              |
| **Dependencies**         | SYTRD (tridiagonal reduction)                          |
| **Test Case**            | Matrix with eigenvalues: 1.0, 1.0+1e-12, 1.0+2e-12     |
| **Phase 0 Output**       | Wrapper with eigenvector orthogonality test            |

### HEEV - Hermitian Eigenvalues (⭐ **PRIORITY 13**)

| Property                 | Value                                                                                            |
| ------------------------ | ------------------------------------------------------------------------------------------------ |
| **Significance**         | Complex symmetric eigenvalues                                                                    |
| **Precision Dependency** | ✅ HIGH - Same as SYEV                                                                            |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test orthogonality in complex space<br/>3. Link to SYEV precision logic |
| **Phase 0 Day 2 Target** | ⏳ Phase 1 - after SYEV                                                                           |
| **Phase 0 Output**       | Wrapper template                                                                                 |

### GEEV - General Eigenvalues (⭐ **PRIORITY 14**)

| Property                 | Value                                                                                                                    |
| ------------------------ | ------------------------------------------------------------------------------------------------------------------------ |
| **Significance**         | General (non-symmetric) matrices                                                                                         |
| **Precision Dependency** | ✅ HIGH - More sensitive than symmetric                                                                                   |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test condition of eigenvector system<br/>3. Use GEBAL for scaling<br/>4. Measure backward error |  | A V - V Λ |  |  |
| **Phase 0 Day 2 Target** | ⏳ Phase 1                                                                                                                |
| **Phase 0 Output**       | Wrapper template                                                                                                         |

### GEBAL / GEBAK - Balancing (⭐ **PRIORITY 15**)

| Property                 | Value                                                                            |
| ------------------------ | -------------------------------------------------------------------------------- |
| **Significance**         | Scaling for improved numerical properties                                        |
| **Precision Dependency** | ⚠️ MEDIUM - Helps but not always needed                                           |
| **Tier 1 Tasks**         | 1. Create wrappers<br/>2. Test impact on ill-scaled matrices<br/>3. Link to GEEV |
| **Phase 0 Day 2 Target** | ⬜ Phase 1                                                                        |
| **Phase 0 Output**       | Placeholder                                                                      |

### SYEVD / GEEVD - Divide-and-Conquer (⭐ **PRIORITY 16**)

| Property                 | Value                                                                                       |
| ------------------------ | ------------------------------------------------------------------------------------------- |
| **Significance**         | Faster eigensolvers with good numerical properties                                          |
| **Precision Dependency** | ✅ MEDIUM-HIGH - Different algorithm                                                         |
| **Tier 1 Tasks**         | 1. Create wrappers<br/>2. Compare vs standard SYEV/GEEV<br/>3. Benchmark: speed vs accuracy |
| **Phase 0 Day 2 Target** | ⏳ Phase 1                                                                                   |
| **Phase 0 Output**       | Placeholder                                                                                 |

---

## Tier 1D: SVD Operations (4 operations)

Singular value decomposition and related operations.

### GESVD - Singular Value Decomposition (⭐ **PRIORITY 17**)

| Property                 | Value                                                                                                                                                                         |
| ------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Significance**         | Fundamental decomposition for rank, pseudoinverse, etc.                                                                                                                       |
| **LAPACK File**          | `src/lapack/computational/dgesvd.c` (23 lines - likely dispatcher)                                                                                                            |
| **Precision Dependency** | ✅ HIGH - Singular vector accuracy depends on separation                                                                                                                       |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test on rank-deficient matrices<br/>3. Validate left/right singular vector orthogonality<br/>4. Test singular value accuracy (especially small ones) |
| **Phase 0 Day 2 Target** | ⏳ MAYBE - High priority but complex                                                                                                                                           |
| **Dependencies**         | GEBRD (bidiagonal reduction)                                                                                                                                                  |
| **Test Case**            | Low-rank matrix (rank 5, 100×100) → compare σ_6 accuracy                                                                                                                      |
| **Phase 0 Output**       | Wrapper + singular value separation test                                                                                                                                      |

### GESDD - Divide-and-Conquer SVD (⭐ **PRIORITY 18**)

| Property                 | Value                                                                                      |
| ------------------------ | ------------------------------------------------------------------------------------------ |
| **Significance**         | Faster SVD algorithm                                                                       |
| **Precision Dependency** | ✅ MEDIUM-HIGH - Different error propagation                                                |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Compare vs GESVD<br/>3. Test accuracy on ill-conditioned matrices |
| **Phase 0 Day 2 Target** | ⏳ With GESVD                                                                               |
| **Phase 0 Output**       | Wrapper with comparative test                                                              |

### GEBRD - Bidiagonal Reduction (⭐ **PRIORITY 19**)

| Property                 | Value                                                                                              |
| ------------------------ | -------------------------------------------------------------------------------------------------- |
| **Significance**         | Phase 1 of SVD: reduce to bidiagonal form                                                          |
| **Precision Dependency** | ⚠️ MEDIUM - Householder reduction                                                                   |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test bidiagonal structure<br/>3. Validate preservation of singular values |
| **Phase 0 Day 2 Target** | ⬜ Phase 1                                                                                          |
| **Phase 0 Output**       | Placeholder                                                                                        |

### BDSQR - Bidiagonal SVD (⭐ **PRIORITY 20**)

| Property                 | Value                                                          |
| ------------------------ | -------------------------------------------------------------- |
| **Significance**         | Phase 2 of SVD: solve bidiagonal                               |
| **Precision Dependency** | ✅ MEDIUM - QR iteration sensitive to deflation                 |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Test convergence<br/>3. Link to GEBRD |
| **Phase 0 Day 2 Target** | ⬜ Phase 1                                                      |
| **Phase 0 Output**       | Placeholder                                                    |

---

## Tier 1E: Refinement & Stability (2 operations)

Iterative refinement for improved accuracy.

### GERFS - Refinement for General Systems (⭐ **PRIORITY 21**)

| Property                 | Value                                                                                                                                               |
| ------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Significance**         | Iterative refinement: improves solution via residual correction                                                                                     |
| **LAPACK File**          | `src/lapack/computational/dgerfs.c` (55 lines)                                                                                                      |
| **Precision Dependency** | ✅ VERY HIGH - Uses **higher precision residuals** for refinement signal                                                                             |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Compute residuals in higher precision<br/>3. Measure convergence vs iteration count<br/>4. Test on ill-conditioned systems |
| **Phase 0 Day 2 Target** | ⏳ MAYBE - Critical but complex implementation                                                                                                       |
| **Dependencies**         | GETRF, GETRS                                                                                                                                        |
| **Key Insight**          | **This operation REQUIRES mixed precision**: LU factors in FP64, residuals in FP128 or MPFR                                                         |
| **Phase 0 Output**       | Wrapper with mixed-precision residual support                                                                                                       |

**Strategic Note**: GERFS is PERFECT for demonstrating mixed-precision approach!

### SYRFS - Refinement for Symmetric Systems (⭐ **PRIORITY 22**)

| Property                 | Value                                                                                                   |
| ------------------------ | ------------------------------------------------------------------------------------------------------- |
| **Significance**         | Iterative refinement for SPD systems                                                                    |
| **LAPACK File**          | `src/lapack/computational/dsyrfs.c` (137 lines)                                                         |
| **Precision Dependency** | ✅ VERY HIGH - Same as GERFS                                                                             |
| **Tier 1 Tasks**         | 1. Create wrapper<br/>2. Link to POTRF precision context<br/>3. Test convergence on ill-conditioned SPD |
| **Phase 0 Day 2 Target** | ⏳ With GERFS if time permits                                                                            |
| **Phase 0 Output**       | Wrapper with mixed-precision support                                                                    |

---

## Phase 0 Day 2 Priority Matrix

### By Difficulty & Impact

| Priority | Operation   | Difficulty | Impact                 | Est. Time | Status         |
| -------- | ----------- | ---------- | ---------------------- | --------- | -------------- |
| 🥇 **1**  | GESV        | Easy       | Critical               | 30 min    | ⏳ Must do      |
| 🥇 **2**  | GECON       | Easy       | Critical               | 20 min    | ⏳ Must do      |
| 🥈 **3**  | GETRF+GETRS | Medium     | Critical               | 60 min    | ⏳ Should do    |
| 🥈 **4**  | POTRF+POTRS | Medium     | Important              | 50 min    | ⏳ Should do    |
| 🥉 **5**  | GEQRF+ORGQR | Medium     | Important              | 60 min    | ⏳ Could do     |
| 🥉 **6**  | GERFS       | Hard       | High (mixed prec demo) | 90 min    | ⏳ Stretch goal |
| 🥉 **7**  | SYEV        | Hard       | Important              | 90 min    | ⏳ Phase 1      |
| 🥉 **8**  | GESVD       | Hard       | Important              | 120 min   | ⏳ Phase 1      |

### Recommended Phase 0 Day 2 Focus (4 hours = 240 min)

**Core Focus** (110 minutes):
- ✅ GESV wrapper (30 min)
- ✅ GECON wrapper (20 min)
- ✅ GETRF+GETRS wrappers (60 min)

**Extended Coverage** (90+ minutes):
- ⏳ POTRF+POTRS wrappers (50 min)
- ⏳ Start documentation for GEQRF (40 min)
- ⏳ GERFS planning/stubbing (50 min - for Phase 1)

**Defer to Phase 1**:
- GEQRF full implementation
- SYEV/HEEV/GEEV eigensolvers
- GESVD/GESDD
- GTSV tridiagonal
- Advanced refinement operations

---

## Implementation Template

### For Each Tier 1 Operation

```c
// File: src/precision/lapack_dispatch.c

// Step 1: Header & dependencies
#include "precision_dispatch.h"
#include "../lapack/lapack_interface.h"

// Step 2: IEEE 64 dispatcher
fb_status_t fb_lapack_OPERATION_ieee64(
    int arg1, int arg2, double* matrix, int lda, int* ipiv
) {
    // Call original Fortran/C LAPACK routine
    int info = 0;
    OPERATION_(&arg1, &arg2, matrix, &lda, ipiv, &info);
    return (info == 0) ? FB_STATUS_SUCCESS : FB_STATUS_LAPACK_ERROR;
}

// Step 3: MPFR dispatcher (stub for Phase 0 Day 2)
fb_status_t fb_lapack_OPERATION_mpfr(
    const fb_precision_context_t* ctx,
    int arg1, int arg2, void* matrix, int lda, int* ipiv
) {
    // Phase 1: Implement actual MPFR version
    // Phase 0 Day 2: Return NOT_SUPPORTED or delegate
    return FB_STATUS_PRECISION_NOT_SUPPORTED;
}

// Step 4: Auto-dispatch wrapper
fb_status_t fb_lapack_OPERATION(
    const fb_precision_context_t* ctx,
    int arg1, int arg2, void* matrix, int lda, int* ipiv
) {
    switch (ctx->precision) {
        case FB_PREC_DOUBLE:
            return fb_lapack_OPERATION_ieee64(arg1, arg2, (double*)matrix, lda, ipiv);
        case FB_PREC_MPFR:
            return fb_lapack_OPERATION_mpfr(ctx, arg1, arg2, matrix, lda, ipiv);
        default:
            return FB_STATUS_PRECISION_NOT_SUPPORTED;
    }
}
```

### Test Template

```c
// File: tests/test_lapack_OPERATION_precision.c

#include "test_framework.h"
#include "lapack_dispatch.h"

TEST(LapackPrecision, OPERATION_RandomMatrix) {
    // Create random test matrix
    int n = 100;
    double* A_ieee = create_random_matrix(n, n);
    
    // Solve with IEEE 754
    double* x_ieee = solve_OPERATION(A_ieee, n);
    
    // Measure accuracy
    double residual = compute_residual(A_ieee, x_ieee, n);
    EXPECT_LT(residual, 1e-10);  // IEEE 754 baseline
}

TEST(LapackPrecision, OPERATION_HilbertMatrix) {
    // Hilbert matrix: κ ~ 10^13 for n=20
    int n = 20;
    double* A_hilbert = create_hilbert_matrix(n);
    
    // IEEE 754 will fail
    double* x_ieee = solve_OPERATION(A_hilbert, n);
    double residual_ieee = compute_residual(A_hilbert, x_ieee, n);
    EXPECT_GT(residual_ieee, 1e-6);  // Large error expected!
    
    // MPFR should do better
    void* x_mpfr = solve_OPERATION_mpfr(A_hilbert, n, 256);  // 256-bit
    double residual_mpfr = compute_residual_mpfr(A_hilbert, x_mpfr, n);
    EXPECT_LT(residual_mpfr, 1e-20);  // Much better!
    
    // Document improvement factor
    printf("Hilbert n=20: IEEE residual=%.2e, MPFR=%.2e (%.0e× improvement)\n",
           residual_ieee, residual_mpfr, residual_ieee / residual_mpfr);
}
```

---

## Build System Integration

### CMakeLists.txt Updates

```cmake
# Phase 0 Day 2: Add LAPACK precision dispatch
add_library(lapack_precision_dispatch
    src/precision/lapack_dispatch.c
)
target_link_libraries(lapack_precision_dispatch
    precision_dispatch
    lapack_reference
    gmp
    mpfr
)

# Add precision tests
add_executable(test_lapack_precision_gesv
    tests/test_lapack_gesv_precision.c
)
target_link_libraries(test_lapack_precision_gesv
    lapack_precision_dispatch
    test_framework
)

add_test(NAME LapackPrecisionGESV COMMAND test_lapack_precision_gesv)
```

---

## Phase 0 Day 2 Success Criteria

✅ **Phase 0 Day 2 Complete When**:
1. [ ] GESV wrapper implemented + passes IEEE 754 tests
2. [ ] GECON wrapper implemented + drives precision selection
3. [ ] GETRF+GETRS wrappers implemented + tested
4. [ ] At least one precision comparison test shows improvement
5. [ ] Build system integrated + all tests passing
6. [ ] Documentation updated with results

⚠️ **Acceptable Partial Completion**:
- If 3-4 operations fully wrapped (GESV, GECON, GETRF/GETRS)
- Sufficient for Phase 1 continuation

---

## Handoff to Phase 1

After Phase 0 Day 2, Phase 1 will:
1. Complete remaining 15-18 Tier 1 operations
2. Implement MPFR versions for core operations
3. Optimize MPFR performance
4. Create comprehensive benchmark suite
5. Integrate with faster-blaster backends

---

**Last Updated**: February 1, 2026  
**Next Review**: After Phase 0 Day 2 Completion

