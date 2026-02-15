# Unified Calling Convention Pattern for BLAS/LAPACK Operations

## Philosophy

**Single Implementation Strategy**: Implement ONE calling convention per operation (either CBLAS or Fortran), then provide a zero-cost wrapper for the other convention.

This ensures:
- ✅ No code duplication
- ✅ No inconsistencies between conventions
- ✅ Automatic correctness (both conventions always use same algorithm)
- ✅ Easy maintenance
- ✅ Extensibility

---

## Decision Matrix

### For Each Operation, Choose BASE Implementation:

| Choose | If... | Reason |
|--------|-------|--------|
| **CBLAS** | Parameters include non-scalar types (enums, strings) | Natural fit for C |
| **CBLAS** | Output parameters needed | avoids reference semantics |
| **Fortran** | Many scalar-only parameters | Simpler signature |
| **Fortran** | Historical BLAS/LAPACK convention preferred | Standards alignment |

---

## Pattern 1: CBLAS as Base Implementation

### File Structure

```c
/**
 * @file sgemv.c
 * @brief SGEMV - Single precision general matrix-vector multiply
 */

#include <blas_reference.h>

// ============================================================================
// PRIMARY IMPLEMENTATION: CBLAS Calling Convention
// ============================================================================

/**
 * CBLAS-style: Scalar input parameters, direct output
 * This is the PRIMARY implementation
 */
void sgemv_cblas(
    CBLAS_TRANSPOSE trans,
    int m, int n,
    float alpha,
    const float *A, int lda,
    const float *x, int incx,
    float beta,
    float *y, int incy
) {
    /* Implementation code */
}

// ============================================================================
// SECONDARY INTERFACE: Fortran Calling Convention (wrapper)
// ============================================================================

/**
 * Fortran-style wrapper: All parameters by reference
 * Maps to CBLAS implementation above
 */
void sgemv_(
    char *trans,     // reference to 'N', 'T', 'C'
    int *m,
    int *n,
    float *alpha,
    float *A,
    int *lda,
    float *x,
    int *incx,
    float *beta,
    float *y,
    int *incy
) {
    if (!trans || !m || !n || !alpha || !A || !lda || !x || !incx || !beta || !y || !incy)
        return;
    
    // Translate Fortran char to CBLAS enum
    CBLAS_TRANSPOSE t = (*trans == 'N' || *trans == 'n') ? CblasNoTrans :
                        (*trans == 'T' || *trans == 't') ? CblasTrans :
                        CblasConjTrans;
    
    // Call primary implementation
    sgemv_cblas(t, *m, *n, *alpha, A, *lda, x, *incx, *beta, y, *incy);
}
```

### Header File

```c
// In include/blas_reference.h

// Primary interface (CBLAS convention)
void sgemv_cblas(CBLAS_TRANSPOSE trans, int m, int n, float alpha,
                 const float *A, int lda, const float *x, int incx,
                 float beta, float *y, int incy);

// Secondary interface (Fortran alias)
void sgemv_(char *trans, int *m, int *n, float *alpha, float *A, int *lda,
            float *x, int *incx, float *beta, float *y, int *incy);

// Inline reference for backward compatibility
static inline void sgemv_ref(char trans, int m, int n, float alpha,
                             const float *A, int lda, const float *x, int incx,
                             float beta, float *y, int incy) {
    CBLAS_TRANSPOSE t = (trans == 'N') ? CblasNoTrans :
                        (trans == 'T') ? CblasTrans : CblasConjTrans;
    sgemv_cblas(t, m, n, alpha, A, lda, x, incx, beta, y, incy);
}
```

---

## Pattern 2: Fortran as Base Implementation

### File Structure

```c
/**
 * @file ssymv.c
 * @brief SSYMV - Single precision symmetric matrix-vector multiply
 */

#include <blas_reference.h>

// ============================================================================
// PRIMARY IMPLEMENTATION: Fortran Calling Convention
// ============================================================================

/**
 * Fortran-style: All parameters by reference
 * This is the PRIMARY implementation
 */
void ssymv_(char *uplo, int *n, float *alpha, const float *A, int *lda,
            const float *x, int *incx, float *beta, float *y, int *incy) {
    if (!uplo || !n || !alpha || !A || !lda || !x || !incx || !beta || !y || !incy)
        return;
    
    /* Implementation code */
}

// ============================================================================
// SECONDARY INTERFACE: CBLAS Calling Convention (wrapper)
// ============================================================================

/**
 * CBLAS-style wrapper: Scalar parameters
 * Maps to Fortran implementation above
 */
void ssymv_cblas(
    CBLAS_UPLO uplo,
    int n,
    float alpha,
    const float *A, int lda,
    const float *x, int incx,
    float beta,
    float *y, int incy
) {
    char u = (uplo == CblasUpper) ? 'U' : 'L';
    
    // Call primary implementation via reference passing
    ssymv_(&u, &n, &alpha, A, &lda, x, &incx, &beta, y, &incy);
}
```

### Header File

```c
// In include/blas_reference.h

// Primary interface (Fortran convention)
void ssymv_(char *uplo, int *n, float *alpha, const float *A, int *lda,
            const float *x, int *incx, float *beta, float *y, int *incy);

// Secondary interface (CBLAS alias)
void ssymv_cblas(CBLAS_UPLO uplo, int n, float alpha, const float *A, int lda,
                 const float *x, int incx, float beta, float *y, int incy);

// Inline reference for backward compatibility
static inline void ssymv_ref(char uplo, int n, float alpha, const float *A, int lda,
                             const float *x, int incx, float beta, float *y, int incy) {
    ssymv_(&uplo, &n, &alpha, A, &lda, x, &incx, &beta, y, &incy);
}
```

---

## C23 Enhancements to Apply

### 1. Use `_Bool` for Integer-Like Booleans
```c
// Old
int is_lower = (uplo == 'L');

// New (C23)
_Bool is_lower = (uplo == 'L');
```

### 2. Use Generic Lambdas for Min/Max
```c
// Old
#define MIN(a, b) ((a) < (b) ? (a) : (b))
#define MAX(a, b) ((a) > (b) ? (a) : (b))

// New (C23 compund literals + typeof)
#define MIN(a, b) _Generic((a) + (b), float: fminf, double: fmin, default: fmin)((a), (b))
```

### 3. Use `typeof` for Type Safety
```c
// Old
void scale_array(float *arr, int n, float scale) { ... }
void scale_array_d(double *arr, int n, double scale) { ... }

// New (C23)
#define SCALE_ARRAY(arr, n, scale) \
    _Generic((scale), \
        float: scale_array, \
        double: scale_array_d \
    )(arr, n, scale)
```

### 4. Use Attributes for Optimization
```c
// Mark linear algebra kernels as pure (no side effects)
__attribute__((pure))
float dot_product(const float *x, const float *y, int n) {
    float sum = 0.0F;
    for (int i = 0; i < n; i++)
        sum += x[i] * y[i];
    return sum;
}
```

### 5. Use Designated Initializers
```c
// Old
struct blas_config cfg = {0.0F, 1, CblasNoTrans, 512};

// New (C23)
struct blas_config cfg = {
    .tolerance = 1e-6F,
    .max_iterations = 1000,
    .trans = CblasNoTrans,
    .block_size = 512
};
```

---

## Testing Pattern

Each operation **must** have tests for BOTH calling conventions:

```c
// tests/test_sgemv.c

#include <math.h>

// Test CBLAS convention
static int test_sgemv_cblas(void) {
    /* Test using CBLAS calling convention */
    float A[6] = {1, 2, 3, 4, 5, 6};
    float x[2] = {1, 2};
    float y[3] = {0, 0, 0};
    
    sgemv_cblas(CblasNoTrans, 3, 2, 1.0F, A, 3, x, 1, 0.0F, y, 1);
    
    assert(fabsf(y[0] - 5.0F) < 1e-5F);
    return 1;
}

// Test Fortran convention
static int test_sgemv_fortran(void) {
    /* Test using Fortran calling convention */
    float A[6] = {1, 2, 3, 4, 5, 6};
    float x[2] = {1, 2};
    float y[3] = {0, 0, 0};
    
    char trans = 'N';
    int m = 3, n = 2, incx = 1, incy = 1, lda = 3;
    float alpha = 1.0F, beta = 0.0F;
    
    sgemv_(&trans, &m, &n, &alpha, A, &lda, x, &incx, &beta, y, &incy);
    
    assert(fabsf(y[0] - 5.0F) < 1e-5F);
    return 1;
}

// Test equivalence
static int test_sgemv_equivalence(void) {
    /* Ensure both calling conventions produce identical results */
    float A[6] = {1, 2, 3, 4, 5, 6};
    float x[2] = {1, 2};
    float y_cblas[3] = {0, 0, 0};
    float y_fortran[3] = {0, 0, 0};
    
    // CBLAS
    sgemv_cblas(CblasNoTrans, 3, 2, 1.0F, A, 3, x, 1, 0.0F, y_cblas, 1);
    
    // Fortran
    char trans = 'N';
    int m = 3, n = 2, incx = 1, incy = 1, lda = 3;
    float alpha = 1.0F, beta = 0.0F;
    sgemv_(&trans, &m, &n, &alpha, A, &lda, x, &incx, &beta, y_fortran, &incy);
    
    // Compare
    for (int i = 0; i < 3; i++)
        assert(fabsf(y_cblas[i] - y_fortran[i]) < 1e-6F);
    
    return 1;
}
```

---

## Workflow for Standardizing Operations

For each operation:

1. **Determine Base Convention**: Choose CBLAS or Fortran as PRIMARY
2. **Implement**: Write the primary implementation
3. **Add Wrapper**: Create zero-cost wrapper for secondary convention
4. **Add C23 Enhancements**: Apply modern C features where beneficial
5. **Write Tests**: Create tests for BOTH conventions + equivalence test
6. **Verify**: Ensure tests pass
7. **Commit**: Git commit with operation name

### Commit Template

```
standardize: <OP> (<PRECISION>) - <CONVENTION> as primary

[Brief description of operation]

Changes:
- Implemented as <PRIMARY> convention
- Added <SECONDARY> wrapper
- C23 enhancements: [list applied]
- Tests: CBLAS convention, Fortran convention, equivalence test

All tests passing: <CBLAS>/<FORTRAN>/<EQUIV>: ✓
Backward compatible: Yes
```

Example:
```
standardize: SGEMV - CBLAS as primary

Single precision general matrix-vector multiply (y := A*x)

Changes:
- Implemented as CBLAS convention (scalar parameters)
- Added Fortran wrapper mapping char/references
- C23: __attribute__((pure)) for kern identity, _Bool for flags
- Tests: 3 test functions (CBLAS, Fortran, equivalence)

All tests passing: CBLAS ✓ / FORTRAN ✓ / EQUIV ✓
Backward compatible: Yes (sgemv_ref also available)
```

---

## Quick Reference: Parameter Mapping

### TRANSPOSE
```c
// CBLAS                          // Fortran
CblasNoTrans    (enum 111)    <->  'N' or 'n'
CblasTrans      (enum 112)    <->  'T' or 't'
CblasConjTrans  (enum 113)    <->  'C' or 'c'
```

### UPLO (Upper/Lower)
```c
// CBLAS                          // Fortran
CblasUpper      (enum 121)    <->  'U' or 'u'
CblasLower      (enum 122)    <->  'L' or 'l'
```

### SIDE (Left/Right)
```c
// CBLAS                          // Fortran
CblasLeft       (enum 141)    <->  'L' or 'l'
CblasRight      (enum 142)    <->  'R' or 'r'
```

### DIAG (Non-unit/Unit)
```c
// CBLAS                          // Diag
CblasNonUnit    (enum 131)    <->  'N' or 'n'
CblasUnit       (enum 132)    <->  'U' or 'u'
```

---

## Precision Naming Variants

For each base operation, need S/D/C/Z variants:

- **S**: Single precision (float)
- **D**: Double precision (double)
- **C**: Complex single (float _Complex)
- **Z**: Complex double (double _Complex)

Example for GEMV:
- sgemv_, sgemv_cblas, sgemv_ref
- dgemv_, dgemv_cblas, dgemv_ref
- cgemv_, cgemv_cblas, cgemv_ref
- zgemv_, zgemv_cblas, zgemv_ref

---

## Organization Rules

### Per-Operation Files

```
src/blas/level1/
  saxpy.c         (S/D/C/Z all in same file w/ macros)
  scopy.c
  sdot.c
  
src/blas/level2/
  sgemv.c         (S/D/C/Z all in same file w/ macros)
  ssymv.c
  strmv.c
  
src/blas/level3/
  sgemm.c         (S/D/C/Z all in same file w/ macros)
  ssymm.c
  
lapack/drivers/
  sgesv.c         (Linear solver)
  sgesvd.c        (SVD)
```

### Header Organization

```
include/
  blas_reference.h
    - All BLAS interfaces (CBLAS, Fortran, _ref)
    - Enumerations (CBLAS_TRANSPOSE, etc.)
    - Inline wraps for common aliases
    
lapack_reference.h
    - All LAPACK interfaces
    - LAPACK enums
```

---

## Standardization Checklist

- [ ] **Audit**: Check if implemented, what convention(s) exist
- [ ] **Consolidate**: Choose primary convention
- [ ] **Implement**: Write or fix primary implementation
- [ ] **Wrap**: Create zero-cost wrapper for secondary
- [ ] **C23ify**: Apply modern C features
- [ ] **Test**: CBLAS test + Fortran test + equivalence test
- [ ] **Verify**: All tests pass, no regressions
- [ ] **Document**: Add to header with both signatures
- [ ] **Commit**: Git commit with standardization message

---

## Expected Outcome

After completing this exercise:

✅ Every operation has exactly ONE implementation  
✅ Both calling conventions available  
✅ Comprehensive test coverage  
✅ Modern C23 features throughout  
✅ Git history preserves each operation  
✅ No data loss risk (frequent commits)  
✅ Clear patterns for future contributors  

---

## Recovery from Previous Data Loss

This approach prevents future disasters by:

1. **Atomic Commits**: Each operation committed separately
2. **Test-Driven**: Tests committed with implementations
3. **Dual Interface**: No ambiguity about calling convention
4. **Documentation**: Headers explain both interfaces
5. **Aliases**: Multiple names accessible to all users

If data loss occurs again:
- Git history shows exact state of each operation
- Can cherry-pick any operation
- Can reconstruct entire library from commits
- Can identify which operations were lost

