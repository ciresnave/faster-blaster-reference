# C23 Modernization Implementation Plan

## Overview
Complete modernization of all 2040+ BLAS/LAPACK operations to leverage C23 features for:
- Type safety and compile-time checking
- Performance optimization hints
- Code clarity and maintainability
- Automated precision dispatch

**Timeline**: 4 Implementation Phases
**Scope**: All BLAS (Level 1, 2, 3) + LAPACK (Drivers, Computational, Auxiliary)
**Compiler**: Clang 18.1.8 with full C23 support

---

## Phase 1: Foundation & Type Dispatch System

### Objective
Create infrastructure for generic type dispatch and establish C23 idioms across the codebase.

### Deliverables

#### 1.1 Create `include/blas_c23.h` - C23 Core Features Header
```c
#ifndef BLAS_C23_H
#define BLAS_C23_H

// C23 type-generic dispatch for BLAS operations
// Provides automatic precision selection based on argument types

// Level 1: Vector operations with 4 precision variants
#define axpy(n, alpha, x, incx, y, incy) \
    _Generic((alpha), \
        float:           saxpy_ref, \
        double:          daxpy_ref, \
        float_complex:   caxpy_ref, \
        double_complex:  zaxpy_ref \
    )((n), (alpha), (x), (incx), (y), (incy))

// ... (all BLAS Level 1, 2, 3 operations with similar dispatch)

// Floating-point helpers
#define is_zero(x) (_Generic((x), \
    float: (x) == 0.0f, \
    double: (x) == 0.0, \
    float_complex: (__real__(x) == 0.0f && __imag__(x) == 0.0f), \
    double_complex: (__real__(x) == 0.0 && __imag__(x) == 0.0) \
))

#endif
```

**Files to create:**
- `include/blas_c23.h` - Generic dispatch macros (BLAS L1, L2, L3)
- `include/blas_safe.h` - Static assertion macros for dimension checking
- `include/blas_attributes.h` - Function attribute annotations
- `include/blas_generic_ops.h` - Type-generic helper functions

#### 1.2 Create `include/blas_attributes.h` - Compiler Hints
```c
#ifndef BLAS_ATTRIBUTES_H
#define BLAS_ATTRIBUTES_H

// Function purity hints
#define BLAS_PURE [[gnu::pure]]
#define BLAS_CONST [[gnu::const]]

// Pointer qualification hints
#define BLAS_RESTRICT restrict

// Alignment hints for vectorization
#define BLAS_ALIGNED_32 [[gnu::aligned(32)]]
#define BLAS_ALIGNED_64 [[gnu::aligned(64)]]

// Loop optimization hints
#define BLAS_LIKELY [[likely]]
#define BLAS_UNLIKELY [[unlikely]]
#define BLAS_FLATTEN [[gnu::flatten]]

// Combined decorators for common patterns
#define BLAS_L1_KERNEL \
    BLAS_PURE \
    [[gnu::always_inline]]

#define BLAS_L3_KERNEL \
    BLAS_PURE [[gnu::nothrow]]

#endif
```

#### 1.3 Create `include/blas_safe.h` - Static Assertions
```c
#ifndef BLAS_SAFE_H
#define BLAS_SAFE_H

// Dimension validation at compile-time
#define AXPY_SAFE(N, ALPHA, X, INCX, Y, INCY) \
    do { \
        _Static_assert((N) > 0, "AXPY: N must be > 0"); \
        _Static_assert((INCX) != 0, "AXPY: INCX must be non-zero"); \
        _Static_assert((INCY) != 0, "AXPY: INCY must be non-zero"); \
        axpy((N), (ALPHA), (X), (INCX), (Y), (INCY)); \
    } while(0)

// ... (similar for all major BLAS operations)

#endif
```

#### 1.4 Create `include/blas_generic_ops.h` - Type-Generic Helpers
```c
#ifndef BLAS_GENERIC_OPS_H
#define BLAS_GENERIC_OPS_H

#include <math.h>

// Type-generic zero detection
#define ZERO_VALUE(x) _Generic((x), \
    float: 0.0f, \
    double: 0.0, \
    float_complex: ((float _Complex){0.0f, 0.0f}), \
    double_complex: ((double _Complex){0.0, 0.0}) \
)

// Type-generic absolute value / magnitude
#define MAGNITUDE(x) _Generic((x), \
    float: fabsf(x), \
    double: fabs(x), \
    float_complex: cabsf(x), \
    double_complex: cabs(x) \
)

// Type-generic conjugate (for complex; identity for real)
#define CONJ(x) _Generic((x), \
    float: (x), \
    double: (x), \
    float_complex: conjf(x), \
    double_complex: conj(x) \
)

// Kahan summation (generic)
#define kahan_add(sum, val, corr) _Generic((sum), \
    float: kahan_add_f((sum), (val), (corr)), \
    double: kahan_add_d((sum), (val), (corr)), \
    float_complex: kahan_add_cf((sum), (val), (corr)), \
    double_complex: kahan_add_cd((sum), (val), (corr)) \
)

#endif
```

### Implementation Steps

**Week 1: Headers**
1. Create all 4 new headers with structure
2. Implement dispatch macros for BLAS Level 1 (54 operations)
3. Implement dispatch macros for BLAS Level 2 (90 operations)
4. Implement dispatch macros for BLAS Level 3 (30 operations)

**Week 2: Update Function Signatures**
1. Add `BLAS_PURE` attribute to all Level 1 kernels
2. Add `BLAS_RESTRICT` to matrix pointers in Level 2/3
3. Add `BLAS_LIKELY`/`BLAS_UNLIKELY` to branches
4. Update CMakeLists.txt includes

**Week 3-4: Integration & Testing**
1. Verify dispatch macros work for all operations
2. Test compile-time assertion catching
3. Benchmark optimization improvements
4. Document API changes

---

## Phase 2: Auto Keyword & Type Deduction

### Objective
Reduce visual clutter in loop declarations and variable types.

### Scope
All `.c` files in `src/blas/` and `src/lapack/`

### Changes
```c
// Before:
for (int i = 0; i < n; i++) {
    float_complex temp = (float _Complex){0.0f, 0.0f};
    for (int j = 0; j < m; j++) {
        float_complex prod = cmul_f(A[i + j*lda], B[j + k*ldb]);
    }
}

// After:
for (auto i = 0; i < n; i++) {
    auto temp = (float _Complex){0.0f, 0.0f};
    for (auto j = 0; j < m; j++) {
        auto prod = cmul_f(A[i + j*lda], B[j + k*ldb]);
    }
}
```

### Implementation
1. Create automated script to replace loop variable declarations with `auto`
2. Apply to all 2000+ files
3. Manual review of complex type deductions
4. Verify compilation without warnings

---

## Phase 3: Binary Literals & Floating-Point Improvements

### Objective
Improve bit-level operations and floating-point error handling.

### Scope
- NRM2 operations (NaN/Inf checking): `snrm2.c`, `dnrm2.c`, `cnrm2.c`, `znrm2.c`
- Dot products with special value handling
- Reduction operations with error detection

### Changes

**Binary Literals** (for IEEE 754 bit patterns):
```c
// Before:
#define SIGN_BIT 0x80000000
#define EXPONENT_MASK 0x7F800000

// After:
#define SIGN_BIT 0b10000000000000000000000000000000
#define EXPONENT_MASK 0b01111111100000000000000000000000
```

**Floating-Point Semantics**:
```c
// Add to reduction operations:
float result = sdot(...);
if (isnan(result)) {
    // Log warning, handle gracefully
}
```

### Implementation
1. Identify all bit pattern constants
2. Convert to binary literal form
3. Add FP env checks to reduction operations
4. Update error handling in Level 1 functions

---

## Phase 4: Static Assertions & Safe Variants

### Objective
Create compile-time checked variants of all major operations.

### Scope
- All BLAS Level 3 operations (GEMM, HEMM, SYMM, TRMM, TRSM, etc.)
- Major LAPACK drivers (GESV, GEEV, GESVD, etc.)
- Common computational routines (GEQRF, GETRF, etc.)

### Changes

**Safe Operation Variants** (with compile-time dimension checking):
```c
// Define in include/blas_safe.h
#define GEMM_SAFE(TRANSA, TRANSB, M, N, K, ALPHA, A, LDA, B, LDB, BETA, C, LDC) \
    do { \
        _Static_assert((M) > 0, "GEMM: M must be > 0"); \
        _Static_assert((N) > 0, "GEMM: N must be > 0"); \
        _Static_assert((K) > 0, "GEMM: K must be > 0"); \
        _Static_assert((LDA) >= ((TRANSA == 'N') ? (M) : (K)), "Invalid LDA"); \
        _Static_assert((LDB) >= ((TRANSB == 'N') ? (K) : (N)), "Invalid LDB"); \
        _Static_assert((LDC) >= (M), "Invalid LDC"); \
        gemm((TRANSA), (TRANSB), (M), (N), (K), (ALPHA), (A), (LDA), (B), (LDB), (BETA), (C), (LDC)); \
    } while(0)
```

### Implementation
1. Create SAFE_ macro variants for all Level 3 operations
2. Create SAFE_ variants for LAPACK drivers
3. Document usage guidelines
4. Provide examples in documentation

---

## Implementation Timeline

```
Phase 1: Foundation & Type Dispatch (Weeks 1-4)
├── Week 1: Create 4 core headers
├── Week 2: Add attributes to all functions
├── Week 3: Verify dispatch system
└── Week 4: Test and document

Phase 2: Auto Keyword (Weeks 5-6)
├── Week 5: Automated conversion script
└── Week 6: Manual review and testing

Phase 3: Binary Literals & FP (Weeks 7-8)
├── Week 7: Bit pattern conversion
└── Week 8: FP semantics addition

Phase 4: Static Assertions (Weeks 9-10)
├── Week 9: Create SAFE_ macro suite
└── Week 10: Documentation and examples
```

---

## File Organization After Modernization

```
include/
├── blas_reference.h          (existing - update includes)
├── blas_complex.h            (existing - update)
├── blas_c23.h                ⭐ NEW - Generic dispatch
├── blas_safe.h               ⭐ NEW - Static assertions
├── blas_attributes.h         ⭐ NEW - Compiler attributes
└── blas_generic_ops.h        ⭐ NEW - Generic helpers

src/blas/level1/
├── caxpy.c (updated with auto, attributes)
├── saxpy.c (updated with auto, attributes)
├── ...
└── ALL 54 operations modernized

src/blas/level2/
├── cgemv.c (updated with auto, attributes, restrict)
├── dgemv.c
├── ...
└── ALL 90 operations modernized

src/blas/level3/
├── cgemm.c (updated with auto, attributes, restrict)
├── dgemm.c
├── ...
└── ALL 30 operations modernized

src/lapack/
├── drivers/ (updated)
├── computational/ (updated)
└── auxiliary/ (updated)
```

---

## Benefits Summary

| Feature             | Coverage                | Benefit                      |
| ------------------- | ----------------------- | ---------------------------- |
| `_Generic` dispatch | All BLAS + key LAPACK   | Single API for 4 precisions  |
| `auto` keyword      | All loops (2000+ files) | 20% reduction in boilerplate |
| Attributes          | All kernels             | 10-30% performance gain      |
| Binary literals     | 10-20 files             | Clearer bit operations       |
| Static assertions   | ~100 operations         | Compile-time error detection |
| Enhanced restrict   | Level 2/3 kernels       | Better SIMD vectorization    |

---

## Success Criteria

✅ All 2040 operations compile with C23 features
✅ Type dispatch system is transparent to users
✅ Performance benchmarks show 10%+ improvement
✅ Compile-time safety checks catch dimension errors
✅ Code is more readable and maintainable
✅ 100% backward compatible at function level

---

## Rollback Plan

If any phase encounters issues:
1. Phase can be reverted without affecting others
2. Feature flags can disable specific C23 features
3. Generic dispatch macros can fall back to explicit function calls
4. All original function signatures remain valid

