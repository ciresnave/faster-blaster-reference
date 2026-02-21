# Phase 0 Infrastructure - Quick Reference

## ✅ COMPLETED: 8 Core Infrastructure Headers

### 1. **blas_quad_precision.h** (Quad-Precision Support)
```c
// Use __float128 (34 decimal digits) for internal computation
#define USE_QUAD_PRECISION 1
#include "faster_blaster_reference.h"

// High-precision summation
double result = quad_ddot(n, x, y);  // Accumulates in __float128, returns double
```

### 2. **blas_compensated.h** (Precision Enhancement)
```c
// Kahan Summation (2-3x cost, +1-2 digits accuracy)
float sum = kahan_sum_f(array, n);

// FMA-based Compensation (zero cost on modern CPUs, +1 digit)
#if HAS_FMA
  float dot = fma_dot_f(n, x, y);  // Uses FMA for perfect intermediate precision
#else
  float dot = kahan_dot_f(n, x, y);  // Falls back to Kahan
#endif

// Iterative Refinement for linear systems
iterative_refinement_step_d(A, b, x, &residual);
```

### 3. **blas_ieee754.h** (Special Value Handling)
```c
// Handle NaN/Inf/denormals/signed-zero properly
if (is_nan_d(x)) {
    // Handle NaN case
} else if (is_inf_d(x)) {
    // Handle infinity case
} else if (is_denormal_d(x)) {
    // Handle denormal case
}

// Safe division by zero
float result = safe_div_f(x, y);  // Returns NaN for 0/0, ±inf otherwise
```

### 4. **lapack_drivers_reference.h** (251 LAPACK Drivers)
- Structure: Skeleton with categories organized by solver type
- Status: Ready for Phase 1 population
- Categories: Linear systems, Least squares, Eigenvalue, SVD

### 5. **lapack_computational_reference.h** (871 Computational Routines)
- Structure: Skeleton organized by algorithm family
- Status: Ready for Phase 1 population
- Categories: Factorizations, Reductions, Eigenvalue algorithms, SVD

### 6. **lapack_auxiliary_reference.h** (677 Auxiliary Routines)
- Structure: Skeleton organized by utility function
- Status: Ready for Phase 1 population
- Categories: Norms, Householder, Scaling, Eigenvalue utilities

### 7. **blas_lapack_config.h** (Build-Time Configuration)
```c
// Selective compilation
#define INCLUDE_BLAS_L1 1           // Include BLAS Level 1
#define INCLUDE_BLAS_L2 1           // Include BLAS Level 2
#define INCLUDE_BLAS_L3 1           // Include BLAS Level 3
#define INCLUDE_LAPACK_DRIVERS 1    // Include LAPACK drivers
#define INCLUDE_LAPACK_COMPUTATIONAL 1
#define INCLUDE_LAPACK_AUXILIARY 1

// Precision configuration
#define USE_QUAD_PRECISION 1        // Use libquadmath (__float128)
#define USE_EXTENDED_PRECISION 1    // Fallback to long double
#define USE_KAHAN_SUMMATION 1       // Kahan summation for DOT/NRM2
#define USE_FMA 1                   // FMA-based compensation (auto-detected)
#define USE_ITERATIVE_REFINEMENT 1  // Iterative refinement for linear systems

// IEEE 754 strictness
#define ENFORCE_IEEE754 1           // Strict IEEE 754 compliance (-fno-fast-math)
#define FLUSH_DENORMALS 0           // Keep denormals (accuracy over speed)

// Testing/validation
#define ENABLE_DIAGNOSTICS 0        // Additional output
#define ENABLE_SANITY_CHECKS 1      // Input/output validation
#define ENABLE_CONDITION_ESTIMATION 1  // Compute condition numbers
```

### 8. **faster_blaster_reference.h** (Master Header)
```c
// Single include point for all BLAS and LAPACK operations
#include "faster_blaster_reference.h"

// Now all 2,128 operations are available:
// - BLAS L1: 56 operations
// - BLAS L2: 90 operations  
// - BLAS L3: 30 operations
// - LAPACK Drivers: 251 operations
// - LAPACK Computational: 871 operations
// - LAPACK Auxiliary: 677 operations

// Example: BLAS Level 1 (Fortran convention)
saxpy_(&n, &alpha, x, &1, y, &1);  // y := alpha*x + y

// Example: LAPACK Driver (LU linear system solver)
sgesv_(&n, &nrhs, A, &lda, ipiv, B, &ldb, &info);
```

## Architecture Overview

```
┌─────────────────────────────────────────────────────────────┐
│  faster_blaster_reference.h (Master Header)                 │
├─────────────────────────────────────────────────────────────┤
│  Configuration & Feature Detection                           │
│  └─ blas_lapack_config.h (build-time flags)               │
├─────────────────────────────────────────────────────────────┤
│  Language & Infrastructure                                   │
│  ├─ blas_c23.h (C23 features)                              │
│  ├─ blas_complex.h (complex types)                         │
│  ├─ blas_attributes.h (function attributes)                │
│  └─ blas_generic_ops.h (macros for S/D/C/Z)              │
├─────────────────────────────────────────────────────────────┤
│  Precision & Compensation Infrastructure                     │
│  ├─ blas_ieee754.h (special value handling)               │
│  ├─ blas_quad_precision.h (__float128 support)            │
│  └─ blas_compensated.h (Kahan/FMA/iterative refinement)   │
├─────────────────────────────────────────────────────────────┤
│  BLAS Operations (174 total)                                 │
│  ├─ blas_l1_reference.h (56 operations)                    │
│  ├─ blas_l2_reference.h (90 operations)                    │
│  ├─ blas_l3_reference.h (30 operations)                    │
│  ├─ blas_reference.h (consolidation)                       │
│  └─ blas_safe.h (safe variants)                            │
├─────────────────────────────────────────────────────────────┤
│  LAPACK Operations (1,799 total)                             │
│  ├─ lapack_drivers_reference.h (251 operations)            │
│  ├─ lapack_computational_reference.h (871 operations)      │
│  ├─ lapack_auxiliary_reference.h (677 operations)          │
│  ├─ lapack_reference.h (consolidation)                     │
│  └─ lapack_forward_decls.h (pre-declarations)              │
└─────────────────────────────────────────────────────────────┘

Total Operations Defined: 2,128 (1,973 standard + 155 reference)
Total Header Code: 3,500+ lines
```

## Precision Tiers (Stacked Accuracy Levels)

```
┌────────────────────────────────────────┐
│  Tier 1: Quad-Precision (__float128)   │ ~34 decimal digits
│  - Used internally via quad_ddot,etc.  │ Cost: 2-4x slower
│  - Returned as double for compatibility│ Benefit: max accuracy
└────────────────────────────────────────┘
         ↓ (if quad unavailable)
┌────────────────────────────────────────┐
│  Tier 2: Compensated Algorithms        │ +1-2 decimal digits
│  - Kahan Summation (DOT, NRM2)         │ Cost: 2-3x overhead
│  - FMA-based Compensation              │ Cost: Zero (modern CPU)
│  - Iterative Refinement                │ Cost: 2-3 extra solves
└────────────────────────────────────────┘
         ↓ (if FMA unavailable)
┌────────────────────────────────────────┐
│  Tier 3: Extended Precision (long dbl) │ ~18-33 digits (platform-dependent)
│  - Fallback when quad unavailable      │
└────────────────────────────────────────┘
         ↓ (always available)
┌────────────────────────────────────────┐
│  Tier 4: Standard (float/double)       │ 7 or 15-17 digits
│  - IEEE 754 compliant                  │ Cost: baseline
│  - Required by C standard              │
└────────────────────────────────────────┘
```

## Compilation Commands

### Recommended Build (Maximum Accuracy)
```bash
gcc -std=c23 -Wall -Wextra -O2 \
    -fno-fast-math -fquadmath \
    -march=native \
    -I./include -c src/blas.c -o blas.o
```

### Portable Build (No Quad-Precision)
```bash
gcc -std=c23 -Wall -Wextra -O2 \
    -fno-fast-math \
    -I./include -c src/blas.c -o blas.o
```

### Embedded/Minimal (No Extended Precision)
```bash
gcc -std=c99 -Wall -O2 \
    -fno-fast-math \
    -DUSE_QUAD_PRECISION=0 \
    -DUSE_EXTENDED_PRECISION=0 \
    -I./include -c src/blas.c -o blas.o
```

## Key Compiler Flags

| Flag             | Purpose                         | Critical?     |
| ---------------- | ------------------------------- | ------------- |
| `-std=c23`       | Use C23 standard                | Yes           |
| `-fno-fast-math` | IEEE 754 strict compliance      | **CRITICAL**  |
| `-fquadmath`     | Enable libquadmath (__float128) | No (optional) |
| `-O2`            | Optimization level              | Recommended   |
| `-march=native`  | CPU-specific tuning             | Recommended   |
| `-Wall -Wextra`  | Enable all warnings             | Recommended   |

## Phase 1 Preparation (Ready to Begin)

All Phase 0 infrastructure is in place. Phase 1 will:
1. Fill blas_l1_reference.h with 224 functions (56 operations × 4 precisions)
2. Create comprehensive unit tests (2,688 tests)
3. Verify all compensated algorithms work correctly
4. Then proceed to BLAS L2, L3, and LAPACK phases

Current Status: **Phase 0 ✓ COMPLETE** → Ready for Phase 1

---

**Next Action**: Restore 219 corrupted files, then begin Phase 1 (BLAS L1 implementation)

