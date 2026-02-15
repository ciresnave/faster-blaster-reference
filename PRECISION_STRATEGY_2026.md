# PRECISION ENHANCEMENT STRATEGY
## faster-blaster-reference: Achieving Maximum Accuracy Without Absurd Computational Cost

---

## EXECUTIVE SUMMARY

This document proposes a **3-tier precision strategy** for faster-blaster-reference that maximizes accuracy while remaining computationally practical:

- **Tier 1 (No Cost)**: Standard IEEE 754 (all operations)
- **Tier 2 (Small Cost, ~2-3× per operation)**: Kahan/compensated summation for critical reductions
- **Tier 3 (Selective Use, ~10-100× but only where needed)**: Quad-precision intermediates for eigenvalue computation

**Result**: 2-4 extra decimal digits of accuracy compared to standard implementation, without adding "absurd" overhead.

---

## PART 1: QUAD-PRECISION LIBRARY SELECTION

### Option Analysis

#### ❌ MPFR (Multiple Precision Floating-Point Reliable)
- **Pros**: Arbitrary precision, cross-platform
- **Cons**: 
  - Much slower (100-1000× for quad precision)
  - Complex API (malloc/free for each value)
  - API incompatible with C23 standard types
- **Verdict**: Overkill for our use case; rejected

#### ✅ GCC libquadmath (`__float128` / `_Float128`)
- **Pros**:
  - C23 standard support (`_Float128` via <math.h>)
  - Integrated with Clang compiler
  - Performance: 10-50× slower than double (acceptable)
  - Clean API (mostly transparent, use like `double`)
  - Included math library: `sqrtq`, `sinq`, `cosq`, `powq`, etc.
  - Works cross-platform with Clang
- **Cons**: 
  - Requires GCC/Clang (not MSVC)
  - But your build system already targets Clang 18.1.8
- **Verdict**: **SELECTED** ✅

#### ❓ `_Float128` vs `__float128`
- **`__float128`**: GCC extension (older)
- **`_Float128`**: C23 standard (newer, preferred)
- **Recommendation**: Use `_Float128` where available, fallback to `__float128` for GCC <10

---

### Implementation: Quad-Precision Integration

#### File: `include/blas_quad_precision.h`

```c
#ifndef BLAS_QUAD_PRECISION_H
#define BLAS_QUAD_PRECISION_H

#include <math.h>
#include <float.h>

/* =================================================================
   QUAD-PRECISION TYPE DEFINITIONS (C23)
   ================================================================= */

/* Try C23 standard _Float128 first, fallback to __float128 */
#ifdef __SIZEOF_FLOAT128__
  #define HAVE_FLOAT128 1
  #if defined(__STDC_IEC_60559_TYPES__) && __STDC_IEC_60559_TYPES__
    /* C23 standard _Float128 available */
    typedef _Float128 quad_float;
    #define QUAD_SUFFIX(name) name ## q  /* sqrtq, sinq, etc. */
    #define QUAD_C99_SUFFIX(name) name ## l  /* fallback for C99 long double */
  #else
    /* GCC __float128 (pre-C23) */
    typedef __float128 quad_float;
    #define QUAD_SUFFIX(name) name ## q
  #endif
#else
  #define HAVE_FLOAT128 0
  #define quad_float long double  /* Fallback to long double (~80-bit or 128-bit depending on platform) */
  #define QUAD_SUFFIX(name) name ## l
#endif

/* Conversion macros */
#define TO_QUAD(x)   ((quad_float)(x))
#define FROM_QUAD(x) ((double)(x))
#define FROM_QUAD_F(x) ((float)(x))

/* Math function macros */
#define QUAD_SQRT(x)  QUAD_SUFFIX(sqrt)(TO_QUAD(x))
#define QUAD_FABS(x)  QUAD_SUFFIX(fabs)(TO_QUAD(x))
#define QUAD_CBRT(x)  QUAD_SUFFIX(cbrt)(TO_QUAD(x))
#define QUAD_POW(x,y) QUAD_SUFFIX(pow)(TO_QUAD(x), TO_QUAD(y))

/* Denormal handling */
#define QUAD_EPSILON  FLT128_EPSILON    /* ~1.9e-34 for quad */
#define QUAD_MIN      FLT128_MIN        /* ~3.4e-4932 */
#define QUAD_MAX      FLT128_MAX        /* ~1.1e+4932 */

#endif  /* BLAS_QUAD_PRECISION_H */
```

#### Quad-Precision Math Functions Available
```
Trigonometric:   sinq, cosq, tanq, asinq, acosq, atanq, atan2q
Hyperbolic:      sinhq, coshq, tanhq, asinhq, acoshq, atanhq
Exponential:     expq, expm1q, logq, log2q, log10q, log1pq
Power:           powq, cbrtq, sqrtq
Rounding:        ceilq, floorq, roundq, truncq, nearbyintq, rintq
Remainders:      fmodq, remainderq
Special:         copysignq, fdimq, fmaxq, fminq, fmaq (fused multiply-add)
Classification:  isnan, isinf, isfinite, isnormal
```

---

## PART 2: COMPENSATED ALGORITHM PATTERNS

### Pattern 1: Kahan Summation (Compensated Summation)

**When to use**: Computing sum of floating-point numbers where precision loss from rounding is significant

**Standard summation loss**: Each addition rounds away low-order bits
```
sum = 0
for i = 1 to n:
    sum = sum + x[i]    // ← Rounding error accumulates
```

**Kahan compensated summation**: Keeps track of rounding error and corrects next iteration
```
sum = 0, c = 0          // c = correction term
for i = 1 to n:
    y = x[i] - c        // ← Subtract known rounding error
    t = sum + y         // ← Add corrected value
    c = (t - sum) - y   // ← Extract newly introduced rounding error
    sum = t
return sum
```

**Precision gain**: ~1-2 extra decimal digits (16 digits → 18 digits for double)

**Code in blas_attributes.h**:
```c
/* Kahan summation for double precision dot product */
static inline double kahan_sum_init(void) { return 0.0; }

typedef struct { double sum; double c; } kahan_accumulator_t;

static inline kahan_accumulator_t kahan_sum_start(void) {
    return (kahan_accumulator_t){ .sum = 0.0, .c = 0.0 };
}

static inline void kahan_sum_add(kahan_accumulator_t *acc, double x) {
    double y = x - acc->c;
    double t = acc->sum + y;
    acc->c = (t - acc->sum) - y;
    acc->sum = t;
}

static inline double kahan_sum_result(const kahan_accumulator_t *acc) {
    return acc->sum;
}

/* Usage example: */
kahan_accumulator_t acc = kahan_sum_start();
for (int i = 0; i < n; i++) {
    kahan_sum_add(&acc, x[i] * y[i]);
}
double dot_product = kahan_sum_result(&acc);
```

### Pattern 2: Shewchuk's Summation (Higher-Order Compensation)

**When to use**: When Kahan isn't enough; need 3+ extra digits

**Idea**: Keep multiple error accumulation terms
```
sum_s = 0, sum_t = 0, sum_u = 0
for each x[i]:
    sum_s += x[i]           // Primary sum
    correction = x[i] - (x[i] - sum_s)  // Extract rounding error
    sum_t += correction     // Accumulate corrections
    if (sum_t overflow) {
        carry to sum_u
    }
return sum_s + sum_t + sum_u
```

**Complexity**: Higher code complexity, but still modest computational cost (~3-4× summation)

**When to use**: GEMM accumulation (critical operation), dot products with very large n

### Pattern 3: Fused Multiply-Add (FMA)

**When to use**: Computing `a*b + c` where precision of product matters

**Standard approach**: 
```
result = a * b;         // Round here
result = result + c;    // Round again → 2 rounding errors
```

**FMA approach** (available on modern CPUs via `fma()` function):
```
result = fma(a, b, c);  // ← Hardware: compute a*b exactly, then add c, round once
                        // → Only 1 rounding error instead of 2
```

**Precision gain**: ~1 extra digit for multiply-accumulate operations

**Code**:
```c
#include <math.h>

// FMA-based dot product
double dot_product_fma(const double *x, const double *y, int n) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        sum = fma(x[i], y[i], sum);  // ← Use FMA instead of sum += x[i]*y[i]
    }
    return sum;
}
```

**Performance**: FMA same speed as separate multiply-add on modern hardware

### Pattern 4: Mixed-Precision Refinement (Iterative Improvement)

**When to use**: After computing result in lower precision, refine for higher accuracy

**Example: Solving Ax = b**
```
// Phase 1: Compute x_0 in double precision
x_0 = solve_system_double(A, b)

// Phase 2: Compute residual in higher precision
r = b - A*x_0   // Residual (use quad-precision for A*x_0 computation)

// Phase 3: Solve correction system
δx = solve_system_double(A, r)

// Phase 4: Update
x_refined = x_0 + δx

// Repeat phases 2-4 until convergence
```

**Precision gain**: Can recover ~15 digits even with single-precision solution

**Code**:
```c
void solve_with_refinement(const double *A, int n, const double *b, 
                           double *x, int refinement_steps) {
    // Step 1: Initial solve
    solve_system(A, n, b, x);
    
    // Step 2: Iterative refinement
    for (int iter = 0; iter < refinement_steps; iter++) {
        // Compute residual in quad-precision
        quad_float *Ax_quad = malloc(n * sizeof(quad_float));
        quad_float *b_quad = malloc(n * sizeof(quad_float));
        quad_float *r_quad = malloc(n * sizeof(quad_float));
        
        // Convert A*x to quad precision
        for (int i = 0; i < n; i++) {
            Ax_quad[i] = 0;
            for (int j = 0; j < n; j++) {
                Ax_quad[i] += TO_QUAD(A[i*n+j]) * TO_QUAD(x[j]);
            }
            b_quad[i] = TO_QUAD(b[i]);
            r_quad[i] = b_quad[i] - Ax_quad[i];
        }
        
        // Convert residual back to double
        double *r = malloc(n * sizeof(double));
        for (int i = 0; i < n; i++) {
            r[i] = FROM_QUAD(r_quad[i]);
        }
        
        // Solve correction system
        double *dx = malloc(n * sizeof(double));
        solve_system(A, n, r, dx);
        
        // Update solution
        for (int i = 0; i < n; i++) {
            x[i] += dx[i];
        }
        
        free(Ax_quad); free(b_quad); free(r_quad); free(r); free(dx);
    }
}
```

---

## PART 2B: GMP/MPFR INTEGRATION (NEW - Strategic Decision)

### Rationale for GMP/MPFR

**Goal**: faster-blaster-reference must be the undisputed **correctness oracle** — the gold standard for validating all backend implementations across all precisions.

**Challenge**: Even with Kahan summation + FMA + quad-precision, some operations have mathematically ambiguous precision requirements:
- Eigenvalue computation: Multiple algorithms (QR, divide-and-conquer, RRR) can produce slightly different results
- SVD: Singular values computed via different paths (QR on bidiagonal vs divide-and-conquer) differ by machine epsilon
- Condition number estimation: Reciprocal pivots in LU are sensitive to rounding

**Solution**: Use GMP/MPFR (arbitrary-precision arithmetic) **selectively** for:
1. **Correctness validation** of eigenvalue/SVD algorithms
2. **Precision-independent verification** of special value handling
3. **Condition number benchmarking** at reference precision

### GMP/MPFR Integration Plan

#### What GMP/MPFR Adds

| Capability    | IEEE 754 Double | GMP/MPFR (1000-bit) | Benefit                                |
| ------------- | --------------- | ------------------- | -------------------------------------- |
| **Precision** | 15-17 digits    | 300+ digits         | Answers "what should result be?"       |
| **Range**     | 10^±308         | 10^±billions        | Handles tiny/huge numbers perfectly    |
| **Rounding**  | IEEE modes only | Exact arithmetic    | No rounding errors (until final round) |
| **Cost**      | 1×              | 100-10,000×         | Selective use only (not GEMM)          |

#### Where to Use GMP/MPFR

**Use** (5-10% of operations):
```
1. Eigenvalue algorithms
   - Compute reference eigenvalues in 1000-bit precision
   - Compare IEEE double results to reference
   - Measure accuracy degradation

2. Condition number estimation  
   - Reciprocal condition estimate via GMP
   - Compare to IEEE 754 estimate
   - Verify estimate is "close enough"

3. Special value handling
   - Test signed-zero, NaN, Inf propagation
   - Verify against IEEE 754 standard
   - Document any deviations

4. Triangular solve refinement
   - Exact residual r = b - A*x in GMP
   - Refined solution validation
```

**Don't Use** (90-95% of operations):
```
1. GEMM accumulation ← Too expensive, Kahan sufficient
2. BLAS Level 1 operations ← Already fast with compensation
3. QR/Cholesky factorization ← Not necessary for correct
4. Matrix multiplication ← Cost prohibitive, not beneficial
```

#### Implementation Strategy

**Phase 0**: Add GMP/MPFR build integration
**Phase 4-6**: Selective use in eigenvalue/SVD validation
**Phase 8**: Precision characterization report (using GMP as reference)

**Code pattern**:
```c
#ifdef USE_GMP_MPFR

#include <mpfr.h>

/* Verify eigenvalue computed in double via GMP computation */
static void validate_eigenvalue_accuracy(
    const double *A, int n, double eval_double,
    double *true_eval_via_gmp)
{
    // 1. Convert A to GMP (1000-bit precision)
    mpfr_t *A_gmp = malloc(n*n*sizeof(mpfr_t));
    for (int i = 0; i < n*n; i++) {
        mpfr_init2(A_gmp[i], 1000);  // 1000-bit precision
        mpfr_set_d(A_gmp[i], A[i], MPFR_RNDN);
    }
    
    // 2. Compute eigenvalue to 1000-bit precision
    mpfr_t eval_gmp;
    mpfr_init2(eval_gmp, 1000);
    compute_eigenvalue_mpfr(A_gmp, n, eval_gmp);
    
    // 3. Convert back to double and compare
    *true_eval_via_gmp = mpfr_get_d(eval_gmp, MPFR_RNDN);
    
    printf("Eigenvalue IEEE754:  %.15e\n", eval_double);
    printf("Eigenvalue GMP/MPFR: %.15e\n", *true_eval_via_gmp);
    printf("Difference:          %.2e\n", fabs(eval_double - *true_eval_via_gmp));
    
    // Cleanup
    for (int i = 0; i < n*n; i++) {
        mpfr_clear(A_gmp[i]);
    }
    free(A_gmp);
    mpfr_clear(eval_gmp);
}

#else

/* Stub for builds without GMP/MPFR */
static inline void validate_eigenvalue_accuracy(
    const double *A UNUSED, int n UNUSED, double eval_double UNUSED,
    double *true_eval UNUSED)
{
    *true_eval = eval_double;  // No validation available
}

#endif
```

#### Build Configuration

```cmake
# In CMakeLists.txt

# Optional GMP/MPFR for precision validation
find_package(GMP QUIET)
find_package(MPFR QUIET)

if(GMP_FOUND AND MPFR_FOUND)
    add_compile_definitions(USE_GMP_MPFR)
    link_libraries(gmp mpfr)
    message(STATUS "GMP/MPFR precision validation ENABLED")
else()
    message(STATUS "GMP/MPFR not found - skipping precision validation (optional)")
endif()
```

#### Impact on Timelines

| Task                | Without GMP/MPFR | With GMP/MPFR (Selective) | Impact                  |
| ------------------- | ---------------- | ------------------------- | ----------------------- |
| **Phase 0**         | 2-3 weeks        | 3-4 weeks                 | +1 week setup           |
| **Phase 1**         | 3-4 weeks        | 3-4 weeks                 | No impact (not used)    |
| **Phase 2-3**       | 4-5 weeks        | 4-5 weeks                 | No impact (not used)    |
| **Phase 4-6**       | 6-8 weeks        | 7-9 weeks                 | +1-2 weeks validation   |
| **Phase 8 Testing** | 3-4 weeks        | 4-5 weeks                 | +1 week GMP-based tests |
| **TOTAL**           | 20-26 weeks      | 22-30 weeks               | **+2-4 weeks**          |

**Strategic Decision**: Accept +2-4 week delay in exchange for:
- ✅ Undisputed correctness oracle status
- ✅ Precision-independent verification
- ✅ Definitive reference for all backend validation
- ✅ Academic/production credibility for reference implementation

---

## PART 3: IEEE 754 SPECIAL VALUE HANDLING

### Overview
IEEE 754 specifies behavior for special values: **±0, ±Inf, NaN, denormals**

### Special Value Categories

#### 1. Zero (Signed)
```c
double x = 0.0;        // +0 (positive zero)
double y = -0.0;       // -0 (negative zero)

// In floating-point:
// x == y (they compare equal)
// signbit(x) != signbit(y)  // Different signs!

// In LAPACK context:
// Hermitian eigenvalues: might distinguish +0 and -0
// For correctness: shouldn't matter mathematically, but...
// Output should be consistent
```

**Handling code**:
```c
static inline int is_negative_zero(double x) {
    return (x == 0.0) && (signbit(x) == 1);
}

static inline double zero_with_sign(double sign_source) {
    if (signbit(sign_source)) {
        return -0.0;  // Propagate negative sign
    } else {
        return 0.0;
    }
}
```

#### 2. Infinity (±Inf)
```c
double inf = INFINITY;     // +∞
double neginf = -INFINITY; // -∞

// Arithmetic:
// 1.0 / 0.0 → +Inf (if 0.0 is positive)
// 1.0 / -0.0 → -Inf
// Inf + Inf = Inf
// Inf - Inf = NaN  ← Dangerous!
```

**Handling code**:
```c
static inline int is_infinite(double x) {
    return isinf(x);
}

static inline double infinity_with_sign(int sign) {
    if (sign) {
        return -INFINITY;
    } else {
        return INFINITY;
    }
}

// Example: matrix norm
double compute_norm(const double *x, int n) {
    double norm = 0.0;
    for (int i = 0; i < n; i++) {
        if (isinf(x[i])) {
            return INFINITY;  // ← Propagate Inf
        }
        norm = fma(x[i], x[i], norm);  // ← Accumulate safely
    }
    return sqrt(norm);
}
```

#### 3. NaN (Not a Number)
```c
double nan = NAN;

// Arithmetic:
// 0.0 / 0.0 → NaN
// sqrt(-1.0) → NaN
// Any operation with NaN → NaN (NaN is "viral" - spreads through computations)

// Comparison:
// NaN == NaN → false  ← Different from all other values!
// NaN != NaN → true
// NaN < x → false (any comparison with NaN is false)
```

**Handling code**:
```c
static inline int is_nan(double x) {
    return isnan(x);
}

// Important: Check for NaN early, propagate if found
double compute_result(double a, double b, double c) {
    if (isnan(a) || isnan(b) || isnan(c)) {
        return NAN;  // ← Propagate NaN early
    }
    // ... continue with normal computation
    return result;
}
```

#### 4. Denormal Numbers (Underflow)
```c
// Denormal = very small number (smaller than DBL_MIN)
// DBL_MIN = ~2.2e-308 (smallest normalized double)
// Denormal = 0 to ~2.2e-308

// Example:
double tiny = 1e-320;  // This is denormal!

// Performance impact:
// Denormal numbers are slower on some CPUs (triggers denormal handling)
// Solution: Flush denormals to zero (FTZ mode)
```

**Handling code**:
```c
#include <fenv.h>

// Set flush-to-zero mode (if supported)
static inline void enable_flush_to_zero(void) {
    #if defined(_MM_SET_FLUSH_ZERO_MODE)  // Intel/GCC
        _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
    #elif defined(__ARM_FEATURE_LDREX)    // ARM
        // ARM NEON flush-to-zero mode
    #endif
}

// Or: Just accept denormals and handle appropriately
double compute_with_denormal_safety(double x, double y) {
    if (fpclassify(x) == FP_SUBNORMAL) {
        x = 0.0;  // Flush to zero explicitly
    }
    if (fpclassify(y) == FP_SUBNORMAL) {
        y = 0.0;
    }
    return x + y;
}
```

### Recommended Special Value Handling Strategy

**For faster-blaster-reference (correctness-focused):**

1. **Accept all special values** (don't flush to zero)
2. **Propagate appropriately** (Inf→Inf, NaN→NaN)
3. **Document behavior** in function docstrings
4. **Test edge cases** (zero, Inf, NaN inputs for each operation)

**Pattern code for all BLAS operations:**

```c
/* Example: DAXPY (y := a*x + y) */
static inline void daxpy(int n, double a, const double *x, int incx,
                         double *y, int incy) BLAS_PURE;
static inline void daxpy(int n, double a, const double *x, int incx,
                         double *y, int incy) {
    // Special cases first
    if (n <= 0) return;           // Empty
    if (a == 0.0) return;         // Multiply by zero
    if (isnan(a)) {
        // a is NaN → y becomes NaN
        for (int i = 0; i < n; i++) {
            y[i*incy] = NAN;
        }
        return;
    }
    
    // Normal case
    if (incx == 1 && incy == 1) {
        // Contiguous path (faster)
        for (int i = 0; i < n; i++) {
            y[i] = fma(a, x[i], y[i]);  // ← FMA for precision
        }
    } else {
        // Strided path
        for (int i = 0; i < n; i++) {
            y[i*incy] = fma(a, x[i*incx], y[i*incy]);
        }
    }
}
```

---

## PART 4: PRECISION STRATEGY BY OPERATION CATEGORY

### Tier 1: No Extra Cost (All operations)
```
All IEEE 754 Standard Arithmetic
├─ SAXPY, DAXPY, etc. (BLAS Level 1)
├─ SGEMV, DGEMV, etc. (BLAS Level 2)
├─ SGEMM, DGEMM, etc. (BLAS Level 3)
└─ Factorizations (LU, Cholesky, QR)
```

### Tier 2: Kahan Summation (Small Cost ~2-3×)
```
Critical Reductions (apply to all 4 precisions: S/D/C/Z)
├─ SDOT, DDOT, CDOT, ZDOT (dot products)
├─ SGEMM, DGEMM (accumulate with Kahan)  ← Most important
├─ SNRM2, DNRM2 (norm computation)
└─ SASUM, DASUM (absolute value sum)
```

### Tier 3: Quad-Precision Intermediates (Selective Use)
```
Eigenvalue Computation (only where precision critical)
├─ Characteristic polynomial evaluation (eigenvalues via Newton)
├─ Orthogonalization refinement (QR process)
├─ Condition number estimation (reciprocal pivots)
└─ Iterative refinement (after solve or eigenvalue computation)

Selective Use Pattern:
├─ Eigenvalue algorithms (Phase 4-6) ← Will use selectively
├─ LU refinement (GERFS) ← If result ill-conditioned
├─ Cholesky refinement (PORFS) ← If result ill-conditioned
└─ NOT in GEMM/GEMV ← Cost too high for benefit
```

### Impact Summary

| Technique                        | Cost        | Precision Gain                 | Applied To                                     |
| -------------------------------- | ----------- | ------------------------------ | ---------------------------------------------- |
| **Standard IEEE 754**            | 0×          | Baseline (16 digits double)    | All 1,288 operations                           |
| **Kahan Summation**              | ~2-3×       | +1-2 digits (18 digits double) | ~50 operations (reductions)                    |
| **FMA**                          | 0× (native) | +1 digit (17 digits double)    | ~200 operations (multiply-add)                 |
| **Quad-Precision Intermediates** | ~10-100×    | +3-4 digits (19-20 digits)     | ~20 operations (eigenvalue, condition numbers) |
| **Total**                        | Small       | **+2-4 digits vs standard**    | Achievable without "absurd" cost               |

---

## PART 5: IMPLEMENTATION CHECKLIST

### Immediate (Before Phase 1)
- [ ] Add `blas_quad_precision.h` to include/
- [ ] Verify Clang supports `-fquadmath` flag
- [ ] Add Kahan summation macros to `blas_attributes.h`
- [ ] Add FMA macros to `blas_attributes.h`
- [ ] Add special value handling to `blas_attributes.h`

### During Phase 1 (BLAS)
- [ ] Implement SDOT, DDOT using Kahan summation
- [ ] Implement SGEMM, DGEMM using FMA + Kahan accumulation
- [ ] Test Kahan summation improvements (precision comparison)

### During Phase 4 (Eigenvalue)
- [ ] Use quad-precision for characteristic polynomial evaluation
- [ ] Use quad-precision for condition number computation
- [ ] Document where quad-precision is used and precision gain

### Final Testing (Phase 8)
- [ ] Precision characterization: measure actual digits gained
- [ ] Benchmark: verify cost is acceptable
- [ ] Documentation: explain precision-cost tradeoff for users

---

## PART 6: RECOMMENDED BUILD FLAGS

```bash
# Clang 18.1.8 configuration for maximum precision

# C23 standard + quad-precision
CFLAGS = -std=c23 -fquadmath -pedantic -Wall -Wextra

# IEEE 754 strict mode
CFLAGS += -fno-fast-math  # Don't enable -ffast-math!

# FMA hardware support (if available)
CFLAGS += -march=native -mfma

# Optimization (balance precision & performance)
CFLAGS += -O2  # Not O3 - O3 can reorder operations and lose precision
```

---

## CONCLUSION

This precision strategy provides:

✅ **Maximum accuracy** (2-4 extra decimal digits) without "absurd" cost  
✅ **IEEE 754 compliant** (all special values handled)  
✅ **C23 standard** (quad-precision via _Float128, standard attributes)  
✅ **Practical** (Kahan only for ~50 critical operations, not everywhere)  
✅ **Documented** (every operation's precision characteristics documented)  

**Result**: faster-blaster-reference becomes the undisputed correctness oracle with accuracy that justifies its role as the "voice of truth."

