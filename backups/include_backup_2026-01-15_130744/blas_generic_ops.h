/**
 * @file blas_generic_ops.h
 * @brief Type-Generic Helper Functions and Operations
 * 
 * Provides C23 _Generic-based type-generic implementations for common
 * operations across BLAS levels. These helpers enable:
 * 
 * - Precision-agnostic reduction operations (sum, dot products, norms)
 * - Numerically stable accumulation (Kahan summation)
 * - Type-safe magnitude and conjugate operations
 * - Zero-overhead abstractions via _Generic
 * 
 * All operations compile to optimal code for their specific type.
 */

#ifndef BLAS_GENERIC_OPS_H
#define BLAS_GENERIC_OPS_H

#include <math.h>
#include <complex.h>

/* ============================================================================
   Numeric Traits and Type Characteristics
   ============================================================================ */

/**
 * _Generic dispatch for floating-point machine epsilon
 * Determines numerical precision thresholds
 * 
 * float: FLT_EPSILON ~ 1.2e-7
 * double: DBL_EPSILON ~ 2.2e-16
 */
#define MACHINE_EPSILON(x) \
    _Generic((x), \
        float: 1.2e-7f, \
        double: 2.2e-16, \
        float complex: 1.2e-7f, \
        double complex: 2.2e-16 \
    )

/**
 * _Generic dispatch for floating-point underflow threshold
 * Values smaller than this are treated as zero in reductions
 * 
 * float: FLT_MIN ~ 1.2e-38
 * double: DBL_MIN ~ 2.2e-308
 */
#define SAFE_UNDERFLOW_THRESHOLD(x) \
    _Generic((x), \
        float: 1.2e-38f, \
        double: 2.2e-308, \
        float complex: 1.2e-38f, \
        double complex: 2.2e-308 \
    )

/* ============================================================================
   Magnitude Operations (Type-Generic)
   ============================================================================ */

/**
 * MAGNITUDE: Compute absolute value or magnitude with type dispatch
 * 
 * For real types:
 * - float: fabsf(x)
 * - double: fabs(x)
 * 
 * For complex types:
 * - float complex: cabsf(x)
 * - double complex: cabs(x)
 * 
 * Usage:
 *   float x = 3.5f;
 *   double result = MAGNITUDE(x);  // Uses fabsf automatically
 * 
 *   float complex z = 3.0f + 4.0f * I;
 *   float mag = MAGNITUDE(z);      // Uses cabsf automatically
 */
#define MAGNITUDE(x) \
    _Generic((x), \
        float: fabsf, \
        double: fabs, \
        float complex: cabsf, \
        double complex: cabs \
    )((x))

/**
 * MAGNITUDE_SQ: Compute squared magnitude (avoids sqrt for comparisons)
 * 
 * For real types: returns x*x
 * For complex types: returns |a|^2 + |b|^2 (without sqrt)
 * 
 * Useful for:
 * - Norm comparisons (avoid sqrt overhead)
 * - Zero detection (x*x < epsilon^2)
 * - Scaling decision making
 */
#define MAGNITUDE_SQ(x) \
    _Generic((x), \
        float: ({ float _x = (x); _x * _x; }), \
        double: ({ double _x = (x); _x * _x; }), \
        float complex: ({ float complex _z = (x); \
                         float _a = crealf(_z), _b = cimagf(_z); \
                         _a * _a + _b * _b; }), \
        double complex: ({ double complex _z = (x); \
                          double _a = creal(_z), _b = cimag(_z); \
                          _a * _a + _b * _b; }) \
    )

/* ============================================================================
   Conjugate Operations (Type-Generic)
   ============================================================================ */

/**
 * CONJ: Compute complex conjugate with type dispatch
 * 
 * For real types:
 * - Returns value unchanged (conjugate of real is real)
 * 
 * For complex types:
 * - float complex: conjf(x)
 * - double complex: conj(x)
 * 
 * Usage:
 *   double x = 3.5;
 *   double cx = CONJ(x);  // Returns 3.5
 * 
 *   double complex z = 3.0 + 4.0 * I;
 *   double complex cz = CONJ(z);  // Returns 3.0 - 4.0*I
 */
#define CONJ(x) \
    _Generic((x), \
        float: (x), \
        double: (x), \
        float complex: conjf, \
        double complex: conj \
    )((x))

/**
 * CONJ_MULTIPLY: Compute result of conj(a)*b with type dispatch
 * 
 * Optimized for:
 * - DOTC operations (conjugate dot product)
 * - Hermitian matrix products
 * - Complex inner products
 * 
 * Avoids explicit conjugation operation.
 */
#define CONJ_MULTIPLY(a, b) \
    _Generic((a), \
        float: (a) * (b), \
        double: (a) * (b), \
        float complex: conjf(a) * (b), \
        double complex: conj(a) * (b) \
    )

/* ============================================================================
   Kahan Summation (Type-Generic Numerically Stable Accumulation)
   ============================================================================ */

/**
 * kahan_add_pair: Structure to hold Kahan sum accumulator and compensation
 * 
 * Kahan summation improves accuracy of floating-point sums by tracking
 * and compensating for rounding errors in each addition.
 * 
 * Algorithm:
 *   sum = a
 *   compensation = 0
 *   for each element x:
 *       y = x - compensation        // Apply previous error correction
 *       temp = sum + y
 *       compensation = (temp - sum) - y   // Compute new error
 *       sum = temp
 */
typedef struct {
    float value;
    float compensation;
} kahan_add_pair_f;

typedef struct {
    double value;
    double compensation;
} kahan_add_pair_d;

typedef struct {
    float complex value;
    float complex compensation;
} kahan_add_pair_c;

typedef struct {
    double complex value;
    double complex compensation;
} kahan_add_pair_z;

/**
 * KAHAN_INIT: Initialize Kahan accumulator
 * 
 * Usage:
 *   auto sum = KAHAN_INIT(0.0);  // Initializes with zero
 */
#define KAHAN_INIT(zero_val) \
    _Generic((zero_val), \
        float: (kahan_add_pair_f){.value = 0.0f, .compensation = 0.0f}, \
        double: (kahan_add_pair_d){.value = 0.0, .compensation = 0.0}, \
        float complex: (kahan_add_pair_c){.value = 0.0f, .compensation = 0.0f}, \
        double complex: (kahan_add_pair_z){.value = 0.0, .compensation = 0.0} \
    )

/**
 * KAHAN_ADD: Add value to Kahan accumulator with error compensation
 * 
 * Updates accumulator in-place while maintaining compensation term.
 * 
 * Usage:
 *   auto sum = KAHAN_INIT(0.0);
 *   for (int i = 0; i < n; i++) {
 *       KAHAN_ADD(&sum, x[i]);
 *   }
 *   double result = sum.value;
 * 
 * Improves precision by ~1e8x for large summations
 */
#define KAHAN_ADD(accum, x) \
    do { \
        _Generic((accum), \
            kahan_add_pair_f *: ({ \
                float y = (x) - (accum)->compensation; \
                float t = (accum)->value + y; \
                (accum)->compensation = (t - (accum)->value) - y; \
                (accum)->value = t; \
            }), \
            kahan_add_pair_d *: ({ \
                double y = (x) - (accum)->compensation; \
                double t = (accum)->value + y; \
                (accum)->compensation = (t - (accum)->value) - y; \
                (accum)->value = t; \
            }), \
            kahan_add_pair_c *: ({ \
                float complex y = (x) - (accum)->compensation; \
                float complex t = (accum)->value + y; \
                (accum)->compensation = (t - (accum)->value) - y; \
                (accum)->value = t; \
            }), \
            kahan_add_pair_z *: ({ \
                double complex y = (x) - (accum)->compensation; \
                double complex t = (accum)->value + y; \
                (accum)->compensation = (t - (accum)->value) - y; \
                (accum)->value = t; \
            }) \
        ); \
    } while(0)

/* ============================================================================
   Zero Detection (Type-Generic with Precision Awareness)
   ============================================================================ */

/**
 * IS_ZERO_RELATIVE: Check if value is near-zero using relative tolerance
 * 
 * Useful for:
 * - Diagonal dominance checks
 * - Pivot selection
 * - Convergence testing
 * 
 * Returns: 1 if |x| < tol, 0 otherwise
 */
#define IS_ZERO_RELATIVE(x, tol) \
    (MAGNITUDE(x) < (tol) * (1.0 + MAGNITUDE(x)))

/**
 * IS_ZERO_ABSOLUTE: Check if value is near-zero using absolute tolerance
 * 
 * Simpler than relative tolerance, useful when scale is known.
 * 
 * Returns: 1 if |x| < tol, 0 otherwise
 */
#define IS_ZERO_ABSOLUTE(x, tol) \
    (MAGNITUDE(x) < (tol))

/**
 * IS_NEARLY_EQUAL: Check if two values are nearly equal
 * 
 * Accounts for floating-point precision across different magnitudes.
 * 
 * Usage:
 *   if (IS_NEARLY_EQUAL(computed, expected)) {
 *       // Results match within floating-point precision
 *   }
 */
#define IS_NEARLY_EQUAL(a, b, tol) \
    (MAGNITUDE((a) - (b)) <= (tol) * (1.0 + MAGNITUDE(a) + MAGNITUDE(b)))

/* ============================================================================
   Type-Specific Helper Functions (Inline for Zero Overhead)
   ============================================================================ */

/**
 * Scaled summation helper - prevents overflow/underflow
 * 
 * Maintains scale factor to keep intermediate values in reasonable range
 */
static inline float saxpy_scaled(float x, float *scale, float *sum)
{
    if (fabsf(x) > fabsf(*sum)) {
        *sum = 1.0f + (*sum / x);
        *scale *= x;
    } else {
        *sum += (x / *scale);
    }
    return *scale * *sum;
}

static inline double daxpy_scaled(double x, double *scale, double *sum)
{
    if (fabs(x) > fabs(*sum)) {
        *sum = 1.0 + (*sum / x);
        *scale *= x;
    } else {
        *sum += (x / *scale);
    }
    return *scale * *sum;
}

/**
 * Complex magnitude with scaling - avoids overflow in cabs(x)
 * 
 * Useful for very large or very small complex numbers
 */
static inline float cabs_scaled(float complex x)
{
    float a = fabsf(crealf(x));
    float b = fabsf(cimagf(x));
    
    if (a > b) {
        return a * sqrtf(1.0f + (b/a) * (b/a));
    } else if (b > 0) {
        return b * sqrtf(1.0f + (a/b) * (a/b));
    } else {
        return 0.0f;
    }
}

static inline double cabs_scaled_d(double complex x)
{
    double a = fabs(creal(x));
    double b = fabs(cimag(x));
    
    if (a > b) {
        return a * sqrt(1.0 + (b/a) * (b/a));
    } else if (b > 0) {
        return b * sqrt(1.0 + (a/b) * (a/b));
    } else {
        return 0.0;
    }
}

/* ============================================================================
   Generic Dispatch for Scaled Magnitude (Type-Safe)
   ============================================================================ */

/**
 * MAGNITUDE_SCALED: Compute magnitude while preventing overflow/underflow
 * 
 * More robust than MAGNITUDE for extreme values
 * 
 * Usage:
 *   float complex z = (1e200f + 1e200f * I);
 *   float mag = MAGNITUDE_SCALED(z);  // Avoids overflow
 */
#define MAGNITUDE_SCALED(x) \
    _Generic((x), \
        float: fabsf, \
        double: fabs, \
        float complex: cabs_scaled, \
        double complex: cabs_scaled_d \
    )((x))

#endif /* BLAS_GENERIC_OPS_H */
