/**
 * @file blas_ieee754.h
 * @brief IEEE 754 Special Value Handling for BLAS/LAPACK
 *
 * Provides proper handling of IEEE 754 special floating-point values:
 * - NaN (Not a Number): Undefined results, requires explicit handling
 * - Infinity: Overflow results, needs special algorithms
 * - Denormal numbers: Subnormal values with reduced precision
 * - Signed zero: +0.0 vs -0.0, important for some algorithms
 * - Negative zero: Preserves sign in certain operations
 *
 * This header ensures that BLAS/LAPACK operations handle edge cases
 * consistently with IEEE 754 standard and mathematical expectations.
 *
 * Testing Strategy:
 * - Every BLAS/LAPACK operation should be tested with:
 *   * Normal values (representable, reasonable magnitude)
 *   * Large values (near FLOAT_MAX, DOUBLE_MAX)
 *   * Small values (near FLOAT_MIN, DOUBLE_MIN)
 *   * Denormal values (below FLOAT_MIN_NORMAL)
 *   * Zero (both +0.0 and -0.0)
 *   * NaN (both quiet and signaling)
 *   * Infinity (both +inf and -inf)
 *
 * References:
 * - IEEE 754-2019 Standard
 * - Goldberg, D. (1991). "What Every Computer Scientist Should Know About Floating-Point Arithmetic"
 * - Kahan, W. (2004). "Branch Cuts for Complex Elementary Functions" (NaN/Inf handling in complex functions)
 */

#ifndef BLAS_IEEE754_H
#define BLAS_IEEE754_H

#include "fbr_export.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>


#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
    Exported IEEE 754 Utility Wrappers
    ==================================================================== */

FBR_EXPORT int fb_isnan(double x);
FBR_EXPORT int fb_isinf(double x);
FBR_EXPORT int fb_isdenormal(double x);
FBR_EXPORT double fb_nextafter(double x, int direction);
FBR_EXPORT int fb_isfinite(double x);
FBR_EXPORT int fb_isnormal(double x);
FBR_EXPORT double fb_copysign(double x, double y);

/* ====================================================================
   NaN (Not a Number) Handling
   ==================================================================== */

/**
 * Check if single-precision value is NaN
 */
static inline int is_nan_f(float x) {
    return isnan(x);
}

/**
 * Check if double-precision value is NaN
 */
static inline int is_nan_d(double x) {
    return isnan(x);
}

/**
 * Get a quiet NaN value (single precision)
 */
static inline float get_qnan_f(void) {
    return NAN; /* Quiet NaN */
}

/**
 * Get a quiet NaN value (double precision)
 */
static inline double get_qnan_d(void) {
    return NAN; /* Quiet NaN */
}

/**
 * NaN propagation rule: any operation with NaN produces NaN
 * This is handled automatically by IEEE 754 arithmetic
 */

/**
 * Safe division by zero handling
 * Returns ±inf if numerator != 0, NaN if numerator is 0
 */
static inline float safe_div_f(float x, float y) {
    if (y == 0.0f) {
        if (x == 0.0f) {
            return NAN; /* 0/0 = NaN */
        } else if (x > 0.0f) {
            return INFINITY; /* +x/0 = +inf */
        } else {
            return -INFINITY; /* -x/0 = -inf */
        }
    }
    return x / y;
}

/**
 * Safe division by zero handling (double)
 */
static inline double safe_div_d(double x, double y) {
    if (y == 0.0) {
        if (x == 0.0) {
            return NAN; /* 0/0 = NaN */
        } else if (x > 0.0) {
            return INFINITY; /* +x/0 = +inf */
        } else {
            return -INFINITY; /* -x/0 = -inf */
        }
    }
    return x / y;
}

/* ====================================================================
   Infinity Handling
   ==================================================================== */

/**
 * Check if value is positive infinity
 */
static inline int is_positive_inf_f(float x) {
    return isinf(x) && x > 0;
}

/**
 * Check if value is negative infinity
 */
static inline int is_negative_inf_f(float x) {
    return isinf(x) && x < 0;
}

/**
 * Check if value is infinity (either sign)
 */
static inline int is_inf_f(float x) {
    return isinf(x);
}

/**
 * Double precision variants
 */
static inline int is_positive_inf_d(double x) {
    return isinf(x) && x > 0;
}

static inline int is_negative_inf_d(double x) {
    return isinf(x) && x < 0;
}

static inline int is_inf_d(double x) {
    return isinf(x);
}

/**
 * Get positive infinity
 */
static inline float get_pinf_f(void) {
    return INFINITY;
}

/**
 * Get negative infinity
 */
static inline float get_ninf_f(void) {
    return -INFINITY;
}

/**
 * Double precision infinity constants
 */
static inline double get_pinf_d(void) {
    return INFINITY;
}

static inline double get_ninf_d(void) {
    return -INFINITY;
}

/* ====================================================================
   Denormal Number Handling
   ==================================================================== */

/**
 * Check if value is denormal (subnormal)
 * Denormal numbers have reduced precision and are very small
 */
static inline int is_denormal_f(float x) {
    if (x == 0.0f)
        return 0; /* Zero is not denormal */
    return fabsf(x) < FLT_MIN;
}

/**
 * Check if value is denormal (subnormal)
 */
static inline int is_denormal_d(double x) {
    if (x == 0.0)
        return 0; /* Zero is not denormal */
    return fabs(x) < DBL_MIN;
}

/**
 * Flush denormal to zero (useful for performance on some systems)
 * Warning: Reduces precision slightly
 */
static inline float flush_denormal_f(float x) {
    if (is_denormal_f(x)) {
        return 0.0f;
    }
    return x;
}

/**
 * Flush denormal to zero (double)
 */
static inline double flush_denormal_d(double x) {
    if (is_denormal_d(x)) {
        return 0.0;
    }
    return x;
}

/**
 * Get smallest denormal value (smallest positive subnormal)
 */
static inline float get_smallest_denormal_f(void) {
    return FLT_TRUE_MIN; /* Smallest positive denormal */
}

/**
 * Get smallest denormal value (double)
 */
static inline double get_smallest_denormal_d(void) {
    return DBL_TRUE_MIN; /* Smallest positive denormal */
}

/* ====================================================================
   Signed Zero Handling
   ==================================================================== */

/**
 * Check if zero is negative (-0.0)
 * This is subtle: -0.0 == 0.0 by value comparison, but differs in sign
 */
static inline int is_negative_zero_f(float x) {
    return x == 0.0f && signbit(x);
}

/**
 * Check if zero is negative (-0.0) - double
 */
static inline int is_negative_zero_d(double x) {
    return x == 0.0 && signbit(x);
}

/**
 * Check if zero is positive (+0.0)
 */
static inline int is_positive_zero_f(float x) {
    return x == 0.0f && !signbit(x);
}

/**
 * Check if zero is positive (+0.0) - double
 */
static inline int is_positive_zero_d(double x) {
    return x == 0.0 && !signbit(x);
}

/**
 * Get positive zero (+0.0)
 */
static inline float get_positive_zero_f(void) {
    return 0.0f;
}

/**
 * Get negative zero (-0.0)
 * Note: Simple negation of positive zero
 */
static inline float get_negative_zero_f(void) {
    return -0.0f;
}

/**
 * Double precision zero constants
 */
static inline double get_positive_zero_d(void) {
    return 0.0;
}

static inline double get_negative_zero_d(void) {
    return -0.0;
}

/**
 * Preserve sign of y when magnitude is 0
 * Useful for operations where sign of zero matters
 */
static inline float copysign_zero_f(float y) {
    return copysignf(0.0f, y);
}

/**
 * Preserve sign of y when magnitude is 0 - double
 */
static inline double copysign_zero_d(double y) {
    return copysign(0.0, y);
}

/* ====================================================================
   Finite Value Checks
   ==================================================================== */

/**
 * Check if value is finite (not inf, not NaN)
 */
static inline int is_finite_f(float x) {
    return isfinite(x);
}

/**
 * Check if value is finite - double
 */
static inline int is_finite_d(double x) {
    return isfinite(x);
}

/**
 * Check if value is normal (not denormal, not zero, not inf, not NaN)
 */
static inline int is_normal_f(float x) {
    return isnormal(x);
}

/**
 * Check if value is normal - double
 */
static inline int is_normal_d(double x) {
    return isnormal(x);
}

/* ====================================================================
   Testing Macros for Special Values
   ==================================================================== */

/**
 * Macro to test if operation handles NaN correctly
 * Returns 1 if result is NaN (as expected)
 */
#define TEST_NAN_PROPAGATION(op_result) (isnan(op_result))

/**
 * Macro to test if operation handles infinity correctly
 * Returns 1 if result matches expected infinity
 */
#define TEST_INF_PROPAGATION(op_result, expected_inf) (is_inf_f(op_result) && (op_result == expected_inf))

/**
 * Macro to test if operation handles signed zero correctly
 * Returns 1 if result has correct zero sign
 */
#define TEST_ZERO_SIGN(op_result, expected_sign_positive)                                                              \
    (op_result == 0.0f && signbit(op_result) != expected_sign_positive)

/* ====================================================================
   Edge Case Test Values
   ==================================================================== */

/**
 * Common edge case test values for single precision
 */
static const float EDGE_CASES_F[] = {
    0.0f,          /* Positive zero */
    -0.0f,         /* Negative zero */
    1.0f,          /* Normal: 1 */
    -1.0f,         /* Normal: -1 */
    FLT_MAX,       /* Largest finite */
    -FLT_MAX,      /* Smallest finite */
    FLT_MIN,       /* Smallest normal positive */
    -FLT_MIN,      /* Largest normal negative */
    FLT_TRUE_MIN,  /* Smallest denormal */
    -FLT_TRUE_MIN, /* Largest negative denormal */
    INFINITY,      /* Positive infinity */
    -INFINITY,     /* Negative infinity */
    NAN,           /* Quiet NaN */
    /* ... user can add more ... */
};

/**
 * Common edge case test values for double precision
 */
static const double EDGE_CASES_D[] = {
    0.0,           /* Positive zero */
    -0.0,          /* Negative zero */
    1.0,           /* Normal: 1 */
    -1.0,          /* Normal: -1 */
    DBL_MAX,       /* Largest finite */
    -DBL_MAX,      /* Smallest finite */
    DBL_MIN,       /* Smallest normal positive */
    -DBL_MIN,      /* Largest normal negative */
    DBL_TRUE_MIN,  /* Smallest denormal */
    -DBL_TRUE_MIN, /* Largest negative denormal */
    INFINITY,      /* Positive infinity */
    -INFINITY,     /* Negative infinity */
    NAN,           /* Quiet NaN */
    /* ... user can add more ... */
};

#ifdef __cplusplus
}
#endif

#endif /* BLAS_IEEE754_H */

