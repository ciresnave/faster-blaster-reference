/**
 * @file blas_quad_precision.h
 * @brief Quad-Precision Floating-Point Support for BLAS/LAPACK Reference
 *
 * Provides quad-precision (128-bit) floating-point support using libquadmath
 * (__float128 / C23 _Float128) for maximum precision operations.
 *
 * Quad-precision achieves approximately 34 decimal digits of precision
 * compared to ~15-17 for double precision, enabling rigorous correctness
 * testing and high-precision reference computations.
 *
 * Usage:
 *   #define USE_QUAD_PRECISION 1
 *   #include "blas_quad_precision.h"
 *
 * Provides:
 * - QUAD_FLOAT type definition
 * - QUAD_COMPLEX type definition (if _Complex available)
 * - Quad-precision mathematical functions (qsin, qcos, qsqrt, etc.)
 * - Conversion functions (float/double to quad)
 * - I/O macros for debugging
 *
 * References:
 * - https://gcc.gnu.org/onlinedocs/libquadmath/index.html
 * - https://en.cppreference.com/w/c/numeric/math
 */

#ifndef BLAS_QUAD_PRECISION_H
#define BLAS_QUAD_PRECISION_H

#include <math.h>
#include <stdint.h>
#include <stdio.h>


#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   Type Definitions for Quad-Precision
   ==================================================================== */

/**
 * QUAD_FLOAT: 128-bit floating-point type
 * - Range: ±10^(-4932) to ±10^(4932)
 * - Precision: ~34 decimal digits (vs 15-17 for double)
 * - Storage: 128 bits (16 bytes)
 */
typedef __float128 QUAD_FLOAT;

/**
 * QUAD_COMPLEX: Complex quad-precision type
 * Composed of real and imaginary parts of type QUAD_FLOAT
 */
typedef _Complex QUAD_FLOAT QUAD_COMPLEX;

/* ====================================================================
   Quad-Precision Mathematical Functions
   ==================================================================== */

/* Basic arithmetic */
#define QUAD_ADD(a, b) ((a) + (b))
#define QUAD_SUB(a, b) ((a) - (b))
#define QUAD_MUL(a, b) ((a) * (b))
#define QUAD_DIV(a, b) ((a) / (b))
#define QUAD_SQRT(x) sqrtq(x)
#define QUAD_ABS(x) fabsq(x)
#define QUAD_NEG(x) (-(x))

/* Trigonometric functions */
#define QUAD_SIN(x) sinq(x)
#define QUAD_COS(x) cosq(x)
#define QUAD_TAN(x) tanq(x)
#define QUAD_ASIN(x) asinq(x)
#define QUAD_ACOS(x) acosq(x)
#define QUAD_ATAN(x) atanq(x)
#define QUAD_ATAN2(y, x) atan2q(y, x)

/* Hyperbolic functions */
#define QUAD_SINH(x) sinhq(x)
#define QUAD_COSH(x) coshq(x)
#define QUAD_TANH(x) tanhq(x)
#define QUAD_ASINH(x) asinhq(x)
#define QUAD_ACOSH(x) acoshq(x)
#define QUAD_ATANH(x) atanhq(x)

/* Exponential and logarithmic functions */
#define QUAD_EXP(x) expq(x)
#define QUAD_LOG(x) logq(x)
#define QUAD_LOG10(x) log10q(x)
#define QUAD_LOG2(x) log2q(x)
#define QUAD_POW(x, y) powq(x, y)
#define QUAD_EXP2(x) exp2q(x)
#define QUAD_EXPM1(x) expm1q(x)
#define QUAD_LOG1P(x) log1pq(x)

/* Special functions */
#define QUAD_FABS(x) fabsq(x)
#define QUAD_CEIL(x) ceilq(x)
#define QUAD_FLOOR(x) floorq(x)
#define QUAD_ROUND(x) roundq(x)
#define QUAD_TRUNC(x) truncq(x)
#define QUAD_FMOD(x, y) fmodq(x, y)
#define QUAD_LDEXP(x, e) ldexpq(x, e)
#define QUAD_FREXP(x, e) frexpq(x, e)

/* Fused multiply-add (highest precision) */
#define QUAD_FMA(x, y, z) fmaq(x, y, z)

/* Complex operations */
#define QUAD_CREAL(z) crealq(z)
#define QUAD_CIMAG(z) cimagq(z)
#define QUAD_CABS(z) cabsq(z)
#define QUAD_CARG(z) cargq(z)
#define QUAD_CONJ(z) conjq(z)
#define QUAD_CEXP(z) cexpq(z)
#define QUAD_CLOG(z) clogq(z)
#define QUAD_CSQRT(z) csqrtq(z)
#define QUAD_CSIN(z) csinq(z)
#define QUAD_CCOS(z) ccosq(z)
#define QUAD_CTAN(z) ctanq(z)

/* ====================================================================
   Conversion Functions
   ==================================================================== */

/**
 * Convert float to quad-precision
 */
static inline QUAD_FLOAT quad_from_float(float x) {
    return (QUAD_FLOAT)x;
}

/**
 * Convert double to quad-precision
 */
static inline QUAD_FLOAT quad_from_double(double x) {
    return (QUAD_FLOAT)x;
}

/**
 * Convert int to quad-precision
 */
static inline QUAD_FLOAT quad_from_int(int x) {
    return (QUAD_FLOAT)x;
}

/**
 * Convert long to quad-precision
 */
static inline QUAD_FLOAT quad_from_long(long x) {
    return (QUAD_FLOAT)x;
}

/**
 * Convert quad-precision to double (with possible precision loss)
 */
static inline double quad_to_double(QUAD_FLOAT x) {
    return (double)x;
}

/**
 * Convert quad-precision to float (with possible precision loss)
 */
static inline float quad_to_float(QUAD_FLOAT x) {
    return (float)x;
}

/* ====================================================================
   Constants
   ==================================================================== */

#define QUAD_PI M_PIq
#define QUAD_E M_Eq
#define QUAD_SQRT2 M_SQRT2q
#define QUAD_SQRT1_2 M_SQRT1_2q
#define QUAD_LN2 M_LN2q
#define QUAD_LN10 M_LN10q
#define QUAD_LOG2E M_LOG2Eq
#define QUAD_LOG10E M_LOG10Eq

/* Limits for quad-precision */
#define QUAD_MAX FLT128_MAX
#define QUAD_MIN FLT128_MIN
#define QUAD_DIG FLT128_DIG         /* ~34 decimal digits */
#define QUAD_EPSILON FLT128_EPSILON /* Smallest x such that 1.0 + x != 1.0 */
#define QUAD_MANT_DIG FLT128_MANT_DIG

/* ====================================================================
   I/O and Debugging
   ==================================================================== */

/**
 * Print quad-precision value with maximum precision
 * Usage: QUAD_PRINTF("Value: %Qg\n", value);
 */
#define QUAD_PRINTF(fmt, x) printf((fmt), (x))
#define QUAD_SPRINTF(buf, fmt, x) sprintf((buf), (fmt), (x))

/**
 * Scan quad-precision value from input
 * Usage: QUAD_SCANF("%Qg", &value);
 */
#define QUAD_SCANF(fmt, x) scanf((fmt), (x))
#define QUAD_SSCANF(buf, fmt, x) sscanf((buf), (fmt), (x))

/* ====================================================================
   High-Precision Summation with Quad

   When summing many double-precision values, accumulate in quad-precision
   for maximum accuracy, then convert back to double if needed.
   ==================================================================== */

/**
 * High-precision sum of double array
 * Accumulates in quad-precision, returns double
 */
static inline double quad_dsum(const double *x, size_t n) {
    QUAD_FLOAT sum = 0.0q;
    for (size_t i = 0; i < n; i++) {
        sum += (QUAD_FLOAT)x[i];
    }
    return (double)sum;
}

/**
 * High-precision dot product of double arrays
 * Accumulates in quad-precision, returns double
 */
static inline double quad_ddot(const double *x, const double *y, size_t n) {
    QUAD_FLOAT sum = 0.0q;
    for (size_t i = 0; i < n; i++) {
        sum += (QUAD_FLOAT)x[i] * (QUAD_FLOAT)y[i];
    }
    return (double)sum;
}

/* ====================================================================
   Precision Macros for Testing

   Use these to conditionally compile high-precision reference code
   ==================================================================== */

#ifdef USE_QUAD_PRECISION

/* Use quad-precision for internal computation */
#define COMPUTE_TYPE QUAD_FLOAT
#define COMPUTE_COMPLEX QUAD_COMPLEX

/* Use quad math functions */
#define COMPUTE_SQRT QUAD_SQRT
#define COMPUTE_ABS QUAD_ABS
#define COMPUTE_REAL(z) QUAD_CREAL(z)
#define COMPUTE_IMAG(z) QUAD_CIMAG(z)

#else

/* Fall back to double precision */
#define COMPUTE_TYPE double
#define COMPUTE_COMPLEX double _Complex

/* Use standard math functions */
#define COMPUTE_SQRT sqrt
#define COMPUTE_ABS fabs
#define COMPUTE_REAL(z) creal(z)
#define COMPUTE_IMAG(z) cimag(z)

#endif

#ifdef __cplusplus
}
#endif

#endif /* BLAS_QUAD_PRECISION_H */
