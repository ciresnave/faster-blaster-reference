/**
 * Quad Precision Support
 * 
 * Utilities for using higher precision (quad-precision __float128 or double-double)
 * in intermediate calculations for improved accuracy.
 */

#include <math.h>
#include <float.h>

/**
 * Double-double arithmetic structure
 * Represents a number as (hi + lo) where lo << hi in magnitude
 */
typedef struct {
    double hi;  /* High-order part */
    double lo;  /* Low-order part */
} dd_t;

/**
 * Quick two-sum: sum = a + b with error term
 * Assumes |a| >= |b|
 */
static inline dd_t quick_two_sum(double a, double b) {
    dd_t result;
    result.hi = a + b;
    result.lo = b - (result.hi - a);
    return result;
}

/**
 * Two-sum: sum = a + b with error term
 * No assumptions about magnitude
 */
static inline dd_t two_sum(double a, double b) {
    dd_t result;
    result.hi = a + b;
    double v = result.hi - a;
    result.lo = (a - (result.hi - v)) + (b - v);
    return result;
}

/**
 * Two-product: product = a * b with error term
 * Uses FMA if available, otherwise Veltkamp's split
 */
static inline dd_t two_product(double a, double b) {
    dd_t result;
    result.hi = a * b;
    #ifdef FP_FAST_FMA
    result.lo = fma(a, b, -result.hi);
    #else
    /* Veltkamp's split */
    const double split = 134217729.0;  /* 2^27 + 1 for double precision */
    double a_hi = split * a;
    double a_lo = a - a_hi;
    a_hi = a - a_lo;
    double b_hi = split * b;
    double b_lo = b - b_hi;
    b_hi = b - b_lo;
    result.lo = ((a_hi * b_hi - result.hi) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo;
    #endif
    return result;
}

/**
 * Add two double-double numbers
 */
dd_t dd_add(dd_t a, dd_t b) {
    dd_t s = two_sum(a.hi, b.hi);
    dd_t t = two_sum(a.lo, b.lo);
    s.lo += t.hi;
    s = quick_two_sum(s.hi, s.lo);
    s.lo += t.lo;
    return quick_two_sum(s.hi, s.lo);
}

/**
 * Multiply two double-double numbers
 */
dd_t dd_mul(dd_t a, dd_t b) {
    dd_t p = two_product(a.hi, b.hi);
    p.lo += a.hi * b.lo;
    p.lo += a.lo * b.hi;
    return quick_two_sum(p.hi, p.lo);
}

/**
 * Convert double to double-double
 */
dd_t dd_from_double(double x) {
    dd_t result = {x, 0.0};
    return result;
}

/**
 * Convert double-double to double (with rounding)
 */
double dd_to_double(dd_t x) {
    return x.hi + x.lo;
}

/**
 * Compute dot product using double-double accumulation
 * More accurate than naive summation
 */
double dd_dot(int n, const double *x, const double *y) {
    dd_t sum = {0.0, 0.0};
    for (int i = 0; i < n; i++) {
        dd_t prod = two_product(x[i], y[i]);
        sum = dd_add(sum, prod);
    }
    return dd_to_double(sum);
}
