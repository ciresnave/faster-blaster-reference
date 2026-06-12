#ifndef COMPLEX_MATH_BUILTINS_H
#define COMPLEX_MATH_BUILTINS_H

/* 
   CRITICAL: Prevent Windows SDK <complex.h> from being included
   This MUST come before any includes that might pull in complex.h
*/
#define _COMPLEX_H_
#define __COMPLEX_DEFINED

/*
   CRITICAL DESIGN:
   - NO system headers included (especially NOT <math.h> or <complex.h> - Windows SDK versions)
   - Instead, forward declare ONLY the C standard math functions we need
   - This gives us complete control over the complex math API
   - All real math (hypot, sin, cos, etc.) functions are linked from libc
   - This header IS the math.h replacement: all source files include this instead
*/

/* Forward declarations for C standard math library functions
   These are standard C functions that don't require explicit includes
   Clang and the linker will resolve these from the C standard library */
extern float hypotf(float x, float y);
extern double hypot(double x, double y);
extern float atan2f(float y, float x);
extern double atan2(double y, double x);
extern float atanf(float x);
extern double atan(double x);
extern float asinf(float x);
extern double asin(double x);
extern float acosf(float x);
extern double acos(double x);
extern float sinf(float x);
extern double sin(double x);
extern float cosf(float x);
extern double cos(double x);
extern float tanhf(float x);
extern double tanh(double x);
extern float sinhf(float x);
extern double sinh(double x);
extern float coshf(float x);
extern double cosh(double x);
extern float sqrtf(float x);
extern double sqrt(double x);
extern float expf(float x);
extern double exp(double x);
extern float logf(float x);
extern double log(double x);
extern float log10f(float x);
extern double log10(double x);
extern float log2f(float x);
extern double log2(double x);
extern float fabsf(float x);
extern double fabs(double x);
extern float fminf(float x, float y);
extern float fmaxf(float x, float y);
extern double fmin(double x, double y);
extern double fmax(double x, double y);
extern float floorf(float x);
extern double floor(double x);
extern float ceilf(float x);
extern double ceil(double x);
extern float powf(float x, float y);
extern double pow(double x, double y);
extern float copysignf(float x, float y);
extern double copysign(double x, double y);
extern float tanf(float x);
extern double tan(double x);
extern float cbrtf(float x);
extern double cbrt(double x);
extern float asinhf(float x);
extern double asinh(double x);
extern float acoshf(float x);
extern double acosh(double x);
extern float atanhf(float x);
extern double atanh(double x);
extern float exp2f(float x);
extern double exp2(double x);
extern float erff(float x);
extern double erf(double x);
extern float erfcf(float x);
extern double erfc(double x);
extern double tgamma(double x);
extern float tgammaf(float x);
extern double lgamma(double x);
extern float lgammaf(float x);
extern float roundf(float x);
extern double round(double x);
extern float truncf(float x);
extern double trunc(double x);
extern float remainderf(float x, float y);
extern double remainder(double x, double y);
extern float fmodf(float x, float y);
extern double fmod(double x, double y);
extern float ldexpf(float x, int exp);
extern double ldexp(double x, int exp);
extern float log1pf(float x);
extern double log1p(double x);
extern float expm1f(float x);
extern double expm1(double x);
extern float frexpf(float x, int *exp);
extern double frexp(double x, int *exp);
extern float modff(float x, float *iptr);
extern double modf(double x, double *iptr);
extern float scalbnf(float x, int n);
extern double scalbn(double x, int n);
extern float logbf(float x);
extern double logb(double x);
extern int ilogbf(float x);
extern int ilogb(double x);
extern float nextafterf(float x, float y);
extern double nextafter(double x, double y);
extern float fdimf(float x, float y);
extern double fdim(double x, double y);
extern float fmaf(float x, float y, float z);
extern double fma(double x, double y, double z);
extern float rintf(float x);
extern double rint(double x);
extern float nearbyintf(float x);
extern double nearbyint(double x);
extern long int lroundf(float x);
extern long int lround(double x);
extern long long int llroundf(float x);
extern long long int llround(double x);
extern long int lrintf(float x);
extern long int lrint(double x);
extern long long int llrintf(float x);
extern long long int llrint(double x);
extern float significandf(float x);
extern double significand(double x);
/* Complex math functions */
extern float _Complex ctanf(float _Complex z);
extern double _Complex ctan(double _Complex z);
extern float _Complex ctanhf(float _Complex z);
extern double _Complex ctanh(double _Complex z);
extern float _Complex casinhf(float _Complex z);
extern double _Complex casinh(double _Complex z);
extern float _Complex cacoshf(float _Complex z);
extern double _Complex cacosh(double _Complex z);
extern float _Complex catanhf(float _Complex z);
extern double _Complex catanh(double _Complex z);
extern float _Complex cacosf(float _Complex z);
extern double _Complex cacos(double _Complex z);
extern float _Complex catanf(float _Complex z);
extern double _Complex catan(double _Complex z);

/* Standard C constants and macros (normally in <stddef.h>, <float.h>, <math.h>) */
#ifndef NULL
#define NULL ((void *)0)
#endif

/* IEEE 754 special values */
#ifndef INFINITY
#define INFINITY (__builtin_inf())
#endif
#ifndef NAN
#define NAN (__builtin_nan(""))
#endif

/* FP_* classification constants (for fpclassify) */
#ifndef FP_NAN
#define FP_NAN 0
#endif
#ifndef FP_INFINITE
#define FP_INFINITE 1
#endif
#ifndef FP_NORMAL
#define FP_NORMAL 2
#endif
#ifndef FP_SUBNORMAL
#define FP_SUBNORMAL 3
#endif
#ifndef FP_ZERO
#define FP_ZERO 4
#endif

/* IEEE 754 classification macros (normally in <math.h>)
   Clang provides built-in support for these */
#ifndef isnan
#define isnan(x) __builtin_isnan(x)
#endif
#ifndef isinf
#define isinf(x) __builtin_isinf(x)
#endif
#ifndef isfinite
#define isfinite(x) __builtin_isfinite(x)
#endif
#ifndef isnormal
#define isnormal(x) __builtin_isnormal(x)
#endif
#ifndef fpclassify
#define fpclassify(x) __builtin_fpclassify(FP_NAN, FP_INFINITE, FP_NORMAL, FP_SUBNORMAL, FP_ZERO, x)
#endif

/* <float.h> constants — IEEE 754 limits and epsilons */
#ifndef FLT_EPSILON
#define FLT_EPSILON 1.192092896e-07f
#endif
#ifndef DBL_EPSILON
#define DBL_EPSILON 2.2204460492503131e-16
#endif
#ifndef LDBL_EPSILON
#define LDBL_EPSILON 1.084202172485504434e-19L
#endif
#ifndef FLT_MAX
#define FLT_MAX 3.402823466e+38f
#endif
#ifndef DBL_MAX
#define DBL_MAX 1.7976931348623157e+308
#endif
#ifndef FLT_MIN
#define FLT_MIN 1.175494351e-38f
#endif
#ifndef DBL_MIN
#define DBL_MIN 2.2250738585072014e-308
#endif
#ifndef FLT_MIN_EXP
#define FLT_MIN_EXP (-125)
#endif
#ifndef FLT_MAX_EXP
#define FLT_MAX_EXP 128
#endif
#ifndef DBL_MIN_EXP
#define DBL_MIN_EXP (-1021)
#endif
#ifndef DBL_MAX_EXP
#define DBL_MAX_EXP 1024
#endif
#ifndef FLT_RADIX
#define FLT_RADIX 2
#endif

/* <complex.h> macro alias — enables 'float complex'/'double complex' notation */
#ifndef complex
#define complex _Complex
#endif

/* <ctype.h> forward declaration — only toupper is used in this codebase */
extern int toupper(int c);

/* ============================================================================
   STANDALONE COMPLEX MATH LIBRARY (C23 Native _Complex)
   
   This library provides complex mathematical functions using ONLY:
   1. Clang __real__ and __imag__ intrinsics for component access
   2. __builtin_complex() for construction
   3. Standard C math functions (forward declared above)
   
   NO dependency on Windows SDK <complex.h>
   ============================================================================ */

/* ============================================================================
   COMPONENT ACCESS & CONSTRUCTION  
   ============================================================================ */

static inline float crealf(float _Complex z) {
    return __real__(z);
}

static inline float cimagf(float _Complex z) {
    return __imag__(z);
}

static inline double creal(double _Complex z) {
    return __real__(z);
}

static inline double cimag(double _Complex z) {
    return __imag__(z);
}

static inline float _Complex csetf(float real, float imag) {
    return __builtin_complex((double)real, (double)imag);
}

static inline double _Complex cset(double real, double imag) {
    return __builtin_complex(real, imag);
}

/* ============================================================================
   MAGNITUDE & ABSOLUTE VALUE
   ============================================================================ */

static inline float cabsf(float _Complex z) {
    return hypotf(__real__(z), __imag__(z));
}

static inline double cabs(double _Complex z) {
    return hypot(__real__(z), __imag__(z));
}

/* ============================================================================
   PHASE/ARGUMENT
   ============================================================================ */

static inline float cargf(float _Complex z) {
    return atan2f(__imag__(z), __real__(z));
}

static inline double carg(double _Complex z) {
    return atan2(__imag__(z), __real__(z));
}

/* ============================================================================
   CONJUGATE
   ============================================================================ */

static inline float _Complex conjf(float _Complex z) {
    return __builtin_complex((double)__real__(z), -(double)__imag__(z));
}

static inline double _Complex conj(double _Complex z) {
    return __builtin_complex(__real__(z), -__imag__(z));
}

/* ============================================================================
   EXPONENTIAL: exp(a + bi) = e^a * (cos(b) + i*sin(b))
   ============================================================================ */

static inline float _Complex cexpf(float _Complex z) {
    float a = __real__(z);
    float b = __imag__(z);
    float exp_a = expf(a);
    return __builtin_complex((double)(exp_a * cosf(b)), (double)(exp_a * sinf(b)));
}

static inline double _Complex cexp(double _Complex z) {
    double a = __real__(z);
    double b = __imag__(z);
    double exp_a = exp(a);
    return __builtin_complex(exp_a * cos(b), exp_a * sin(b));
}

/* ============================================================================
   LOGARITHM: log(a + bi) = log(|z|) + i*arg(z)
   ============================================================================ */

static inline float _Complex clogf(float _Complex z) {
    float mag = cabsf(z);
    float arg = atan2f(__imag__(z), __real__(z));
    return __builtin_complex((double)logf(mag), (double)arg);
}

static inline double _Complex clog(double _Complex z) {
    double mag = cabs(z);
    double arg = atan2(__imag__(z), __real__(z));
    return __builtin_complex(log(mag), arg);
}

/* ============================================================================
   SQUARE ROOT: sqrt(a + bi) = sqrt((|z|+a)/2) + i*sign(b)*sqrt((|z|-a)/2)
   ============================================================================ */

static inline float _Complex csqrtf(float _Complex z) {
    float a = __real__(z);
    float b = __imag__(z);
    float mag = cabsf(z);
    float real_part = sqrtf((mag + a) / 2.0F);
    float imag_part = sqrtf((mag - a) / 2.0F);
    if (b < 0.0F) {
        imag_part = -imag_part;
    }
    return __builtin_complex((double)real_part, (double)imag_part);
}

static inline double _Complex csqrt(double _Complex z) {
    double a = __real__(z);
    double b = __imag__(z);
    double mag = cabs(z);
    double real_part = sqrt((mag + a) / 2.0);
    double imag_part = sqrt((mag - a) / 2.0);
    if (b < 0.0) {
        imag_part = -imag_part;
    }
    return __builtin_complex(real_part, imag_part);
}

/* ============================================================================
   SINE: sin(a + bi) = sin(a)*cosh(b) + i*cos(a)*sinh(b)
   ============================================================================ */

static inline float _Complex csinf(float _Complex z) {
    float a = __real__(z);
    float b = __imag__(z);
    float real = sinf(a) * coshf(b);
    float imag = cosf(a) * sinhf(b);
    return __builtin_complex((double)real, (double)imag);
}

static inline double _Complex csin(double _Complex z) {
    double a = __real__(z);
    double b = __imag__(z);
    double real = sin(a) * cosh(b);
    double imag = cos(a) * sinh(b);
    return __builtin_complex(real, imag);
}

/* ============================================================================
   COSINE: cos(a + bi) = cos(a)*cosh(b) - i*sin(a)*sinh(b)
   ============================================================================ */

static inline float _Complex ccosf(float _Complex z) {
    float a = __real__(z);
    float b = __imag__(z);
    float real = cosf(a) * coshf(b);
    float imag = -sinf(a) * sinhf(b);
    return __builtin_complex((double)real, (double)imag);
}

static inline double _Complex ccos(double _Complex z) {
    double a = __real__(z);
    double b = __imag__(z);
    double real = cos(a) * cosh(b);
    double imag = -sin(a) * sinh(b);
    return __builtin_complex(real, imag);
}

/* ============================================================================
   INVERSE SINE: asin(z) = -i*log(i*z + sqrt(1-z^2))
   ============================================================================ */

static inline float _Complex casinf(float _Complex z) {
    float real_z = __real__(z);
    float imag_z = __imag__(z);
    float _Complex iz = __builtin_complex(-(double)imag_z, (double)real_z);
    float _Complex z_sq = __builtin_complex(
        (double)((real_z * real_z) - (imag_z * imag_z)),
        (double)(2.0F * real_z * imag_z)
    );
    float _Complex one_minus_z_sq = __builtin_complex(
        (double)(1.0F - __real__(z_sq)),
        -(double)__imag__(z_sq)
    );
    float _Complex sqrt_term = csqrtf(one_minus_z_sq);
    float _Complex log_arg = __builtin_complex(
        (double)(__real__(iz) + __real__(sqrt_term)),
        (double)(__imag__(iz) + __imag__(sqrt_term))
    );
    float _Complex result = clogf(log_arg);
    return __builtin_complex((double)__imag__(result), -(double)__real__(result));
}

static inline double _Complex casin(double _Complex z) {
    double real_z = __real__(z);
    double imag_z = __imag__(z);
    double _Complex iz = __builtin_complex(-imag_z, real_z);
    double _Complex z_sq = __builtin_complex(
        (real_z * real_z) - (imag_z * imag_z),
        2.0 * real_z * imag_z
    );
    double _Complex one_minus_z_sq = __builtin_complex(1.0 - __real__(z_sq), -__imag__(z_sq));
    double _Complex sqrt_term = csqrt(one_minus_z_sq);
    double _Complex log_arg = __builtin_complex(
        __real__(iz) + __real__(sqrt_term),
        __imag__(iz) + __imag__(sqrt_term)
    );
    double _Complex result = clog(log_arg);
    return __builtin_complex(__imag__(result), -__real__(result));
}

/* ============================================================================
   HYPERBOLIC SINE: sinh(z) = (exp(z) - exp(-z))/2
   ============================================================================ */

static inline float _Complex csinhf(float _Complex z) {
    float _Complex exp_z = cexpf(z);
    float _Complex exp_neg_z = cexpf(__builtin_complex(-(double)__real__(z), -(double)__imag__(z)));
    return __builtin_complex(
        (double)((__real__(exp_z) - __real__(exp_neg_z)) / 2.0F),
        (double)((__imag__(exp_z) - __imag__(exp_neg_z)) / 2.0F)
    );
}

static inline double _Complex csinh(double _Complex z) {
    double _Complex exp_z = cexp(z);
    double _Complex exp_neg_z = cexp(__builtin_complex(-__real__(z), -__imag__(z)));
    return __builtin_complex(
        (__real__(exp_z) - __real__(exp_neg_z)) / 2.0,
        (__imag__(exp_z) - __imag__(exp_neg_z)) / 2.0
    );
}

/* ============================================================================
   HYPERBOLIC COSINE: cosh(z) = (exp(z) + exp(-z))/2
   ============================================================================ */

static inline float _Complex ccoshf(float _Complex z) {
    float _Complex exp_z = cexpf(z);
    float _Complex exp_neg_z = cexpf(__builtin_complex(-(double)__real__(z), -(double)__imag__(z)));
    return __builtin_complex(
        (double)((__real__(exp_z) + __real__(exp_neg_z)) / 2.0F),
        (double)((__imag__(exp_z) + __imag__(exp_neg_z)) / 2.0F)
    );
}

static inline double _Complex ccosh(double _Complex z) {
    double _Complex exp_z = cexp(z);
    double _Complex exp_neg_z = cexp(__builtin_complex(-__real__(z), -__imag__(z)));
    return __builtin_complex(
        (__real__(exp_z) + __real__(exp_neg_z)) / 2.0,
        (__imag__(exp_z) + __imag__(exp_neg_z)) / 2.0
    );
}

/* ============================================================================
   POWER: z^w = exp(w * log(z))
   ============================================================================ */

static inline float _Complex cpowf(float _Complex z, float _Complex w) {
    float _Complex log_z = clogf(z);
    float real_w = __real__(w);
    float imag_w = __imag__(w);
    float real_log_z = __real__(log_z);
    float imag_log_z = __imag__(log_z);
    float real_part = (real_w * real_log_z) - (imag_w * imag_log_z);
    float imag_part = (real_w * imag_log_z) + (imag_w * real_log_z);
    return cexpf(__builtin_complex((double)real_part, (double)imag_part));
}

static inline double _Complex cpow(double _Complex z, double _Complex w) {
    double _Complex log_z = clog(z);
    double real_w = __real__(w);
    double imag_w = __imag__(w);
    double real_log_z = __real__(log_z);
    double imag_log_z = __imag__(log_z);
    double real_part = (real_w * real_log_z) - (imag_w * imag_log_z);
    double imag_part = (real_w * imag_log_z) + (imag_w * real_log_z);
    return cexp(__builtin_complex(real_part, imag_part));
}

/* _Complex_I: float imaginary unit (= 0 + 1i).
 * Normally defined by <complex.h> but we block the system <complex.h>
 * to avoid Windows SDK struct-based complex conflicts.
 * __builtin_complex is a Clang/GCC built-in, always available. */
#ifndef _Complex_I
#  define _Complex_I (__builtin_complex(0.0f, 1.0f))
#endif

#endif /* COMPLEX_MATH_BUILTINS_H */
