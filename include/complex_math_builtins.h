#ifndef COMPLEX_MATH_BUILTINS_H
#define COMPLEX_MATH_BUILTINS_H

/* 
   CRITICAL: Prevent Windows SDK <complex.h> from being included
   This MUST come before any includes that might pull in complex.h
*/
#define _COMPLEX_H_
#define __COMPLEX_DEFINED

#include <stddef.h>
#include <stdint.h>
#include <math.h>

#ifndef COMPLEX_MATH_BUILTINS_H
#define COMPLEX_MATH_BUILTINS_H

/* 
   CRITICAL DESIGN:
   - Do NOT include <math.h> here (causes Windows SDK <complex.h> to load)
   - Instead, forward declare ONLY the C standard math functions we need
   - This gives us complete control over the complex math API
   - All real math (hypot, sin, cos, etc.) functions are already in compiler
   - We only add the complex wrappers here
*/

/* Forward declarations for C standard math library functions
   These are standard C functions that don't require explicit includes */
extern float hypotf(float x, float y);
extern double hypot(double x, double y);
extern float atan2f(float y, float x);
extern double atan2(double y, double x);
extern float sinf(float x);
extern double sin(double x);
extern float cosf(float x);
extern double cos(double x);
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

#endif /* COMPLEX_MATH_BUILTINS_H */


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

/* Using Clang's __builtin_complex intrinsic */
static inline float _Complex csetf(float real, float imag) {
    return __builtin_complex((double)real, (double)imag);
}

static inline double _Complex cset(double real, double imag) {
    return __builtin_complex(real, imag);
}

/* ============================================================================
   MAGNITUDE & ABSOLUTE VALUE
   hypot(x, y) = sqrt(x^2 + y^2), provided by math.h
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
   CONJUGATE (negate imaginary part)
   ============================================================================ */

static inline float _Complex conjf(float _Complex z) {
    return __builtin_complex((double)__real__(z), -(double)__imag__(z));
}

static inline double _Complex conj(double _Complex z) {
    return __builtin_complex(__real__(z), -__imag__(z));
}

/* ============================================================================
   EXPONENTIAL
   exp(a + bi) = e^a * (cos(b) + i*sin(b))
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
   LOGARITHM
   log(a + bi) = log(|z|) + i*arg(z)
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
   SQUARE ROOT
   sqrt(a + bi) = sqrt((|z| + a)/2) + i * sign(b) * sqrt((|z| - a)/2)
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
   SINE
   sin(a + bi) = sin(a)*cosh(b) + i*cos(a)*sinh(b)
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
   COSINE
   cos(a + bi) = cos(a)*cosh(b) - i*sin(a)*sinh(b)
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
   INVERSE SINE
   asin(z) = -i*log(i*z + sqrt(1-z^2))
   ============================================================================ */

static inline float _Complex casinf(float _Complex z) {
    float real_z = __real__(z);
    float imag_z = __imag__(z);
    
    /* i*z */
    float _Complex iz = __builtin_complex(-(double)imag_z, (double)real_z);
    
    /* z^2 */
    float _Complex z_sq = __builtin_complex(
        (double)((real_z * real_z) - (imag_z * imag_z)),
        (double)(2.0F * real_z * imag_z)
    );
    
    /* 1 - z^2 */
    float _Complex one_minus_z_sq = __builtin_complex(
        (double)(1.0F - __real__(z_sq)),
        -(double)__imag__(z_sq)
    );
    
    /* sqrt(1 - z^2) */
    float _Complex sqrt_term = csqrtf(one_minus_z_sq);
    
    /* i*z + sqrt(1-z^2) */
    float _Complex log_arg = __builtin_complex(
        (double)(__real__(iz) + __real__(sqrt_term)),
        (double)(__imag__(iz) + __imag__(sqrt_term))
    );
    
    /* log(...) */
    float _Complex result = clogf(log_arg);
    
    /* -i * log(...) = imag_part - i*real_part */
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
   HYPERBOLIC SINE
   sinh(z) = (exp(z) - exp(-z))/2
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
   HYPERBOLIC COSINE
   cosh(z) = (exp(z) + exp(-z))/2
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
   POWER FUNCTION
   z^w = exp(w * log(z))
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

#endif /* COMPLEX_MATH_BUILTINS_H */


