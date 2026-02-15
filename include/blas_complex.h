#ifndef BLAS_COMPLEX_H
#define BLAS_COMPLEX_H

#include <complex.h> /* C23 enhanced complex number support with IEEE 754-2008 compliance */
#include <math.h>
#include <stddef.h>

/* Windows SDK compatibility layer for C23 complex types
 * Windows SDK's complex.h expects struct types but we use C23 native _Complex.
 * Undefine and redefine cabs/conj to work with our types using component access.
 */
#ifdef _WIN32
#undef cabs
#undef cabsf
#undef conj
#undef conjf
#undef creal
#undef crealf
#undef cimag
#undef cimagf
#define cabs(z) __builtin_sqrt(__builtin_creal(z) * __builtin_creal(z) + __builtin_cimag(z) * __builtin_cimag(z))
#define cabsf(z) __builtin_sqrtf(__builtin_crealf(z) * __builtin_crealf(z) + __builtin_cimagf(z) * __builtin_cimagf(z))
#define conj(z) ((__typeof__(z))(__builtin_complex(__builtin_creal(z), -__builtin_cimag(z))))
#define conjf(z) ((__typeof__(z))(__builtin_complex(__builtin_crealf(z), -__builtin_cimagf(z))))
#define creal(z) __builtin_creal(z)
#define crealf(z) __builtin_crealf(z)
#define cimag(z) __builtin_cimag(z)
#define cimagf(z) __builtin_cimagf(z)
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   Native C23 Complex Number Types

   C23 provides enhanced complex number support with:
   - Full IEEE 754-2008 compliance for complex arithmetic
   - Better error handling via floating-point exceptions
   - Consistent infinity and NaN handling
   - Feature test macro: __STDC_IEC_60559_COMPLEX__

   Standard types available:
   - float complex (or float _Complex)
   - double complex (or double _Complex)
   - long double complex (or long double _Complex)

   Operators supported:
   - Standard arithmetic: +, -, *, /
   - Comparison, assignment, etc.
   - __real__(z) and __imag__(z) for component access
   ==================================================================== */

typedef float _Complex float_complex;
typedef double _Complex double_complex;

/* C23 feature detection */
#ifdef __STDC_IEC_60559_COMPLEX__
#define BLAS_HAS_C23_COMPLEX 1
#endif

#ifdef __cplusplus
}
#endif

#endif /* BLAS_COMPLEX_H */
