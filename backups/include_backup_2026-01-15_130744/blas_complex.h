#ifndef BLAS_COMPLEX_H
#define BLAS_COMPLEX_H

#include <stddef.h>
#include <math.h>
#include <complex.h>  /* C23 enhanced complex number support with IEEE 754-2008 compliance */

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
