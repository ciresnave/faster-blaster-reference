#ifndef BLAS_COMPLEX_H
#define BLAS_COMPLEX_H

/* Minimal C23 complex types support
 * DO NOT include <complex.h> - Windows SDK version is struct-based, incompatible with C23 native _Complex
 * BLAS files use C99/C23 native _Complex directly and call Clang's intrinsic functions.
 */

#include <stddef.h>
#include "complex_math_builtins.h"  /* Custom complex math library (cabs, creal, cimag, etc.) */

#ifdef __cplusplus
extern "C" {
#endif

/* Native C23 Complex Number Types */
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



