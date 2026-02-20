#ifndef BLAS_COMPLEX_H
#define BLAS_COMPLEX_H

/* Minimal C23 complex types support
 * DO NOT include <complex.h> - Windows SDK version is struct-based, incompatible with C23 native _Complex
 * BLAS files use C99/C23 native _Complex directly and call Clang's intrinsic functions.
 */

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Native C23 Complex Number Types */
typedef float _Complex float_complex;
typedef double _Complex double_complex;

/* Clang compiler built-in complex math intrinsics
 * These are part of Clang's built-in library for C99/C23 native _Complex types.
 * We declare them here so files can call them without "undeclared function" warnings.
 */
double cabs(double _Complex x);
float cabsf(float _Complex x);
double creal(double _Complex x);
float crealf(float _Complex x);
double cimag(double _Complex x);
float cimagf(float _Complex x);

/* C23 feature detection */
#ifdef __STDC_IEC_60559_COMPLEX__
#define BLAS_HAS_C23_COMPLEX 1
#endif

#ifdef __cplusplus
}
#endif

#endif /* BLAS_COMPLEX_H */

