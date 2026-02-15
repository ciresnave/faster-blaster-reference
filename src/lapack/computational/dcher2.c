/* dcher2 - Hermitian rank-2 update double */
#include <blas_reference.h>
#include "blas_complex.h"
/**
 * DCHER2 - Hermitian rank-2 update
 *
 * Performs the Hermitian rank-2 update:
 *   A := alpha*x*y^H + ((__real__ alpha) - 1.0i__imag__(alpha))*y*x^H + A
 * where A is Hermitian.
 *
 * Algorithm: Symmetry-preserving rank-2 update.
 */
#include "../../../include/blas_attributes.h"
#include <math.h>
extern void zher2_(char *, int *, double *, double *, int *, double *, int *,
                   double *, int *);
LAPACK_KERNEL void dcher2_(char *uplo, int *n, double *alpha, double *x, int *incx, double *y,
             int *incy, double *a, int *lda) {
  if (!alpha || !x || !y || !a)
    return;

  /* Note: This appears to be a wrapper that should call zher2_ for complex
   * Hermitian */
  /* For real symmetric, this is equivalent to dsyr2_ */
  /* Delegate to the appropriate BLAS routine */

  zher2_(uplo, n, alpha, x, incx, y, incy, a, lda);
}

