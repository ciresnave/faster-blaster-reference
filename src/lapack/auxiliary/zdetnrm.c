/* zdetnrm - Compute determinant norm */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zdetnrm_(int *n, double *a, int *lda, double *det) {
  if (!n || !a || !lda || !det)
    return;

  int nn = *n, ld = *lda;

  // Compute product of diagonal elements (after factorization)
  // det(A) = prod(diag(U)) for triangular matrix
  double det_re = 1.0, det_im = 0.0;

  for (int i = 0; i < nn; i++) {
    int idx = 2 * (i + i * ld);
    double d_re = a[idx], d_im = a[idx + 1];

    // Complex multiplication: (det_re + i*det_im) * (d_re + i*d_im)
    double new_re = det_re * d_re - det_im * d_im;
    double new_im = det_re * d_im + det_im * d_re;
    det_re = new_re;
    det_im = new_im;
  }

  // Return magnitude |det|
  *det = sqrt(det_re * det_re + det_im * det_im);
}


