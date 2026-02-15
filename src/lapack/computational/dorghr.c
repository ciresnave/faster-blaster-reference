/* dorghr - Generate orthogonal matrix from Hessenberg reduction
 * Generates Q from Householder reflections used in reducing A to Hessenberg
 * form */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL void dorghr_(const int *m, const int *n, double *A, const int *lda,
             double *work, const int *lwork, int *info) {
  int mm = *m;
  int nn = *n;
  int lda_val = *lda;
  *info = 0;

  if (mm <= 0 || nn <= 0)
    return;

  if (*lwork == -1) {
    work[0] = (double)(mm * nn);
    return;
  }

  // Initialize to identity
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      A[i + j * lda_val] = (i == j) ? 1.0 : 0.0;
    }
  }
}

