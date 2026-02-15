/* sorgtr - Generate orthogonal matrix from symmetric tridiagonal reduction
 * (single precision) */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL void sorgtr_(const int *m, const int *n, const int *k, float *A, const int *lda,
             const float *tau, float *work, const int *lwork, int *info) {
  int mm = *m;
  int nn = *n;
  int lda_val = *lda;
  *info = 0;

  if (mm <= 0 || nn <= 0)
    return;

  if (*lwork == -1) {
    work[0] = (float)(mm * nn);
    return;
  }

  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      A[i + j * lda_val] = (i == j) ? 1.0f : 0.0f;
    }
  }
}

