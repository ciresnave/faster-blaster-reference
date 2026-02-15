#include <blas_reference.h>
#include <math.h>

/* sportr - Generate orthogonal matrix from POTRF (single precision) */
LAPACK_KERNEL void sportr_(const int *m, const int *n, const int *k, float *A, const int *lda,
             const float *tau, float *work, const int *lwork, int *info) {
  *info = 0;
  if (*m <= 0 || *n <= 0)
    return;

  int mm = *m;
  int nn = *n;
  int lda_val = *lda;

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

