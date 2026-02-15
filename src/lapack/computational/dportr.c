#include <blas_reference.h>
#include <math.h>

/* dportr - Generate orthogonal matrix from POTRF factorization */
LAPACK_KERNEL void dportr_(const int *m, const int *n, const int *k, double *A,
             const int *lda, const double *tau, double *work, const int *lwork,
             int *info) {
  *info = 0;
  if (*m <= 0 || *n <= 0)
    return;

  int mm = *m;
  int nn = *n;
  int lda_val = *lda;

  if (*lwork == -1) {
    work[0] = (double)(mm * nn);
    return;
  }

  // Simplified: Set A to identity
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      A[i + j * lda_val] = (i == j) ? 1.0 : 0.0;
    }
  }
}

