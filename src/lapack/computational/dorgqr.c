/* dorgqr - Generate orthogonal matrix Q from QR factorization (double
 * precision) */
#include <blas_reference.h>
#include <math.h>
#include <string.h>

LAPACK_KERNEL void dorgqr_(const int *m, const int *n, const int *k, double *A,
             const int *lda, const double *tau, double *work, const int *lwork,
             int *info) {
  int i, j, l, ib, iws;
  double aii, sum;
  int nb = 32; /* Block size */

  *info = 0;

  /* Validate inputs */
  if (*m < 0) {
    *info = -1;
    return;
  }
  if (*n < 0 || *n > *m) {
    *info = -2;
    return;
  }
  if (*k < 0 || *k > *n) {
    *info = -3;
    return;
  }
  if (*lda < (*m > 1 ? *m : 1)) {
    *info = -5;
    return;
  }

  /* lwork query */
  if (*lwork == -1) {
    work[0] = (double)(*n > 1 ? (*n * 32) : 1);
    return;
  }

  if (*lwork < (*n > 1 ? *n : 1)) {
    *info = -8;
    return;
  }
  if (*m == 0 || *n == 0)
    return;

  /* Initialize Q to identity matrix (columns k to n-1 are zero columns) */
  for (j = 0; j < *n; j++) {
    for (i = 0; i < *m; i++) {
      A[i + j * *lda] = (i == j && j < *k) ? A[i + j * *lda] : 0.0;
    }
  }

  /* Build Q one block at a time from right to left */
  for (ib = ((*n - 1) / nb) * nb; ib >= 0; ib -= nb) {
    int ie = (ib + nb < *n) ? (ib + nb) : *n;

    if (ib > 0) {
      /* Zero out A[ib:m, 0:ib] */
      for (j = 0; j < ib; j++) {
        for (i = ib; i < *m; i++) {
          A[i + j * *lda] = 0.0;
        }
      }
    }

    /* Apply reflectors from columns ib to ie-1 */
    for (l = ie - 1; l >= ib && l < *k; l--) {
      if (tau[l] == 0.0)
        continue;

      aii = A[l + l * *lda];
      A[l + l * *lda] = 1.0;

      /* Apply H_l to A[l:m, l:n] */
      for (j = l; j < *n; j++) {
        sum = 0.0;
        for (i = l; i < *m; i++) {
          sum += A[i + l * *lda] * A[i + j * *lda];
        }
        sum *= tau[l];

        for (i = l; i < *m; i++) {
          A[i + j * *lda] -= sum * A[i + l * *lda];
        }
      }

      A[l + l * *lda] = aii;
    }
  }
}

