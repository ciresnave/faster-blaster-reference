/* dgeqf2 - Unblocked QR factorization (double, level 2 BLAS)
 * Computes QR factorization using Householder reflectors without blocking */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <math.h>
#include <string.h>

extern void dlarfg_(int *, double *, double *, int *, double *);
extern void dlarf_(char *, int *, int *, double *, int *, double *, double *,
                   int *, double *);

LAPACK_KERNEL void dgeqf2_(int *m, int *n, double *a, int *lda, double *tau, double *work,
             int *info) {
  *info = 0;

  /* Validate parameters */
  if (*m < 0) {
    *info = -1;
    return;
  }
  if (*n < 0) {
    *info = -2;
    return;
  }
  if (*lda < *m) {
    *info = -4;
    return;
  }

  int k = (*m < *n) ? *m : *n;
  if (k == 0)
    return;

  /* Unblocked QR: apply Householder reflectors column by column */
  for (int i = 0; i < k; i++) {
    /* Generate Householder reflector H(i) to annihilate A(i+1:m, i) */
    int rows_below = *m - i;

    if (rows_below > 0) {
      double alpha = a[i + i * (*lda)];
      int inc = 1;

      dlarfg_(&rows_below, &alpha, &a[(i + 1) + i * (*lda)], &inc, &tau[i]);

      /* Store R(i,i) and temporarily store reflector in column */
      a[i + i * (*lda)] = alpha;

      /* Apply H(i) to A(i:m, i+1:n) from the left */
      if (i + 1 < *n) {
        int cols_right = *n - i - 1;
        char side = 'L';

        /* Set element to 1 for dlarf (reflector coefficient) */
        double saved = a[i + i * (*lda)];
        a[i + i * (*lda)] = 1.0;

        dlarf_(&side, &rows_below, &cols_right, &a[i + i * (*lda)], &inc,
               &tau[i], &a[i + (i + 1) * (*lda)], lda, work);

        /* Restore R(i,i) */
        a[i + i * (*lda)] = saved;
      }
    } else {
      tau[i] = 0.0;
    }
  }
}

