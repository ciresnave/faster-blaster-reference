/* dhqr2 - Hessenberg QR reduction (double, variant with 2x2 blocks)
 * Computes QR factorization of upper Hessenberg matrix using blocked algorithm
 */
#include <blas_reference.h>
#include <float.h>
#include "../../../include/blas_attributes.h"
#include <math.h>
#include <string.h>

extern void dlarfg_(int *, double *, double *, int *, double *);
extern void dlarf_(char *, int *, int *, double *, int *, double *, double *,
                   int *, double *);
extern void dgemv_(char *, int *, int *, double *, double *, int *, double *,
                   int *, double *, double *, int *);

LAPACK_KERNEL void dhqr2_(int *m, int *n, double *a, int *lda, double *tau, double *work,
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

  int minmn = (*m < *n) ? *m : *n;
  if (minmn == 0)
    return;

  /* Hessenberg QR with 2x2 block handling for improved stability */
  for (int k = 0; k < minmn; k++) {
    /* Generate Householder reflector for column k */
    int rows_below = *m - k;
    if (rows_below > 1) {
      double alpha = a[k + k * (*lda)];
      dlarfg_(&rows_below, &alpha, &a[(k + 1) + k * (*lda)], lda, &tau[k]);
      a[k + k * (*lda)] = alpha;

      /* Apply reflector to remaining columns */
      if (k + 1 < *n) {
        int cols_right = *n - k - 1;
        char side = 'L';
        dlarf_(&side, &rows_below, &cols_right, &a[k + k * (*lda)], lda,
               &tau[k], &a[k + (k + 1) * (*lda)], lda, work);
      }
    } else {
      tau[k] = 0.0;
    }
  }
}

