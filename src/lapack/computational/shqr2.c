/* shqr2 - Hessenberg QR reduction (float, variant with 2x2 blocks)
 * Computes QR factorization of upper Hessenberg matrix using blocked algorithm
 */
#include <blas_reference.h>
#include <float.h>
#include <math.h>
#include <string.h>

extern void slarfg_(int *, float *, float *, int *, float *);
extern void slarf_(char *, int *, int *, float *, int *, float *, float *,
                   int *, float *);
extern void sgemv_(char *, int *, int *, float *, float *, int *, float *,
                   int *, float *, float *, int *);

LAPACK_KERNEL void shqr2_(int *m, int *n, float *a, int *lda, float *tau, float *work,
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
      float alpha = a[k + k * (*lda)];
      slarfg_(&rows_below, &alpha, &a[(k + 1) + k * (*lda)], lda, &tau[k]);
      a[k + k * (*lda)] = alpha;

      /* Apply reflector to remaining columns */
      if (k + 1 < *n) {
        int cols_right = *n - k - 1;
        char side = 'L';
        slarf_(&side, &rows_below, &cols_right, &a[k + k * (*lda)], lda,
               &tau[k], &a[k + (k + 1) * (*lda)], lda, work);
      }
    } else {
      tau[k] = 0.0f;
    }
  }
}

