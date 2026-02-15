/* dgeqfb - Blocked QR factorization (double)
 * Computes QR using blocked algorithm with explicit T factor storage */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <math.h>
#include <string.h>

extern void dgeqr2_(int *, int *, double *, int *, double *, double *, int *);
extern void dlarft_(char *, char *, int *, int *, double *, int *, double *,
                    double *, int *);
extern void dlarfb_(char *, char *, char *, char *, int *, int *, int *,
                    double *, int *, double *, int *, double *, int *, double *,
                    int *);

LAPACK_KERNEL void dgeqfb_(int *m, int *n, double *a, int *lda, double *t, int *ldt,
             double *work, int *lwork, int *info) {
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
  if (*ldt < k) {
    *info = -6;
    return;
  }

  /* Workspace query */
  if (*lwork == -1) {
    work[0] = (double)(k * 32); /* Optimal blocksize */
    return;
  }

  if (k == 0)
    return;

  /* Use simple unblocked algorithm (dgeqr2) for small sizes */
  if (k <= 32) {
    dgeqr2_(m, n, a, lda, t, work, info);
    return;
  }

  /* Blocked QR: process matrix in blocks */
  int nb = 32;       /* Block size */
  char storev = 'C'; /* Column-wise storage */
  char direct = 'F'; /* Forward direction */

  for (int i = 0; i < k; i += nb) {
    int ib = (i + nb < k) ? nb : (k - i);
    int rows = *m - i;
    int cols = *n - i;

    /* Factor diagonal and subdiagonal blocks */
    dgeqr2_(&rows, &ib, &a[i + i * (*lda)], lda, &t[i], work, info);
    if (*info != 0)
      return;

    /* Build triangular factor T for block reflector */
    dlarft_(&direct, &storev, &rows, &ib, &a[i + i * (*lda)], lda, &t[i],
            &t[i * (*ldt)], ldt);

    /* Apply block reflector to remaining columns */
    if (i + ib < *n) {
      int remaining = *n - i - ib;
      char side = 'L', trans = 'T';
      dlarfb_(&side, &trans, &direct, &storev, &rows, &remaining, &ib,
              &a[i + i * (*lda)], lda, &t[i * (*ldt)], ldt,
              &a[i + (i + ib) * (*lda)], lda, work, &remaining);
    }
  }
}

