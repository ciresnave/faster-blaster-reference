/* sgeqfb - Blocked QR factorization (float)
 * Computes QR using blocked algorithm with explicit T factor storage */
#include <blas_reference.h>
#include <math.h>
#include <string.h>

extern void sgeqr2_(int *, int *, float *, int *, float *, float *, int *);
extern void slarft_(char *, char *, int *, int *, float *, int *, float *,
                    float *, int *);
extern void slarfb_(char *, char *, char *, char *, int *, int *, int *,
                    float *, int *, float *, int *, float *, int *, float *,
                    int *);

LAPACK_KERNEL void sgeqfb_(int *m, int *n, float *a, int *lda, float *t, int *ldt,
             float *work, int *lwork, int *info) {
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
    work[0] = (float)(k * 32); /* Optimal blocksize */
    return;
  }

  if (k == 0)
    return;

  /* Use simple unblocked algorithm (sgeqr2) for small sizes */
  if (k <= 32) {
    sgeqr2_(m, n, a, lda, t, work, info);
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
    sgeqr2_(&rows, &ib, &a[i + i * (*lda)], lda, &t[i], work, info);
    if (*info != 0)
      return;

    /* Build triangular factor T for block reflector */
    slarft_(&direct, &storev, &rows, &ib, &a[i + i * (*lda)], lda, &t[i],
            &t[i * (*ldt)], ldt);

    /* Apply block reflector to remaining columns */
    if (i + ib < *n) {
      int remaining = *n - i - ib;
      char side = 'L', trans = 'T';
      slarfb_(&side, &trans, &direct, &storev, &rows, &remaining, &ib,
              &a[i + i * (*lda)], lda, &t[i * (*ldt)], ldt,
              &a[i + (i + ib) * (*lda)], lda, work, &remaining);
    }
  }
}

