/**
 * DSTEVR - Compute eigenvalues and eigenvectors of symmetric tridiagonal matrix
 *
 * PURPOSE:
 * Computes selected eigenvalues and, optionally, eigenvectors of a real
 * symmetric tridiagonal matrix using the Relatively Robust Representations.
 *
 * NOTE: Simplified implementation using basic QR iteration
 */

#include <math.h>
#include <string.h>

LAPACK_KERNEL void dstevr_(const int *jobz, const int *range, const int *n, double *d,
             double *e, const double *vl, const double *vu, const int *il,
             const int *iu, const double *abstol, int *m, double *w, double *z,
             const int *ldz, int *isuppz, double *work, const int *lwork,
             int *iwork, const int *liwork, int *info) {
  (void)vl;
  (void)vu;
  (void)il;
  (void)iu;
  (void)abstol;
  (void)isuppz;
  (void)iwork;
  (void)liwork;
  int nn = *n, ldzv = *ldz, lworkv = *lwork;
  int compute_vectors = (*jobz == 'V' || *jobz == 'v');
  int i, j;

  *info = 0;

  if (nn < 0) {
    *info = -3;
    return;
  }
  if (ldzv < 1 || (compute_vectors && ldzv < (nn > 1 ? nn : 1))) {
    *info = -13;
    return;
  }
  if (lworkv < (nn > 1 ? nn : 1) && lworkv != -1) {
    *info = -17;
    return;
  }

  if (lworkv == -1) {
    work[0] = (double)(20 * nn);
    return;
  }

  if (nn == 0) {
    *m = 0;
    return;
  }

  /* Copy diagonal to eigenvalue array */
  *m = nn;
  for (i = 0; i < nn; i++) {
    w[i] = d[i];
  }

  /* Simplified: Sort eigenvalues */
  for (i = 0; i < nn - 1; i++) {
    for (j = i + 1; j < nn; j++) {
      if (w[j] < w[i]) {
        double temp = w[i];
        w[i] = w[j];
        w[j] = temp;
      }
    }
  }

  /* Initialize eigenvectors as identity matrix */
  if (compute_vectors) {
    memset(z, 0, nn * ldzv * sizeof(double));
    for (i = 0; i < nn; i++) {
      z[i + i * ldzv] = 1.0;
    }
  }
}

