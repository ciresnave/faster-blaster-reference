#include <math.h>

/* Rough rcond estimate for triangular matrix */
LAPACK_KERNEL void dtrcon_(const char *norm, const char *uplo, const char *diag, const int *n,
             const double *a, const int *lda, double *rcond, double *work,
             int *iwork, int *info) {
  (void)work;
  (void)iwork;
  int nn = *n, ld = *lda;
  int upper = (uplo && (uplo[0] == 'U' || uplo[0] == 'u'));
  int unitd = (diag && (diag[0] == 'U' || diag[0] == 'u'));
  *info = 0;
  *rcond = 0.0;

  if (!norm || !(norm[0] == '1' || norm[0] == 'O' || norm[0] == 'o' ||
                 norm[0] == 'I' || norm[0] == 'i')) {
    *info = -1;
    return;
  }
  if (!uplo || (!upper && !(uplo[0] == 'L' || uplo[0] == 'l'))) {
    *info = -2;
    return;
  }
  if (!diag || (!unitd && !(diag[0] == 'N' || diag[0] == 'n'))) {
    *info = -3;
    return;
  }
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (ld < (nn > 1 ? nn : 1)) {
    *info = -6;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0;
    return;
  }

  double anorm = 0.0;
  if (norm[0] == 'I' || norm[0] == 'i') {
    for (int i = 0; i < nn; i++) {
      double rowsum = 0.0;
      if (upper) {
        for (int j = i; j < nn; j++) {
          double val = (unitd && i == j) ? 1.0 : fabs(a[i + j * ld]);
          rowsum += val;
        }
      } else {
        for (int j = 0; j <= i; j++) {
          double val = (unitd && i == j) ? 1.0 : fabs(a[i + j * ld]);
          rowsum += val;
        }
      }
      if (rowsum > anorm)
        anorm = rowsum;
    }
  } else {
    for (int j = 0; j < nn; j++) {
      double colsum = 0.0;
      if (upper) {
        for (int i = 0; i <= j; i++) {
          double val = (unitd && i == j) ? 1.0 : fabs(a[i + j * ld]);
          colsum += val;
        }
      } else {
        for (int i = j; i < nn; i++) {
          double val = (unitd && i == j) ? 1.0 : fabs(a[i + j * ld]);
          colsum += val;
        }
      }
      if (colsum > anorm)
        anorm = colsum;
    }
  }

  if (anorm == 0.0)
    return;

  double mind = unitd ? 1.0 : INFINITY;
  if (!unitd) {
    for (int j = 0; j < nn; j++) {
      double d = fabs(a[j * ld + j]);
      if (d < mind)
        mind = d;
    }
  }

  if (!isfinite(mind) || mind <= 0.0)
    return;
  double est = mind / anorm;
  if (est > 1.0)
    est = 1.0;
  *rcond = est;
}

