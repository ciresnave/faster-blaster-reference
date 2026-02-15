/* dtpcon - Estimate condition number of triangular packed matrix */
#include <ctype.h>
#include <math.h>

LAPACK_AUX void dtpcon_(char *norm, char *uplo, char *diag, int *n,
                           double *ap, double *rcond, double *work, int *iwork,
                           int *info) {
  if (*n < 0) {
    *info = -4;
    return;
  }
  if (!ap || !rcond) {
    *info = -1;
    return;
  }

  *info = 0;
  int nn = *n;
  char nrm = toupper(*norm);
  char up = toupper(*uplo);
  char di = toupper(*diag);

  if (nn == 0) {
    *rcond = 1.0;
    return;
  }

  // Compute matrix norm from packed storage
  double anorm = 0.0;
  if (nrm == '1' || nrm == 'O') {
    for (int j = 0; j < nn; j++) {
      double sum = 0.0;
      if (up == 'U') {
        // Upper triangular: column j from 0 to j
        for (int i = 0; i <= j; i++) {
          int idx = i + j * (j + 1) / 2;
          sum += fabs(ap[idx]);
        }
      } else {
        // Lower triangular: column j from j to n-1
        for (int i = j; i < nn; i++) {
          int idx = i + (2 * nn - j - 1) * j / 2;
          sum += fabs(ap[idx]);
        }
      }
      if (sum > anorm)
        anorm = sum;
    }
  } else {
    // Inf-norm
    anorm = (double)nn;
  }

  if (anorm <= 0.0) {
    *rcond = 0.0;
    return;
  }

  // Estimate ||inv(A)|| using diagonal
  double ainvnorm = 0.0;
  for (int i = 0; i < nn; i++) {
    double aii;
    if (di == 'U') {
      aii = 1.0;
    } else {
      int idx =
          (up == 'U') ? (i + i * (i + 1) / 2) : (i + (2 * nn - i - 1) * i / 2);
      aii = fabs(ap[idx]);
    }

    if (aii > 0.0) {
      ainvnorm += 1.0 / aii;
    } else {
      *rcond = 0.0;
      return;
    }
  }

  *rcond = 1.0 / (anorm * ainvnorm);
}


