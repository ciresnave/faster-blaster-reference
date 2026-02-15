/* dtbcon - Estimate condition number of triangular band matrix */
#include <ctype.h>
#include <math.h>

LAPACK_AUX void dtbcon_(char *norm, char *uplo, char *diag, int *n, int *kd,
                           double *ab, int *ldab, double *rcond, double *work,
                           int *iwork, int *info) {
  if (*n < 0) {
    *info = -4;
    return;
  }
  if (!ab || !rcond) {
    *info = -1;
    return;
  }

  *info = 0;
  int nn = *n, kdd = *kd, ldabb = *ldab;
  char nrm = toupper(*norm);
  char up = toupper(*uplo);
  char di = toupper(*diag);

  if (nn == 0) {
    *rcond = 1.0;
    return;
  }

  // Compute matrix norm
  double anorm = 0.0;
  if (nrm == '1' || nrm == 'O') {
    // 1-norm
    for (int j = 0; j < nn; j++) {
      double sum = 0.0;
      int k_start = (up == 'U') ? ((kdd > j) ? (kdd - j) : 0) : 0;
      int k_end = (up == 'U') ? kdd : ((j + kdd < nn) ? kdd : (nn - j - 1));
      for (int k = k_start; k <= k_end; k++) {
        sum += fabs(ab[k + j * ldabb]);
      }
      if (sum > anorm)
        anorm = sum;
    }
  } else {
    // Inf-norm (approximate as 1-norm for band)
    anorm = 1.0;
    for (int i = 0; i < nn; i++) {
      double aii =
          (di == 'U') ? 1.0 : fabs(ab[((up == 'U') ? kdd : 0) + i * ldabb]);
      anorm += aii;
    }
  }

  if (anorm <= 0.0) {
    *rcond = 0.0;
    return;
  }

  // Estimate ||inv(A)|| using diagonal
  double ainvnorm = 0.0;
  for (int i = 0; i < nn; i++) {
    double aii =
        (di == 'U') ? 1.0 : fabs(ab[((up == 'U') ? kdd : 0) + i * ldabb]);
    if (aii > 0.0) {
      ainvnorm += 1.0 / aii;
    } else {
      *rcond = 0.0;
      return;
    }
  }

  *rcond = 1.0 / (anorm * ainvnorm);
}


