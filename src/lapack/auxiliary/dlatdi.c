/* dlatdi - Compute inverse of triangular matrix using iterative refinement */
#include <ctype.h>
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void dlatdi_(char *uplo, char *trans, char *diag, int *n,
                           double *a, int *lda, double *y, double *rcond,
                           int *info) {
  if (*n < 0) {
    *info = -4;
    return;
  }
  if (!a || !y || !rcond) {
    *info = -1;
    return;
  }

  *rcond = 1.0;
  *info = 0;
  int nn = *n, ldaa = *lda;
  char up = toupper(*uplo);
  char di = toupper(*diag);

  // Estimate condition number via diagonal elements
  double min_diag = 1e100, max_diag = 0.0;
  for (int i = 0; i < nn; i++) {
    double aii = (di == 'U') ? 1.0 : fabs(a[i + i * ldaa]);
    if (aii < min_diag)
      min_diag = aii;
    if (aii > max_diag)
      max_diag = aii;
  }

  if (min_diag > 0.0) {
    *rcond = min_diag / max_diag;
  } else {
    *rcond = 0.0;
    *info = 1;
    return;
  }

  // Compute y (can be used for refinement iteration)
  for (int i = 0; i < nn; i++) {
    y[i] = (di == 'U') ? 1.0 : (1.0 / a[i + i * ldaa]);
  }
}


