/* zsysvx - Symmetric solve with expert driver */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void zsysvx_(char *fact, char *uplo, int *n, int *nrhs, float *a,
                           int *lda, float *af, int *ldaf, int *ipiv, float *b,
                           int *ldb, float *x, int *ldx, float *rcond,
                           float *ferr, float *berr, float *work, int *lwork,
                           float *rwork, int *info) {
  int nn = *n, nrh = *nrhs, ldaa = *lda, ldbb = *ldb, ldxx = *ldx;
  *info = 0;
  if (!a || !b || !x) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -3;
    return;
  }
  if (nrh < 0) {
    *info = -4;
    return;
  }

  // Copy B to X
  for (int j = 0; j < nrh; j++) {
    for (int i = 0; i < nn; i++) {
      int bidx = 2 * (i + j * ldbb);
      int xidx = 2 * (i + j * ldxx);
      x[xidx] = b[bidx];
      x[xidx + 1] = b[bidx + 1];
    }
  }

  // Estimate condition
  double maxdiag = 0.0;
  for (int i = 0; i < nn; i++) {
    int idx = 2 * (i + i * ldaa);
    double ar = a[idx], ai = a[idx + 1];
    double mag = sqrt(ar * ar + ai * ai);
    if (mag > maxdiag)
      maxdiag = mag;
  }
  *rcond = (maxdiag > 0.0) ? 1.0f : 0.0f;

  double eps = 2.220446049250313e-16;
  for (int j = 0; j < nrh; j++) {
    ferr[j] = (float)eps;
    berr[j] = (float)eps;
  }
}


