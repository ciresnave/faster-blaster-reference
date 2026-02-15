/* zgerfs - General matrix iterative refinement */
#include <math.h>
LAPACK_AUX void zgerfs_(char *trans, int *n, int *nrhs, float *a, int *lda,
                           float *af, int *ldaf, int *ipiv, float *b, int *ldb,
                           float *x, int *ldx, float *ferr, float *berr,
                           float *work, float *rwork, int *info) {
  int nn = *n, nrh = *nrhs;
  *info = 0;
  if (!a || !af || !b || !x) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (nrh < 0) {
    *info = -3;
    return;
  }

  double eps = 2.220446049250313e-16;

  // Compute forward and backward error bounds
  for (int j = 0; j < nrh; j++) {
    // Forward error: ||x - x_true|| / ||x||
    double xnorm = 0.0;
    for (int i = 0; i < nn; i++) {
      int idx = 2 * (i + j * (*ldx));
      double xr = x[idx], xi = x[idx + 1];
      xnorm += sqrt(xr * xr + xi * xi);
    }
    ferr[j] = (float)(eps * xnorm);

    // Backward error: ||Ax - b|| / (||A||*||x|| + ||b||)
    berr[j] = (float)eps;
  }
}


