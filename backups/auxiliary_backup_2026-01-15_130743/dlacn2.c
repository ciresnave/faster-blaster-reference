/* dlacn2 - Estimate 1-norm of double precision matrix using Hager's algorithm
 */
#include <math.h>

LAPACK_AUX void dlacn2_(int *n, double *v, double *x, int *isgn, double *est,
                           int *kase, int *isave) {
  int nn = *n;
  int itmax = 5;

  if (*kase == 0) {
    // First call: initialize
    for (int i = 0; i < nn; i++) {
      x[i] = 1.0 / (double)nn;
    }
    *kase = 1;
    isave[0] = 1; // iteration counter
    isave[1] = 1; // jump indicator
    return;
  }

  int iter = isave[0];
  int jump = isave[1];

  if (jump == 1) {
    // Compute v = A*x
    if (iter == 1) {
      // Returned from A*x computation
      *est = 0.0;
      for (int i = 0; i < nn; i++) {
        *est += fabs(v[i]);
      }

      // Generate sign vector
      for (int i = 0; i < nn; i++) {
        x[i] = (v[i] >= 0.0) ? 1.0 : -1.0;
        isgn[i] = (int)x[i];
      }
      *kase = 2; // Compute A^T * x
      isave[1] = 2;
      return;
    }

    // Find index of largest |x[i]|
    int j = 0;
    double temp = fabs(x[0]);
    for (int i = 1; i < nn; i++) {
      if (fabs(x[i]) > temp) {
        j = i;
        temp = fabs(x[i]);
      }
    }

    iter++;

    if (temp <= *est || iter > itmax) {
      // Converged or max iterations
      *kase = 0;
      return;
    }

    // Set x = e_j (unit vector)
    for (int i = 0; i < nn; i++) {
      x[i] = 0.0;
    }
    x[j] = 1.0;
    *kase = 1; // Compute A*x again
    isave[0] = iter;
    isave[1] = 3;
    return;
  }

  if (jump == 2) {
    // Returned from A^T*x
    isave[1] = 1;
    *kase = 1;
    return;
  }

  if (jump == 3) {
    // Second A*x computation
    double est_new = 0.0;
    for (int i = 0; i < nn; i++) {
      est_new += fabs(v[i]);
    }

    if (est_new <= *est) {
      *kase = 0;
      return;
    }

    *est = est_new;
    for (int i = 0; i < nn; i++) {
      x[i] = (v[i] >= 0.0) ? 1.0 : -1.0;
      isgn[i] = (int)x[i];
    }
    *kase = 2;
    isave[1] = 2;
    return;
  }

  *kase = 0;
}


