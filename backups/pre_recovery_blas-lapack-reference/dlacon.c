/* dlacon - Estimate 1-norm of double precision matrix (simplified interface) */
#include <math.h>

LAPACK_AUX void dlacon_(int *n, double *v, double *x, int *isgn, double *est,
                           int *kase) {
  int nn = *n;
  static int iter = 0;
  static int jump = 0;

  if (*kase == 0) {
    // Initialize
    for (int i = 0; i < nn; i++) {
      x[i] = 1.0 / (double)nn;
    }
    *kase = 1;
    iter = 1;
    jump = 1;
    return;
  }

  if (jump == 1) {
    if (iter == 1) {
      *est = 0.0;
      for (int i = 0; i < nn; i++) {
        *est += fabs(v[i]);
      }
      for (int i = 0; i < nn; i++) {
        x[i] = (v[i] >= 0.0) ? 1.0 : -1.0;
        isgn[i] = (int)x[i];
      }
      *kase = 2;
      jump = 2;
      return;
    }

    int j = 0;
    double temp = fabs(x[0]);
    for (int i = 1; i < nn; i++) {
      if (fabs(x[i]) > temp) {
        j = i;
        temp = fabs(x[i]);
      }
    }

    if (temp <= *est || iter > 5) {
      *kase = 0;
      iter = 0;
      jump = 0;
      return;
    }

    for (int i = 0; i < nn; i++)
      x[i] = 0.0;
    x[j] = 1.0;
    *kase = 1;
    iter++;
    jump = 3;
    return;
  }

  if (jump == 2) {
    jump = 1;
    *kase = 1;
    return;
  }

  if (jump == 3) {
    double est_new = 0.0;
    for (int i = 0; i < nn; i++) {
      est_new += fabs(v[i]);
    }

    if (est_new <= *est) {
      *kase = 0;
      iter = 0;
      jump = 0;
      return;
    }

    *est = est_new;
    for (int i = 0; i < nn; i++) {
      x[i] = (v[i] >= 0.0) ? 1.0 : -1.0;
      isgn[i] = (int)x[i];
    }
    *kase = 2;
    jump = 2;
  }
}
}
}


