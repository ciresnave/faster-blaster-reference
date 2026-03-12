/**
 * DLAED6 - Solve secular equation using Newton-Raphson (double precision)
 * Same algorithm as SLAED6 but with double precision.
 */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void dlaed6_(int *kniter, int *orgati, double *rho, double *d, double *z,
             double *finit, double *tau, int *info) {
  *info = 0;
  int niter = *kniter;
  double rho_val = *rho;

  if (niter < 0) {
    *info = -1;
    return;
  }
  if (rho_val < 0.0) {
    *info = -3;
    return;
  }

  double eps = DBL_EPSILON;
  int maxit = 40;
  double lambda = *finit;

  for (int iter = 0; iter < maxit; iter++) {
    double f = 1.0;
    double fp = 0.0;

    for (int i = 0; i < niter; i++) {
      double temp = z[i] / (d[i] - lambda);
      f += rho_val * temp * z[i];
      fp += rho_val * temp * temp;
    }

    if (fabs(f) < eps * (1.0 + fabs(rho_val))) {
      *tau = lambda;
      return;
    }

    if (fp == 0.0) {
      *info = 1;
      *tau = lambda;
      return;
    }

    double delta = -f / fp;
    double scale = 1.0;

    for (int i = 0; i < niter; i++) {
      double gap = fabs(d[i] - lambda);
      if (fabs(delta) > 0.5 * gap) {
        scale = fmin(scale, 0.5 * gap / fabs(delta));
      }
    }

    double lambda_old = lambda;
    lambda += scale * delta;

    if (fabs(lambda - lambda_old) < eps * fabs(lambda)) {
      *tau = lambda;
      return;
    }
  }

  *info = 1;
  *tau = lambda;
}

/* dlaed6: no-underscore C alias for Fortran-convention dlaed6_ */
FBR_EXPORT void dlaed6(int *kniter, int *orgati, double *rho, double *d, double *z,
             double *finit, double *tau, int *info) {
    dlaed6_(kniter, orgati, rho, d, z, finit, tau, info);
}
