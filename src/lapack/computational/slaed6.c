/**
 * SLAED6 - Solve secular equation using Newton-Raphson
 *
 * Computes one eigenvalue for a symmetric rank-one modification
 * using Newton-Raphson iteration: f(lambda) = 1 + rho*sum(z[i]^2/(d[i]-lambda))
 *
 * Algorithm: Newton-Raphson with safeguards for convergence.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void slaed6_(int *kniter, int *orgati, float *rho, float *d, float *z,
             float *finit, float *tau, int *info) {
  *info = 0;
  int niter = *kniter;
  float rho_val = *rho;

  if (niter < 0) {
    *info = -1;
    return;
  }
  if (rho_val < 0.0f) {
    *info = -3;
    return;
  }

  float eps = FLT_EPSILON;
  int maxit = 40;

  /* Initial guess */
  float lambda = *finit;
  float lambda_old = lambda;

  /* Newton-Raphson iteration */
  for (int iter = 0; iter < maxit; iter++) {
    /* Evaluate secular equation and its derivative */
    float f = 1.0f;
    float fp = 0.0f;

    for (int i = 0; i < niter; i++) {
      float temp = z[i] / (d[i] - lambda);
      f += rho_val * temp * z[i];
      fp += rho_val * temp * temp;
    }

    /* Check for convergence */
    if (fabsf(f) < eps * (1.0f + fabsf(rho_val))) {
      *tau = lambda;
      return;
    }

    /* Newton step with damping for stability */
    if (fp == 0.0f) {
      *info = 1;
      *tau = lambda;
      return;
    }

    float delta = -f / fp;

    /* Damp the step if too large */
    float scale = 1.0f;
    for (int i = 0; i < niter; i++) {
      float gap = fabsf(d[i] - lambda);
      if (fabsf(delta) > 0.5f * gap) {
        scale = fminf(scale, 0.5f * gap / fabsf(delta));
      }
    }

    lambda_old = lambda;
    lambda += scale * delta;

    /* Check for convergence in lambda */
    if (fabsf(lambda - lambda_old) < eps * fabsf(lambda)) {
      *tau = lambda;
      return;
    }
  }

  /* Failed to converge */
  *info = 1;
  *tau = lambda;
}

/* slaed6: no-underscore C alias for Fortran-convention slaed6_ */
FBR_EXPORT void slaed6(int *kniter, int *orgati, float *rho, float *d, float *z,
             float *finit, float *tau, int *info) {
    slaed6_(kniter, orgati, rho, d, z, finit, tau, info);
}
