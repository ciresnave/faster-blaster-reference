/* dlakz - Compute secular equation bounds for divide-and-conquer eigenvalue
 * solver */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dlakz_(int *n, double *d, double *z, int *k, double *rho,
                          double *dlamda, double *w) {
  int nn = *n, kk = *k - 1; // Convert to 0-based
  double rho_val = *rho;

  if (nn < 1 || kk < 0 || kk >= nn) {
    *dlamda = 0.0;
    return;
  }

  // Compute secular equation: f(lambda) = rho + sum(z[i]^2 / (d[i] - lambda))
  // Find bounds on eigenvalue near d[k]

  double d_k = d[kk];
  double z_k = z[kk];

  // Lower bound: between d[k-1] and d[k]
  double lower = (kk > 0) ? d[kk - 1] : d_k - 1.0;
  // Upper bound: between d[k] and d[k+1]
  double upper = (kk < nn - 1) ? d[kk + 1] : d_k + 1.0;

  // Estimate eigenvalue by perturbing d[k]
  double delta = rho_val * z_k * z_k;

  // Compute sum of z[i]^2 / (d[i] - d[k]) for i != k
  double sum = 0.0;
  for (int i = 0; i < nn; i++) {
    if (i != kk) {
      double diff = d[i] - d_k;
      if (fabs(diff) > 1e-14) {
        sum += z[i] * z[i] / diff;
      }
    }
  }

  // First-order correction
  if (fabs(sum) > 1e-14) {
    *dlamda = d_k + delta / (1.0 + rho_val * sum);
  } else {
    *dlamda = d_k + delta;
  }

  // Store work array (optional output)
  if (w != 0) {
    for (int i = 0; i < nn; i++) {
      double diff = d[i] - (*dlamda);
      w[i] = (fabs(diff) > 1e-14) ? z[i] / diff : 0.0;
    }
  }
}


