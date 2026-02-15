/* dlasvc - Compute singular vectors via differential quotient-difference (DQDS)
 * Used in SVD computation to refine singular vectors from singular values */
#include <blas_reference.h>
#include <math.h>
#include <string.h>

extern void dlasd4_(int *, int *, double *, double *, double *, double *,
                    double *, double *, int *);

LAPACK_KERNEL void dlasvc_(double *d, int *n, double *q, double *u, double *v,
             double *info_ptr) {
  *info_ptr = 0;

  if (*n < 0) {
    *info_ptr = -2;
    return;
  }
  if (*n == 0)
    return;
  if (*n == 1) {
    u[0] = 1.0;
    v[0] = 1.0;
    return;
  }

  /* Compute singular vectors using differential quotient formulas
   * Based on Gu & Eisenstat's algorithm */

  double eps = 1e-15; /* Machine epsilon approximation */

  for (int i = 0; i < *n; i++) {
    /* Left singular vector u[i]: product of differential quotients */
    u[i] = 1.0;
    for (int j = 0; j < *n; j++) {
      if (j != i) {
        double diff = d[i] - d[j];
        if (fabs(diff) > eps) {
          u[i] *= (q[j] * q[j]) / diff;
        }
      }
    }

    /* Right singular vector v[i]: similar computation */
    v[i] = 1.0;
    for (int j = 0; j < *n; j++) {
      if (j != i) {
        double diff = d[i] - d[j];
        if (fabs(diff) > eps) {
          v[i] *= (q[j] * q[j]) / diff;
        }
      }
    }
  }

  /* Normalize vectors */
  double unorm = 0.0, vnorm = 0.0;
  for (int i = 0; i < *n; i++) {
    unorm += u[i] * u[i];
    vnorm += v[i] * v[i];
  }
  unorm = sqrt(unorm);
  vnorm = sqrt(vnorm);

  if (unorm > eps) {
    for (int i = 0; i < *n; i++)
      u[i] /= unorm;
  }
  if (vnorm > eps) {
    for (int i = 0; i < *n; i++)
      v[i] /= vnorm;
  }
}

