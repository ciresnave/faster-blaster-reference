/* slasvc - Compute singular vectors via differential quotient-difference (DQDS)
 * Used in SVD computation to refine singular vectors from singular values */
#include <blas_reference.h>
#include <math.h>
#include <string.h>

extern void slasd4_(int *, int *, float *, float *, float *, float *, float *,
                    float *, int *);

LAPACK_KERNEL void slasvc_(float *d, int *n, float *q, float *u, float *v, float *info_ptr) {
  *info_ptr = 0;

  if (*n < 0) {
    *info_ptr = -2;
    return;
  }
  if (*n == 0)
    return;
  if (*n == 1) {
    u[0] = 1.0f;
    v[0] = 1.0f;
    return;
  }

  /* Compute singular vectors using differential quotient formulas
   * Based on Gu & Eisenstat's algorithm */

  float eps = 1e-6f; /* Machine epsilon approximation */

  for (int i = 0; i < *n; i++) {
    /* Left singular vector u[i]: product of differential quotients */
    u[i] = 1.0f;
    for (int j = 0; j < *n; j++) {
      if (j != i) {
        float diff = d[i] - d[j];
        if (fabsf(diff) > eps) {
          u[i] *= (q[j] * q[j]) / diff;
        }
      }
    }

    /* Right singular vector v[i]: similar computation */
    v[i] = 1.0f;
    for (int j = 0; j < *n; j++) {
      if (j != i) {
        float diff = d[i] - d[j];
        if (fabsf(diff) > eps) {
          v[i] *= (q[j] * q[j]) / diff;
        }
      }
    }
  }

  /* Normalize vectors */
  float unorm = 0.0f, vnorm = 0.0f;
  for (int i = 0; i < *n; i++) {
    unorm += u[i] * u[i];
    vnorm += v[i] * v[i];
  }
  unorm = sqrtf(unorm);
  vnorm = sqrtf(vnorm);

  if (unorm > eps) {
    for (int i = 0; i < *n; i++)
      u[i] /= unorm;
  }
  if (vnorm > eps) {
    for (int i = 0; i < *n; i++)
      v[i] /= vnorm;
  }
}

