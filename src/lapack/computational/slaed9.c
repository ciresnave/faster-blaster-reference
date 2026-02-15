/* slaed9 - Find roots of secular equation in divide-and-conquer eigenvalue
 * solver Computes eigenvalues from secular equation: f(lambda) = rho +
 * sum(z[i]^2 / (d[i] - lambda)) = 0 */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

extern void slaed4_(int *, int *, float *, float *, float *, float *, float *,
                    int *);

LAPACK_KERNEL void slaed9_(int *k, int *kstart, int *kstop, int *n, float *d, float *z,
             float *rho, float *dlamda, float *w, float *s, int *info) {
  *info = 0;

  /* Validate parameters */
  if (*k < 0) {
    *info = -1;
    return;
  }
  if (*kstart < 1 || *kstart > *k) {
    *info = -2;
    return;
  }
  if (*kstop < 1 || *kstop > *k || *kstop < *kstart) {
    *info = -3;
    return;
  }
  if (*n < 0) {
    *info = -4;
    return;
  }

  if (*k == 0)
    return;

  /* Solve secular equation for each eigenvalue in range [kstart, kstop]
   * f(lambda) = rho + sum(z[i]^2 / (d[i] - lambda)) = 0 */

  float eps = FLT_EPSILON;

  for (int i = *kstart - 1; i < *kstop; i++) {
    /* Use slaed4 to find root in interval between d[i] and d[i+1] */
    int idx = i + 1; /* 1-based index for slaed4 */
    float delta;

    slaed4_(k, &idx, d, z, &dlamda[i], rho, &delta, info);

    if (*info != 0)
      return;

    /* Compute corresponding eigenvector component */
    float sum = 0.0f;
    for (int j = 0; j < *k; j++) {
      if (fabsf(d[j] - dlamda[i]) > eps) {
        w[j] = z[j] / (d[j] - dlamda[i]);
        sum += w[j] * w[j];
      } else {
        w[j] = 0.0f;
      }
    }

    /* Normalize eigenvector component */
    float norm = sqrtf(sum);
    if (norm > eps) {
      for (int j = 0; j < *k; j++) {
        s[i * (*n) + j] = w[j] / norm;
      }
    } else {
      for (int j = 0; j < *k; j++) {
        s[i * (*n) + j] = 0.0f;
      }
    }
  }
}

