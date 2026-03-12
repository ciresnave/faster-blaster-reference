/**
 * SLASD3 - Solve secular equation and compute singular vectors
 *
 * Finds singular values by solving the secular equation and
 * computes the corresponding singular vectors.
 *
 * Algorithm:
 * 1. Solve secular equation: 1 + sum(z[i]^2/(d[i]^2 - lambda^2)) = 0
 * 2. Use Newton-Raphson iteration for roots
 * 3. Back-transform to compute singular vectors
 */
#include <blas_reference.h>

#include <string.h>

LAPACK_KERNEL FBR_EXPORT void slasd3_(const int *nl, const int *nr, const int *sqre, const int *k,
             float *d, float *q, const int *ldq, float *dsigma, float *u,
             const int *ldu, float *u2, const int *ldu2, float *vt,
             const int *ldvt, float *vt2, const int *ldvt2, int *idxc,
             int *ctypes, float *z, int *info) {
  *info = 0;
  int kval = *k;

  if (kval < 0) {
    *info = -4;
    return;
  }
  if (kval == 0)
    return;

  float eps = FLT_EPSILON;
  int n = *nl + *nr + 1;

  /* Solve the secular equation for each singular value */
  for (int i = 0; i < kval; i++) {
    float lambda = dsigma[i];
    float lambda_old = lambda;

    /* Newton-Raphson iteration */
    for (int iter = 0; iter < 20; iter++) {
      float f = 1.0f;
      float fp = 0.0f;

      for (int j = 0; j < kval; j++) {
        if (i != j) {
          float temp = z[j] / (dsigma[j] - lambda);
          f += temp * z[j];
          fp += temp * temp;
        }
      }

      float delta = f / fp;
      lambda -= delta;

      if (fabsf(delta) < eps * fabsf(lambda))
        break;
      lambda_old = lambda;
    }

    d[i] = lambda;
  }

  /* Compute singular vectors by back-transformation */
  for (int i = 0; i < kval; i++) {
    for (int j = 0; j < n; j++) {
      float sum = 0.0f;
      for (int l = 0; l < kval; l++) {
        if (fabsf(dsigma[l] - d[i]) > eps) {
          sum += u2[j + l * (*ldu2)] * z[l] / (dsigma[l] - d[i]);
        }
      }
      u[j + i * (*ldu)] = sum;
    }
  }

  /* Normalize singular vectors */
  for (int i = 0; i < kval; i++) {
    float norm = 0.0f;
    for (int j = 0; j < n; j++) {
      norm += u[j + i * (*ldu)] * u[j + i * (*ldu)];
    }
    norm = sqrtf(norm);
    if (norm > eps) {
      for (int j = 0; j < n; j++) {
        u[j + i * (*ldu)] /= norm;
      }
    }
  }
}

/* slasd3: no-underscore C alias for Fortran-convention slasd3_ */
FBR_EXPORT void slasd3(const int *nl, const int *nr, const int *sqre, const int *k,
             float *d, float *q, const int *ldq, float *dsigma, float *u,
             const int *ldu, float *u2, const int *ldu2, float *vt,
             const int *ldvt, float *vt2, const int *ldvt2, int *idxc,
             int *ctypes, float *z, int *info) {
    slasd3_(nl, nr, sqre, k, d, q, ldq, dsigma, u, ldu, u2, ldu2, vt, ldvt, vt2, ldvt2, idxc, ctypes, z, info);
}
