/**
 * DLASD3 - Solve secular equation and compute singular vectors (double
 * precision) Same algorithm as SLASD3 but with double precision.
 */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"
#include <string.h>

LAPACK_KERNEL FBR_EXPORT void dlasd3_(int *nl, int *nr, int *sqre, int *k, double *d, double *q,
             int *ldq, double *dsigma, double *u, int *ldu, double *u2,
             int *ldu2, double *vt, int *ldvt, double *vt2, int *ldvt2,
             int *idxc, int *ctot, double *z, int *info) {
  *info = 0;
  int kval = *k;

  if (kval < 0) {
    *info = -4;
    return;
  }
  if (kval == 0)
    return;

  double eps = DBL_EPSILON;
  int n = *nl + *nr + 1;

  for (int i = 0; i < kval; i++) {
    double lambda = dsigma[i];

    for (int iter = 0; iter < 20; iter++) {
      double f = 1.0;
      double fp = 0.0;

      for (int j = 0; j < kval; j++) {
        if (i != j) {
          double temp = z[j] / (dsigma[j] - lambda);
          f += temp * z[j];
          fp += temp * temp;
        }
      }

      double delta = f / fp;
      lambda -= delta;

      if (fabs(delta) < eps * fabs(lambda))
        break;
    }

    d[i] = lambda;
  }

  for (int i = 0; i < kval; i++) {
    for (int j = 0; j < n; j++) {
      double sum = 0.0;
      for (int l = 0; l < kval; l++) {
        if (fabs(dsigma[l] - d[i]) > eps) {
          sum += u2[j + l * (*ldu2)] * z[l] / (dsigma[l] - d[i]);
        }
      }
      u[j + i * (*ldu)] = sum;
    }
  }

  for (int i = 0; i < kval; i++) {
    double norm = 0.0;
    for (int j = 0; j < n; j++) {
      norm += u[j + i * (*ldu)] * u[j + i * (*ldu)];
    }
    norm = sqrt(norm);
    if (norm > eps) {
      for (int j = 0; j < n; j++) {
        u[j + i * (*ldu)] /= norm;
      }
    }
  }
}

/* dlasd3: no-underscore C alias for Fortran-convention dlasd3_ */
FBR_EXPORT void dlasd3(int *nl, int *nr, int *sqre, int *k, double *d, double *q,
             int *ldq, double *dsigma, double *u, int *ldu, double *u2,
             int *ldu2, double *vt, int *ldvt, double *vt2, int *ldvt2,
             int *idxc, int *ctot, double *z, int *info) {
    dlasd3_(nl, nr, sqre, k, d, q, ldq, dsigma, u, ldu, u2, ldu2, vt, ldvt, vt2, ldvt2, idxc, ctot, z, info);
}
