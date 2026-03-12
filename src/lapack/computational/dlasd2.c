/**
 * DLASD2 - Deflate and permute in divide-and-conquer SVD (double precision)
 * Same algorithm as SLASD2 but with double precision.
 */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"
#include <string.h>

LAPACK_KERNEL FBR_EXPORT void dlasd2_(const int *nl, const int *nr, const int *sqre, int *k, double *d,
             double *z, double *alpha, double *beta, double *u, const int *ldu,
             double *vt, const int *ldvt, double *dsigma, double *u2,
             const int *ldu2, double *vt2, const int *ldvt2, int *idxp,
             int *idx, int *idxc, int *idxq, int *coltyp, int *info) {
  *info = 0;
  int nlval = *nl;
  int nrval = *nr;
  int n = nlval + nrval + 1;

  if (nlval < 1) {
    *info = -1;
    return;
  }
  if (nrval < 1) {
    *info = -2;
    return;
  }

  double eps = DBL_EPSILON;
  double tol = 8.0 * eps;

  int i = 0, j = 0, kval = 0;

  while (i < nlval && j < nrval) {
    if (d[i] < d[nlval + 1 + j]) {
      dsigma[kval] = d[i];
      idx[kval] = i;
      coltyp[kval] = 1;
      i++;
    } else {
      dsigma[kval] = d[nlval + 1 + j];
      idx[kval] = nlval + 1 + j;
      coltyp[kval] = 2;
      j++;
    }
    kval++;
  }

  while (i < nlval) {
    dsigma[kval] = d[i];
    idx[kval] = i;
    coltyp[kval] = 1;
    i++;
    kval++;
  }

  while (j < nrval) {
    dsigma[kval] = d[nlval + 1 + j];
    idx[kval] = nlval + 1 + j;
    coltyp[kval] = 2;
    j++;
    kval++;
  }

  dsigma[kval] = fabs(*alpha);
  idx[kval] = nlval;
  coltyp[kval] = 3;
  kval++;

  int knew = 0;
  for (i = 0; i < kval; i++) {
    if (fabs(dsigma[i]) > tol * fabs(dsigma[kval - 1])) {
      dsigma[knew] = dsigma[i];
      idx[knew] = idx[i];
      coltyp[knew] = coltyp[i];
      knew++;
    }
  }

  int kfinal = 0;
  for (i = 0; i < knew; i++) {
    int keep = 1;
    for (j = 0; j < kfinal; j++) {
      if (fabs(dsigma[i] - dsigma[j]) < tol * fabs(dsigma[i])) {
        keep = 0;
        break;
      }
    }
    if (keep) {
      dsigma[kfinal] = dsigma[i];
      idx[kfinal] = idx[i];
      coltyp[kfinal] = coltyp[i];
      kfinal++;
    }
  }

  *k = kfinal;
  for (i = 0; i < kfinal; i++)
    d[i] = dsigma[i];
}

/* dlasd2: no-underscore C alias for Fortran-convention dlasd2_ */
FBR_EXPORT void dlasd2(const int *nl, const int *nr, const int *sqre, int *k, double *d,
             double *z, double *alpha, double *beta, double *u, const int *ldu,
             double *vt, const int *ldvt, double *dsigma, double *u2,
             const int *ldu2, double *vt2, const int *ldvt2, int *idxp,
             int *idx, int *idxc, int *idxq, int *coltyp, int *info) {
    dlasd2_(nl, nr, sqre, k, d, z, alpha, beta, u, ldu, vt, ldvt, dsigma, u2, ldu2, vt2, ldvt2, idxp, idx, idxc, idxq, coltyp, info);
}
