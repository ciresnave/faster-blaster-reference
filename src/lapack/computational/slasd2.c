/**
 * SLASD2 - Deflate and permute in divide-and-conquer SVD
 *
 * Merges two sorted sets of singular values and performs deflation
 * by removing small or nearly equal singular values.
 *
 * Algorithm:
 * 1. Merge sorted singular value arrays
 * 2. Deflate near-zero values (< tol)
 * 3. Deflate nearly equal values (|d[i]-d[j]| < tol)
 * 4. Reorder and compact arrays
 */
#include <blas_reference.h>

#include <string.h>

LAPACK_KERNEL FBR_EXPORT void slasd2_(const int *nl, const int *nr, const int *sqre, int *k, float *d,
             float *z, float *alpha, float *beta, float *u, const int *ldu,
             float *vt, const int *ldvt, float *dsigma, float *u2,
             const int *ldu2, float *vt2, const int *ldvt2, int *idxp, int *idx,
             int *idxc, int *idxq, int *coltyp, int *info) {
  *info = 0;
  int nlval = *nl;
  int nrval = *nr;
  int n = nlval + nrval + 1;
  int m = n + *sqre;

  if (nlval < 1) {
    *info = -1;
    return;
  }
  if (nrval < 1) {
    *info = -2;
    return;
  }

  float eps = FLT_EPSILON;
  float tol = 8.0f * eps;

  /* Merge the two sorted arrays */
  int i = 0, j = 0, kval = 0;

  while (i < nlval && j < nrval) {
    if (d[i] < d[nlval + 1 + j]) {
      dsigma[kval] = d[i];
      idx[kval] = i;
      coltyp[kval] = 1; /* From left */
      i++;
    } else {
      dsigma[kval] = d[nlval + 1 + j];
      idx[kval] = nlval + 1 + j;
      coltyp[kval] = 2; /* From right */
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

  /* Add the middle singular value */
  dsigma[kval] = fabsf(*alpha);
  idx[kval] = nlval;
  coltyp[kval] = 3; /* Middle */
  kval++;

  /* Deflate small values */
  int knew = 0;
  for (i = 0; i < kval; i++) {
    if (fabsf(dsigma[i]) > tol * fabsf(dsigma[kval - 1])) {
      dsigma[knew] = dsigma[i];
      idx[knew] = idx[i];
      coltyp[knew] = coltyp[i];
      knew++;
    }
  }

  /* Deflate nearly equal values */
  int kfinal = 0;
  for (i = 0; i < knew; i++) {
    int keep = 1;
    for (j = 0; j < kfinal; j++) {
      if (fabsf(dsigma[i] - dsigma[j]) < tol * fabsf(dsigma[i])) {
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

  /* Copy back to d */
  for (i = 0; i < kfinal; i++) {
    d[i] = dsigma[i];
  }
}

/* slasd2: no-underscore C alias for Fortran-convention slasd2_ */
FBR_EXPORT void slasd2(const int *nl, const int *nr, const int *sqre, int *k, float *d,
             float *z, float *alpha, float *beta, float *u, const int *ldu,
             float *vt, const int *ldvt, float *dsigma, float *u2,
             const int *ldu2, float *vt2, const int *ldvt2, int *idxp, int *idx,
             int *idxc, int *idxq, int *coltyp, int *info) {
    slasd2_(nl, nr, sqre, k, d, z, alpha, beta, u, ldu, vt, ldvt, dsigma, u2, ldu2, vt2, ldvt2, idxp, idx, idxc, idxq, coltyp, info);
}
