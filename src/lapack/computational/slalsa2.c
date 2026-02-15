/* slalsa2 - SVD-based least squares solver using divide-and-conquer (float)
 * Solves least squares problem using stored divide-and-conquer SVD data */
#include <blas_reference.h>
#include <math.h>
#include <string.h>

extern void slalsa_(int *, int *, int *, int *, float *, int *, float *, int *,
                    float *, int *, float *, int *, float *, float *, float *,
                    float *, int *, int *, int *, int *, float *, float *,
                    float *, float *, int *, int *);

LAPACK_KERNEL void slalsa2_(int *icompq, int *smlsiz, int *n, int *nrhs, float *b, int *ldb,
              float *bx, int *ldbx, float *u, int *ldu, float *vt, int *k,
              float *difl, float *difr, float *z, float *poles, int *givptr,
              int *givcol, int *ldgcol, int *perm, float *givnum, float *c,
              float *s, float *work, int *lwork, int *iwork, int *info) {
  *info = 0;

  /* Validate parameters */
  if (*icompq < 0 || *icompq > 1) {
    *info = -1;
    return;
  }
  if (*smlsiz < 3) {
    *info = -2;
    return;
  }
  if (*n < 0) {
    *info = -3;
    return;
  }
  if (*nrhs < 0) {
    *info = -4;
    return;
  }
  if (*ldb < *n) {
    *info = -6;
    return;
  }
  if (*ldbx < *n) {
    *info = -8;
    return;
  }

  if (*n == 0 || *nrhs == 0)
    return;

  /* Call main slalsa routine (divide-and-conquer solver)
   * This wrapper provides additional parameter handling */
  slalsa_(icompq, smlsiz, n, nrhs, b, ldb, bx, ldbx, u, ldu, vt, k, difl, difr,
          z, poles, givptr, givcol, ldgcol, perm, givnum, c, s, work, iwork,
          info);
}

