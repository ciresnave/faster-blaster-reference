/* dlals0 - Solve SVD problem using divide and conquer (double precision)
 * Applies stored Givens rotations from SVD divide-and-conquer to right-hand
 * sides */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <math.h>
#include <string.h>

extern void dgemm_(char *, char *, int *, int *, int *, double *, double *,
                   int *, double *, int *, double *, double *, int *);
extern void dcopy_(int *, double *, int *, double *, int *);

LAPACK_KERNEL void dlals0_(int *icompq, int *nl, int *nr, int *sqre, int *nrhs, double *b,
             int *ldb, double *bx, int *ldbx, int *perm, int *givptr,
             int *givcol, int *ldgcol, double *givnum, int *ldgnum,
             double *poles, double *difl, double *difr, double *z, int *k,
             double *c, double *s, double *work, int *lwork, int *info) {
  *info = 0;

  /* Validate parameters */
  if (*nl < 1) {
    *info = -2;
    return;
  }
  if (*nr < 1) {
    *info = -3;
    return;
  }
  if (*sqre < 0 || *sqre > 1) {
    *info = -4;
    return;
  }
  if (*nrhs < 1) {
    *info = -5;
    return;
  }
  if (*ldb < *nl + *nr + *sqre) {
    *info = -7;
    return;
  }

  int n = *nl + *nr + 1;
  if (n == 0 || *nrhs == 0)
    return;

  /* Apply permutation to B -> BX */
  for (int j = 0; j < *nrhs; j++) {
    for (int i = 0; i < n; i++) {
      bx[perm[i] - 1 + j * (*ldbx)] = b[i + j * (*ldb)];
    }
  }

  /* Apply stored Givens rotations */
  if (*givptr > 0) {
    for (int i = 0; i < *givptr; i++) {
      int ic = givcol[i] - 1;             /* Column index (0-based) */
      int ir = givcol[i + (*ldgcol)] - 1; /* Row index */
      double cs = givnum[i];              /* Cosine */
      double sn = givnum[i + (*ldgnum)];  /* Sine */

      for (int j = 0; j < *nrhs; j++) {
        double temp = cs * bx[ic + j * (*ldbx)] + sn * bx[ir + j * (*ldbx)];
        bx[ir + j * (*ldbx)] =
            -sn * bx[ic + j * (*ldbx)] + cs * bx[ir + j * (*ldbx)];
        bx[ic + j * (*ldbx)] = temp;
      }
    }
  }

  /* Solve the modified system (diagonal scaling) */
  for (int j = 0; j < *nrhs; j++) {
    for (int i = 0; i < n; i++) {
      if (fabs(poles[i]) > 1e-10) {
        bx[i + j * (*ldbx)] /= poles[i];
      }
    }
  }

  /* Copy result back to B */
  for (int j = 0; j < *nrhs; j++) {
    for (int i = 0; i < n; i++) {
      b[i + j * (*ldb)] = bx[i + j * (*ldbx)];
    }
  }
}

