/* slals0 - Solve SVD problem single precision */
#include <blas_reference.h>

/**
 * SLALS0 - Apply Givens rotations to solve least squares after SVD
 * divide-and-conquer
 *
 * Applies back the Givens rotations computed during divide-and-conquer SVD
 * to solve the least squares problem.
 *
 * Algorithm: Apply stored Givens rotations to right-hand side vectors.
 */

#include <math.h>
#include <string.h>

extern void sgemv_(char *, int *, int *, float *, float *, int *, float *,
                   int *, float *, float *, int *);
extern void scopy_(int *, float *, int *, float *, int *);

LAPACK_KERNEL void slals0_(int *icompq, int *nl, int *nr, int *sqre, int *nrhs, float *b,
             int *ldb, float *bx, int *ldbx, int *perm, int *givptr,
             int *givcol, int *ldgcol, float *givnum, int *ldgnum, float *poles,
             float *difl, float *difr, float *z, int *k, float *c, float *s,
             float *work, int *lwork, int *info) {
  if (!b || !bx) {
    *info = -1;
    return;
  }

  *info = 0;
  int nlv = *nl;
  int nrv = *nr;
  int sqrev = *sqre;
  int nrhsv = *nrhs;
  int ldbv = *ldb;
  int ldbxv = *ldbx;
  int givptrv = *givptr;
  int kv = *k;

  /* Validate input */
  if (nlv < 0) {
    *info = -2;
    return;
  }
  if (nrv < 0) {
    *info = -3;
    return;
  }
  if (nrhsv < 0) {
    *info = -5;
    return;
  }
  if (ldbv < nlv + nrv + sqrev) {
    *info = -7;
    return;
  }
  if (ldbxv < nlv + nrv + sqrev) {
    *info = -9;
    return;
  }

  /* Quick return */
  if (nlv == 0 || nrv == 0 || nrhsv == 0)
    return;

  int n = nlv + nrv + sqrev;

  /* Copy B to BX */
  for (int j = 0; j < nrhsv; j++) {
    for (int i = 0; i < n; i++) {
      bx[i + j * ldbxv] = b[i + j * ldbv];
    }
  }

  /* Apply Givens rotations */
  for (int i = 0; i < givptrv; i++) {
    int i1 = givcol[i] - 1; /* Convert to 0-based */
    int i2 = givcol[i + (*ldgcol)] - 1;

    float cs = givnum[i];
    float sn = givnum[i + (*ldgnum)];

    /* Apply rotation to each column of BX */
    for (int j = 0; j < nrhsv; j++) {
      float temp1 = bx[i1 + j * ldbxv];
      float temp2 = bx[i2 + j * ldbxv];
      bx[i1 + j * ldbxv] = cs * temp1 + sn * temp2;
      bx[i2 + j * ldbxv] = -sn * temp1 + cs * temp2;
    }
  }

  /* Apply permutation */
  for (int j = 0; j < nrhsv; j++) {
    for (int i = 0; i < n; i++) {
      int pi = perm[i] - 1; /* Convert to 0-based */
      work[pi] = bx[i + j * ldbxv];
    }
    for (int i = 0; i < n; i++) {
      bx[i + j * ldbxv] = work[i];
    }
  }
}

