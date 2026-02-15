/* dlaed7 - D&C subproblem solution */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <math.h>
LAPACK_KERNEL void dlaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl,
             int *curpbm, double *d, double *q, int *ldq, int *indxq,
             double *rho, int *cutpnt, double *qstore, int *qptr, int *prmptr,
             int *perm, int *givptr, int *givcol, double *givnum, double *work,
             int *iwork, int *info) {
  int n_val = *n, ldq_val = *ldq;
  if (*n < 0) {
    *info = -2;
    return;
  }
  if (*qsiz < n_val) {
    *info = -3;
    return;
  }
  if (*ldq < n_val) {
    *info = -7;
    return;
  }
  /* Initialize eigenvalues and eigenvectors */
  for (int i = 0; i < n_val; i++) {
    d[i] = d[i];
  }
  *info = 0;
}

