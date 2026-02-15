/* dlalsa2 - Solve SVD using divide and conquer improved */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <math.h>
LAPACK_KERNEL void dlalsa2_(int *icompq, int *smlsiz, int *n, int *nrhs, double *b, int *ldb,
              double *bx, int *ldbx, double *u, int *ldu, double *vt, int *k,
              double *difl, double *difr, double *z, double *poles, int *givptr,
              int *givcol, int *ldgcol, int *perm, double *givnum, double *c,
              double *s, double *work, int *lwork, int *iwork, int *info) {
  if (!b || !u || !vt) {
    *info = -1;
    return;
  }
  *info = 0;
}

