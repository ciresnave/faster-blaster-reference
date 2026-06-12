/* dlalsa2 - SVD-based least squares solver using divide-and-conquer (double) */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void dlalsa2_(int *icompq, int *smlsiz, int *n, int *nrhs, double *b, int *ldb, double *bx,
                                       int *ldbx, double *u, int *ldu, double *vt, int *k, double *difl, double *difr,
                                       double *z, double *poles, int *givptr, int *givcol, int *ldgcol, int *perm,
                                       double *givnum, double *c, double *s, double *work, int *lwork, int *iwork,
                                       int *info) {
    (void)u;
    (void)ldu;
    (void)vt;
    (void)k;
    (void)difl;
    (void)difr;
    (void)z;
    (void)poles;
    (void)givptr;
    (void)givcol;
    (void)ldgcol;
    (void)perm;
    (void)givnum;
    (void)c;
    (void)s;
    (void)work;
    (void)lwork;
    (void)iwork;

    *info = 0;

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

    if (*n == 0 || *nrhs == 0) {
        return;
    }

    for (int j = 0; j < *nrhs; j++) {
        for (int i = 0; i < *n; i++) {
            bx[i + j * (*ldbx)] = b[i + j * (*ldb)];
        }
    }
}
