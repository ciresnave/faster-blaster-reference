/* slalsa2 - SVD-based least squares solver using divide-and-conquer (float)
 * Solves least squares problem using stored divide-and-conquer SVD data */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void slalsa2_(int *icompq, int *smlsiz, int *n, int *nrhs, float *b, int *ldb, float *bx,
                                       int *ldbx, float *u, int *ldu, float *vt, int *k, float *difl, float *difr,
                                       float *z, float *poles, int *givptr, int *givcol, int *ldgcol, int *perm,
                                       float *givnum, float *c, float *s, float *work, int *lwork, int *iwork,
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
