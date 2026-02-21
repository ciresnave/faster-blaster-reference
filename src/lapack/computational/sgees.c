/* sgees - Schur decomposition (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgees_(char *jobvs, char *sort, int (*select)(const float *, const float *), char *sense, int *n,
                          float *a, int *lda, int *sdim, float *wr, float *wi, float *vs, int *ldvs, float *work,
                          int *lwork, int *bwork, int *info) {
    (void)jobvs;
    (void)sort;
    (void)select;
    (void)sense;
    (void)n;
    (void)a;
    (void)lda;
    (void)sdim;
    (void)wr;
    (void)wi;
    (void)vs;
    (void)ldvs;
    (void)work;
    (void)lwork;
    (void)bwork;
    if (info != NULL)
        *info = -999; /* Not yet implemented */
}

