/* dgees - Schur decomposition */
#include <blas_reference.h>
#include <stddef.h>


LAPACK_KERNEL void dgees_(char *jobvs, char *sort, int (*select)(const double *, const double *), char *sense, int *n,
                          double *a, int *lda, int *sdim, double *wr, double *wi, double *vs, int *ldvs, double *work,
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
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999; /* Not yet implemented */
    }
}

