/* sgeev - Eigenvalue decomposition (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgeev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *wr, float *wi, float *vl,
                          int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info) {
    (void)jobvl;
    (void)jobvr;
    (void)n;
    (void)a;
    (void)lda;
    (void)wr;
    (void)wi;
    (void)vl;
    (void)ldvl;
    (void)vr;
    (void)ldvr;
    (void)work;
    (void)lwork;
    if (info != NULL)
        *info = -999; /* Not yet implemented */
}

