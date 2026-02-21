/* dgesvd - Singular value decomposition */
#include <blas_reference.h>
#include <stddef.h>


LAPACK_KERNEL void dgesvd_(char *jobu, char *jobvt, int *m, int *n, double *A, int *lda, double *S, double *U, int *ldu,
                           double *VT, int *ldvt, double *work, int *lwork, int *info) {
    (void)jobu;
    (void)jobvt;
    (void)m;
    (void)n;
    (void)A;
    (void)lda;
    (void)S;
    (void)U;
    (void)ldu;
    (void)VT;
    (void)ldvt;
    (void)work;
    (void)lwork;
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999; /* Not yet implemented */
    }
}

