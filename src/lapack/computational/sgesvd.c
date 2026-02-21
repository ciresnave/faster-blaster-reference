/* sgesvd - Singular value decomposition (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *a, int *lda,
                           float *s, float *u, int *ldu, float *vt, int *ldvt,
                           float *work, int *lwork, int *info) {
    (void)jobu; (void)jobvt; (void)m; (void)n; (void)a; (void)lda;
    (void)s; (void)u; (void)ldu; (void)vt; (void)ldvt; (void)work; (void)lwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

