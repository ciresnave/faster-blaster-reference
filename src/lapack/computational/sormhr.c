/* sormhr - Apply orthogonal matrix from Hessenberg (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void sormhr_(char *side, char *trans, int *m, int *n,
                           int *ilo, int *ihi, float *a, int *lda,
                           float *tau, float *c, int *ldc, float *work,
                           int *lwork, int *info) {
    (void)side; (void)trans; (void)m; (void)n; (void)ilo; (void)ihi;
    (void)a; (void)lda; (void)tau; (void)c; (void)ldc; (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}

