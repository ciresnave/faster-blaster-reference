/* ssyev - Symmetric eigenvalue problem (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void ssyev_(char *jobz, char *uplo, int *n, float *a, int *lda,
                          float *w, float *work, int *lwork, int *info) {
    (void)jobz; (void)uplo; (void)n; (void)a; (void)lda; (void)w;
    (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}

