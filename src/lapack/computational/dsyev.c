/* dsyev - Symmetric eigenvalue problem (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void dsyev_(char *jobz, char *uplo, int *n, double *a, int *lda,
                          double *w, double *work, int *lwork, int *info) {
    (void)jobz; (void)uplo; (void)n; (void)a; (void)lda; (void)w;
    (void)work; (void)lwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

