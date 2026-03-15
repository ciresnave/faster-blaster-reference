/* dsytrf - Symmetric indefinite LDL^T factorization (double precision)
 * Delegates to dsytrf_ref internal implementation.
 */
#include <blas_reference.h>

extern int dsytrf_ref(char uplo, int n, double *a, int lda, int *ipiv);

LAPACK_KERNEL FBR_EXPORT void dsytrf_(const char *uplo, const int *n, double *a, const int *lda,
                           int *ipiv, double *work, const int *lwork, int *info) {
    (void)work; (void)lwork;
    if (!n || !info) return;
    *info = dsytrf_ref(*uplo, *n, a, *lda, ipiv);
}

FBR_EXPORT void dsytrf(const char *uplo, const int *n, double *a, const int *lda,
            int *ipiv, double *work, const int *lwork, int *info) {
    dsytrf_(uplo, n, a, lda, ipiv, work, lwork, info);
}
