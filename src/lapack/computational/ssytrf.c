/* ssytrf - Symmetric indefinite LDL^T factorization (single precision)
 * Delegates to ssytrf_ref internal implementation.
 */
#include <blas_reference.h>

extern int ssytrf_ref(char uplo, int n, float *a, int lda, int *ipiv);

LAPACK_KERNEL FBR_EXPORT void ssytrf_(const char *uplo, const int *n, float *a, const int *lda,
                           int *ipiv, float *work, const int *lwork, int *info) {
    (void)work; (void)lwork;
    if (!n || !info) return;
    *info = ssytrf_ref(*uplo, *n, a, *lda, ipiv);
}

FBR_EXPORT void ssytrf(const char *uplo, const int *n, float *a, const int *lda,
            int *ipiv, float *work, const int *lwork, int *info) {
    ssytrf_(uplo, n, a, lda, ipiv, work, lwork, info);
}
