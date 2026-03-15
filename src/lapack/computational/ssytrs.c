/* ssytrs - Solve symmetric indefinite system after factorization (single precision)
 * Delegates to ssytrs_ref internal implementation.
 */
#include <blas_reference.h>

extern int ssytrs_ref(const char *uplo, int n, int nrhs, const float *a, int lda,
                      const int *ipiv, float *b, int ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void ssytrs_(const char *uplo, const int *n, const int *nrhs,
                           const float *a, const int *lda, const int *ipiv,
                           float *b, const int *ldb, int *info) {
    if (!n || !nrhs || !info) return;
    ssytrs_ref(uplo, *n, *nrhs, a, *lda, ipiv, b, *ldb, info);
}

FBR_EXPORT void ssytrs(const char *uplo, const int *n, const int *nrhs,
            const float *a, const int *lda, const int *ipiv,
            float *b, const int *ldb, int *info) {
    ssytrs_(uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}
