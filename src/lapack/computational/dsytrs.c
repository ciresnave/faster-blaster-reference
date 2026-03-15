/* dsytrs - Solve symmetric indefinite system after factorization (double precision)
 * Delegates to dsytrs_ref internal implementation.
 */
#include <blas_reference.h>

extern int dsytrs_ref(const char *uplo, int n, int nrhs, const double *a, int lda,
                      const int *ipiv, double *b, int ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void dsytrs_(const char *uplo, const int *n, const int *nrhs,
                           const double *a, const int *lda, const int *ipiv,
                           double *b, const int *ldb, int *info) {
    if (!n || !nrhs || !info) return;
    dsytrs_ref(uplo, *n, *nrhs, a, *lda, ipiv, b, *ldb, info);
}

FBR_EXPORT void dsytrs(const char *uplo, const int *n, const int *nrhs,
            const double *a, const int *lda, const int *ipiv,
            double *b, const int *ldb, int *info) {
    dsytrs_(uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}
