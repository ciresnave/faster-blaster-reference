/* ssytrs - Solve symmetric indefinite system after factorization (single precision)
 * Delegates to ssytrs_ref internal implementation.
 */
#include <blas_reference.h>

extern int ssytrs_ref(const char *uplo, int n, int nrhs, const float *a, int lda,
                      const int *ipiv, float *b, int ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void ssytrs_(const char *uplo, const int *n, const int *nrhs,
                           const float *a, const int *lda, const int *ipiv,
                           float *b, const int *ldb, int *info) {
    if (!uplo || !n || !nrhs || !a || !lda || !ipiv || !b || !ldb || !info) {
        return;
    }

    {
        char upper = (char)toupper((unsigned char)*uplo);
        int n_val = *n;
        int nrhs_val = *nrhs;
        int min_lda = (n_val > 0) ? n_val : 1;

        *info = 0;
        if (upper != 'U' && upper != 'L') {
            *info = -1;
            return;
        }
        if (n_val < 0) {
            *info = -2;
            return;
        }
        if (nrhs_val < 0) {
            *info = -3;
            return;
        }
        if (*lda < min_lda) {
            *info = -5;
            return;
        }
        if (*ldb < min_lda) {
            *info = -8;
            return;
        }
        if (n_val == 0 || nrhs_val == 0) {
            return;
        }

        ssytrs_ref(&upper, n_val, nrhs_val, a, *lda, ipiv, b, *ldb, info);
    }
}

