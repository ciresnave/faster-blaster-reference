/* dsytrs - Solve symmetric indefinite system after factorization (double precision)
 * Delegates to dsytrs_ref internal implementation.
 */
#include <blas_reference.h>

extern int dsytrs_ref(const char *uplo, int n, int nrhs, const double *a, int lda,
                      const int *ipiv, double *b, int ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void dsytrs_(const char *uplo, const int *n, const int *nrhs,
                           const double *a, const int *lda, const int *ipiv,
                           double *b, const int *ldb, int *info) {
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

        dsytrs_ref(&upper, n_val, nrhs_val, a, *lda, ipiv, b, *ldb, info);
    }
}

