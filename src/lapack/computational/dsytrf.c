/* dsytrf - Symmetric indefinite LDL^T factorization (double precision)
 * Delegates to dsytrf_ref internal implementation.
 */
#include <blas_reference.h>

extern int dsytrf_ref(char uplo, int n, double *a, int lda, int *ipiv);

LAPACK_KERNEL FBR_EXPORT void dsytrf_(const char *uplo, const int *n, double *a, const int *lda,
                           int *ipiv, double *work, const int *lwork, int *info) {
    if (!uplo || !n || !lda || !lwork || !info) {
        return;
    }

    {
        int n_val = *n;
        int lda_val = *lda;
        int min_lda = (n_val > 0) ? n_val : 1;
        double work_query = (double)min_lda;
        char upper = (char)toupper((unsigned char)*uplo);

        *info = 0;
        if (upper != 'U' && upper != 'L') {
            *info = -1;
            return;
        }
        if (n_val < 0) {
            *info = -2;
            return;
        }
        if (lda_val < min_lda) {
            *info = -4;
            return;
        }
        if (*lwork == -1) {
            if (work) {
                work[0] = work_query;
            }
            return;
        }
        if (*lwork < 1) {
            *info = -7;
            return;
        }
        if (n_val == 0) {
            return;
        }
        if (!a || !ipiv) {
            return;
        }

        *info = dsytrf_ref(upper, n_val, a, lda_val, ipiv);
        return;
    }
}

