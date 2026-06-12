#include <blas_reference.h>

extern int zsytrf_ref(char uplo, int n, double _Complex *a, int lda, int *ipiv);

/* ZSYTRF - Bunch-Kaufman factorization of complex double symmetric matrix. */
LAPACK_KERNEL FBR_EXPORT void zsytrf_(char *uplo, int *n, double _Complex *a, int *lda,
    int *ipiv, double _Complex *work, int *lwork, int *info) {
    int lda_val;
    int min_lda;
    int n_val;
    double _Complex work_query;
    char upper;

    if (!uplo || !n || !lda || !lwork || !info) {
        return;
    }

    n_val = *n;
    lda_val = *lda;
    min_lda = (n_val > 0) ? n_val : 1;
    work_query = (double _Complex)min_lda;
    upper = (char)toupper((unsigned char)*uplo);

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

    *info = zsytrf_ref(upper, n_val, a, lda_val, ipiv);
}
