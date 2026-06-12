#include <blas_reference.h>
#include <stdlib.h>

extern void zsytrs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b,
                    int *ldb, int *info);
/* ZSYTRI - Compute inverse using complex double symmetric factorization. */
LAPACK_KERNEL FBR_EXPORT void zsytri_(char *uplo, int *n, double _Complex *a, int *lda,
    const int *ipiv, double _Complex *work, int *info) {
    double _Complex *inverse;
    int one = 1;
    int solve_ldb;
    char uplo_val;

    if (!info || !n || !uplo || !lda) return;
    uplo_val = *uplo;
    if (uplo_val >= 'a' && uplo_val <= 'z') {
        uplo_val = (char)(uplo_val - ('a' - 'A'));
    }

    int n_val = *n, lda_val = *lda;
    *info = 0;
    if (uplo_val != 'U' && uplo_val != 'L') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -4;
        return;
    }
    if (n_val == 0) {
        return;
    }
    if (!a || !ipiv) {
        return;
    }

    inverse = (double _Complex *)malloc((size_t)n_val * (size_t)n_val * sizeof(*inverse));
    if (!inverse) {
        return;
    }

    solve_ldb = n_val;
    for (int column = 0; column < n_val; ++column) {
        for (int row = 0; row < n_val; ++row) {
            inverse[row + (column * n_val)] = 0.0;
        }
        inverse[column + (column * n_val)] = 1.0;

        zsytrs_(&uplo_val, n, &one, a, lda, (int *)ipiv, &inverse[column * n_val], &solve_ldb, info);
        if (*info != 0) {
            free(inverse);
            return;
        }
    }

    for (int column = 0; column < n_val; ++column) {
        for (int row = 0; row < n_val; ++row) {
            a[row + (column * lda_val)] = inverse[row + (column * n_val)];
        }
    }

    free(inverse);
    (void)work;
}
