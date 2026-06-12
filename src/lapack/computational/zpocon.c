#include <blas_reference.h>
#include <math.h>

/* ZPOCON - Condition number estimate for double complex Hermitian positive definite matrix. */
LAPACK_KERNEL FBR_EXPORT void zpocon_(char *uplo, int *n, double _Complex *A, int *lda,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info) {
    if (!n || !lda || !anorm || !rcond || !info) {
        if (info) {
            *info = 0;
        }
        if (rcond) {
            *rcond = 0.0;
        }
        return;
    }

    int n_val = *n;
    int lda_val = *lda;
    *info = 0;
    *rcond = 0.0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (lda_val < ((n_val > 1) ? n_val : 1)) {
        *info = -4;
        return;
    }
    if (*anorm < 0.0) {
        *info = -5;
        return;
    }
    if (n_val == 0) {
        *rcond = 1.0;
        return;
    }
    if (*anorm == 0.0 || !A || !work) {
        return;
    }
    double min_diag = 1.0E300;
    for (int i = 0; i < n_val; i++) {
        double d = cabs(A[i + i*lda_val]);
        if (d < min_diag) min_diag = d;
    }
    if (min_diag <= 0.0) {
        return;
    }
    *rcond = (min_diag * min_diag) / (*anorm * (double)n_val);
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
    (void)rwork;
}

