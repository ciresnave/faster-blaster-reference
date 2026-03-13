#include <blas_reference.h>
#include <math.h>

/* ZPOCON - Condition number estimate for double complex Hermitian positive definite matrix. */
LAPACK_KERNEL FBR_EXPORT void zpocon_(char *uplo, int *n, double _Complex *A, int *lda,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info) {
    if (!n || !anorm || !rcond || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    *rcond = 0.0;
    if (n_val <= 0) return;
    if (*anorm == 0.0) return;
    double min_diag = 1e300;
    for (int i = 0; i < n_val; i++) {
        double d = cabs(A[i + i*lda_val]);
        if (d < min_diag) min_diag = d;
    }
    if (min_diag <= 0.0) { *rcond = 0.0; return; }
    *rcond = (min_diag * min_diag) / (*anorm * (double)n_val);
    if (*rcond > 1.0) *rcond = 1.0;
    (void)uplo; (void)A; (void)lda; (void)work; (void)rwork;
}

FBR_EXPORT void zpocon(char *uplo, int *n, double _Complex *A, int *lda,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info) {
    zpocon_(uplo, n, A, lda, anorm, rcond, work, rwork, info);
}
