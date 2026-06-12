#include <blas_reference.h>
#include <math.h>

/* DSYCON - Condition number estimate for real double symmetric matrix. */
LAPACK_KERNEL FBR_EXPORT void dsycon_(char *uplo, int *n, double *A, int *lda,
    int *ipiv, double *anorm, double *rcond, double *work, int *iwork, int *info) {
    if (!uplo || !n || !lda || !anorm || !rcond || !info)
        return;
    int n_val = *n;
    *info = 0;
    *rcond = 0.0;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (*lda < (n_val > 0 ? n_val : 1)) {
        *info = -4;
        return;
    }
    if (*anorm < 0.0) {
        *info = -6;
        return;
    }
    if (n_val == 0) {
        *rcond = 1.0;
        return;
    }
    if (*anorm == 0.0) return;
    (void)work;
    (void)iwork;
    double ainvnorm = 0.0;
    for (int k = 0; k < n_val; k++) {
        double diag = fabs(A[k + (long)k * (*lda)]);
        if (diag <= 0.0)
            return;
        double inv_d = 1.0 / diag;
        if (inv_d > ainvnorm)
            ainvnorm = inv_d;
    }
    *rcond = 1.0 / ((*anorm) * ainvnorm);
    if (*rcond > 1.0)
        *rcond = 1.0;
    (void)ipiv;
}

