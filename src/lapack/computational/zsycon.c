#include <blas_reference.h>
#include <math.h>

/* ZSYCON - Condition number estimate for double complex symmetric matrix. */
LAPACK_KERNEL FBR_EXPORT void zsycon_(char *uplo, int *n, double _Complex *A, int *lda,
    int *ipiv, double *anorm, double *rcond, double _Complex *work, int *info) {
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
    double ainvnorm = 0.0;
    for (int k = 0; k < n_val; k++) {
        double diag = cabs(A[k + (long)k * (*lda)]);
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

