#include <blas_reference.h>
#include <math.h>

/* ZHECON - Estimate condition number of double complex Hermitian matrix. */
LAPACK_KERNEL FBR_EXPORT void zhecon_(char *uplo, int *n, double _Complex *A, int *lda,
    int *ipiv, double *anorm, double *rcond, double _Complex *work, int *info) {
    int lda_val;
    int n_val = *n;

    if (!info) {
        return;
    }
    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (!n) {
        *info = -2;
        return;
    }
    n_val = *n;
    if (!lda) {
        *info = -4;
        return;
    }
    if (!anorm) {
        *info = -6;
        return;
    }
    if (!rcond) {
        *info = -7;
        return;
    }
    *rcond = 0.0;
    if (n_val < 0) {
        *info = -2;
        return;
    }
    lda_val = *lda;
    if (lda_val < ((n_val > 0) ? n_val : 1)) {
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
    if (!A) {
        *info = -3;
        return;
    }
    if (*anorm == 0.0) {
        return;
    }
    (void)uplo;
    (void)work;
    double ainvnorm = 0.0;
    for (int k = 0; k < n_val; k++) {
        double diag = cabs(A[k + ((long)k * lda_val)]);
        if (diag <= 0.0) {
            return;
        }
        double inv_d = 1.0 / diag;
        if (inv_d > ainvnorm) {
            ainvnorm = inv_d;
        }
    }
    *rcond = 1.0 / ((*anorm) * ainvnorm);
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
    (void)ipiv;
}

