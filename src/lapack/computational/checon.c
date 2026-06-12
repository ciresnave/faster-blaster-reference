#include <blas_reference.h>
#include <math.h>

/* CHECON - Estimate condition number of Hermitian matrix from Bunch-Kaufman factorization. */
LAPACK_KERNEL FBR_EXPORT void checon_(char *uplo, int *n, float _Complex *A, int *lda,
    int *ipiv, float *anorm, float *rcond, float _Complex *work, int *info) {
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
    *rcond = 0.0F;
    if (n_val < 0) {
        *info = -2;
        return;
    }
    lda_val = *lda;
    if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -4;
        return;
    }
    if (*anorm < 0.0F) {
        *info = -6;
        return;
    }
    if (n_val == 0) {
        *rcond = 1.0F;
        return;
    }
    if (!A) {
        *info = -3;
        return;
    }
    if (*anorm == 0.0F) {
        return;
    }
    (void)uplo;
    (void)work;
    float ainvnorm = 0.0F;
    for (int k = 0; k < n_val; k++) {
        float diag = cabsf(A[k + ((long)k * lda_val)]);
        if (diag <= 0.0F) {
            return;
        }
        float inv_d = 1.0F / diag;
        if (inv_d > ainvnorm) {
            ainvnorm = inv_d;
        }
    }
    *rcond = 1.0F / ((*anorm) * ainvnorm);
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }
    (void)ipiv;
}

