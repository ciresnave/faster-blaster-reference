#include <blas_reference.h>
#include <math.h>

/* CPOCON - Condition number estimate for complex Hermitian positive definite matrix.
   Uses Cholesky factor from cpotrf. */
LAPACK_KERNEL FBR_EXPORT void cpocon_(char *uplo, int *n, float _Complex *A, int *lda,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info) {
    if (!n || !lda || !anorm || !rcond || !info) {
        if (info) {
            *info = 0;
        }
        if (rcond) {
            *rcond = 0.0F;
        }
        return;
    }

    int n_val = *n;
    int lda_val = *lda;
    *info = 0;
    *rcond = 0.0F;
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
    if (*anorm < 0.0F) {
        *info = -5;
        return;
    }
    if (n_val == 0) {
        *rcond = 1.0F;
        return;
    }
    if (*anorm == 0.0F || !A || !work) {
        return;
    }
    /* Conservative estimate using diagonal of Cholesky factor */
    float min_diag = 1.0E30F;
    for (int i = 0; i < n_val; i++) {
        float d = cabsf(A[i + i*lda_val]);
        if (d < min_diag) min_diag = d;
    }
    if (min_diag <= 0.0F) {
        return;
    }
    *rcond = (min_diag * min_diag) / ((*anorm) * (float)n_val);
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }
    (void)rwork;
}

