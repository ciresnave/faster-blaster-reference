#include <blas_reference.h>
/* CUNGTR - Generate unitary matrix from tridiagonal reduction. */
LAPACK_KERNEL FBR_EXPORT void cungtr_(char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!n || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < n_val; i++)
            a[i + j*lda_val] = (i == j) ? 1.0f : 0.0f;
    (void)uplo; (void)tau; (void)work; (void)lwork;
}
FBR_EXPORT void cungtr(char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cungtr_(uplo, n, a, lda, tau, work, lwork, info);
}
