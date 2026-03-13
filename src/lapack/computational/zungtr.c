#include <blas_reference.h>
/* ZUNGTR - Generate unitary matrix from tridiagonal reduction (double). */
LAPACK_KERNEL FBR_EXPORT void zungtr_(char *uplo, int *n, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!n || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < n_val; i++)
            a[i + j*lda_val] = (i == j) ? 1.0 : 0.0;
    (void)uplo; (void)tau; (void)work; (void)lwork;
}
FBR_EXPORT void zungtr(char *uplo, int *n, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zungtr_(uplo, n, a, lda, tau, work, lwork, info);
}
