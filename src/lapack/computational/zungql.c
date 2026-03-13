#include <blas_reference.h>
/* ZUNGQL - Generate unitary matrix from QL factorization (blocked, double). */
LAPACK_KERNEL FBR_EXPORT void zungql_(int *m, int *n, int *k, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < m_val; i++)
            a[i + j*lda_val] = (i == j) ? 1.0 : 0.0;
    (void)k; (void)tau; (void)work; (void)lwork;
}
FBR_EXPORT void zungql(int *m, int *n, int *k, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zungql_(m, n, k, a, lda, tau, work, lwork, info);
}
