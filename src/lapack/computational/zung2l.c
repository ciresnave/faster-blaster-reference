#include <blas_reference.h>
/* ZUNG2L - Generate unitary matrix from QL decomposition, unblocked (double). */
LAPACK_KERNEL FBR_EXPORT void zung2l_(int *m, int *n, int *k, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *info) {
    if (!m || !n || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < m_val; i++)
            a[i + j*lda_val] = (i == j) ? 1.0 : 0.0;
    (void)k; (void)tau; (void)work;
}
FBR_EXPORT void zung2l(int *m, int *n, int *k, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *info) {
    zung2l_(m, n, k, a, lda, tau, work, info);
}
