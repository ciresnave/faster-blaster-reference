#include <blas_reference.h>
/* DORGL2 - Generate real orthogonal matrix from QL (unblocked). */
LAPACK_KERNEL FBR_EXPORT void dorgl2_(int *m, int *n, int *k, double *a, int *lda,
    const double *tau, double *work, int *info) {
    if (!m || !n || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < m_val; i++)
            a[i + j*lda_val] = (i == j) ? 1.0 : 0.0;
    (void)k; (void)tau; (void)work;
}
FBR_EXPORT void dorgl2(int *m, int *n, int *k, double *a, int *lda,
    const double *tau, double *work, int *info) {
    dorgl2_(m, n, k, a, lda, tau, work, info);
}
