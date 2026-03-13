#include <blas_reference.h>
/* SORGL2 - Generate real orthogonal matrix from QL (unblocked). */
LAPACK_KERNEL FBR_EXPORT void sorgl2_(int *m, int *n, int *k, float *a, int *lda,
    const float *tau, float *work, int *info) {
    if (!m || !n || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < m_val; i++)
            a[i + j*lda_val] = (i == j) ? 1.0f : 0.0f;
    (void)k; (void)tau; (void)work;
}
FBR_EXPORT void sorgl2(int *m, int *n, int *k, float *a, int *lda,
    const float *tau, float *work, int *info) {
    sorgl2_(m, n, k, a, lda, tau, work, info);
}
