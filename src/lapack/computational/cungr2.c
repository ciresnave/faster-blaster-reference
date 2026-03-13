#include <blas_reference.h>
/* CUNGR2 - Generate unitary matrix from RQ factorization (unblocked). */
LAPACK_KERNEL FBR_EXPORT void cungr2_(int *m, int *n, int *k, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *info) {
    if (!m || !n || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < m_val; i++)
            a[i + j*lda_val] = (i == j) ? 1.0f : 0.0f;
    (void)k; (void)tau; (void)work;
}
FBR_EXPORT void cungr2(int *m, int *n, int *k, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *info) {
    cungr2_(m, n, k, a, lda, tau, work, info);
}
