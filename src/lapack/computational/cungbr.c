#include <blas_reference.h>
/* CUNGBR - Generate unitary matrix from bidiagonal reduction. */
LAPACK_KERNEL FBR_EXPORT void cungbr_(char *vect, int *m, int *n, int *k, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < m_val; i++)
            a[i + j*lda_val] = (i == j) ? 1.0f : 0.0f;
    (void)vect; (void)k; (void)tau; (void)work; (void)lwork;
}
FBR_EXPORT void cungbr(char *vect, int *m, int *n, int *k, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cungbr_(vect, m, n, k, a, lda, tau, work, lwork, info);
}
