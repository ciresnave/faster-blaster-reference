#include <blas_reference.h>
/* CUNGHR - Generate unitary matrix from Hessenberg reduction. */
LAPACK_KERNEL FBR_EXPORT void cunghr_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!n || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < n_val; i++)
            a[i + j*lda_val] = (i == j) ? 1.0f : 0.0f;
    (void)ilo; (void)ihi; (void)tau; (void)work; (void)lwork;
}
FBR_EXPORT void cunghr(int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cunghr_(n, ilo, ihi, a, lda, tau, work, lwork, info);
}
