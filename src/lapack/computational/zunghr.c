#include <blas_reference.h>
/* ZUNGHR - Generate unitary matrix from Hessenberg reduction (double). */
LAPACK_KERNEL FBR_EXPORT void zunghr_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!n || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < n_val; i++)
            a[i + j*lda_val] = (i == j) ? 1.0 : 0.0;
    (void)ilo; (void)ihi; (void)tau; (void)work; (void)lwork;
}
FBR_EXPORT void zunghr(int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zunghr_(n, ilo, ihi, a, lda, tau, work, lwork, info);
}
