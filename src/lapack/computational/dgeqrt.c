/* QR tall-skinny */
#include <stddef.h>
#include <blas_reference.h>
#include <string.h>

/* QR factorization (tall-skinny) */
LAPACK_KERNEL FBR_EXPORT void dgeqrt_(const int *m, const int *n, const int *nb, double *A, const int *lda,
                                      const double *t, const int *ldt, double *work, int *info) {
    int m_val = *m;
    int n_val = *n;
    int nb_val = *nb;
    int lda_val = *lda;
    *info = 0;
    (void)t;
    (void)ldt;

    if (m_val <= 0 || n_val <= 0 || nb_val <= 0) {
        return;
    }

    /* Simplified: just perform standard QR decomposition */
    double *tau = work;
    int geqrf_lwork = (n_val > 1) ? n_val : 1;

    dgeqrf_(&m_val, &n_val, A, &lda_val, tau, &work[n_val], &geqrf_lwork, info);
}
