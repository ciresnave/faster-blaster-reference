#include <blas_reference.h>
#include <string.h>

/* QR factorization (tall-skinny) */
#include <stddef.h>
LAPACK_KERNEL FBR_EXPORT void sgeqrt_(const int *m, const int *n, const int *nb, float *A, const int *lda,
                                      const float *t, const int *ldt, float *work, int *info) {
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
    float *tau = work;
    int geqrf_lwork = (n_val > 1) ? n_val : 1;

    sgeqrf_(&m_val, &n_val, A, &lda_val, tau, &work[n_val], &geqrf_lwork, info);
}
