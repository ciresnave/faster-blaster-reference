#include <blas_reference.h>

extern void cungr2_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *work, int *info);

/* CUNGRQ - Generate unitary matrix from RQ factorization (blocked). */
LAPACK_KERNEL FBR_EXPORT void cungrq_(int *m, int *n, int *k, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    int m_val;
    int n_val;
    int k_val;
    int lda_val;

    if (!m || !n || !k || !lda || !info)
        return;
    *info = 0;
    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0 || *n < *m) {
        *info = -2;
        return;
    }
    if (*k < 0 || *k > *m) {
        *info = -3;
        return;
    }
    if (*lda < ((*m > 0) ? *m : 1)) {
        *info = -5;
        return;
    }
    if (work && lwork && *lwork == -1) {
        work[0] = (float)((*m > 0) ? *m : 1) + 0.0F * _Complex_I;
        return;
    }
    if (*m == 0 || *n == 0) {
        return;
    }
    if (!a || (*k > 0 && !tau)) {
        return;
    }

    m_val = *m;
    n_val = *n;
    k_val = *k;
    lda_val = *lda;
    cungr2_(&m_val, &n_val, &k_val, a, &lda_val, tau, work, info);
}
