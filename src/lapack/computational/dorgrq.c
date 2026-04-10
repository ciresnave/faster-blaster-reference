#include <blas_reference.h>

extern void dorgr2_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *info);

LAPACK_KERNEL FBR_EXPORT void dorgrq_(int *m, int *n, int *k, double *A, int *lda, double *tau, double *work,
                                      int *lwork, int *info) {
    int m_val;
    int n_val;
    int k_val;
    int lda_val;

    if (!m || !n || !k || !lda || !info) {
        return;
    }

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
        work[0] = (double)((*m > 0) ? *m : 1);
        return;
    }
    if (*m == 0 || *n == 0) {
        return;
    }
    if (!A || (*k > 0 && !tau)) {
        return;
    }

    m_val = *m;
    n_val = *n;
    k_val = *k;
    lda_val = *lda;
    dorgr2_(&m_val, &n_val, &k_val, A, &lda_val, tau, work, info);
}
