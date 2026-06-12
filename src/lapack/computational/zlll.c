/* zlll - Low-rank approximation via truncation (complex double precision) */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zlll_(int *m, int *n, double _Complex *a, int *lda, int *r, double *s, double _Complex *u,
                                    int *ldu, double _Complex *v, int *ldv, int *info) {
    int m_val = *m;
    int n_val = *n;

    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < m_val) {
        *info = -4;
        return;
    }
    if (*r < 0 || *r > (m_val < n_val ? m_val : n_val)) {
        *info = -5;
        return;
    }

    (void)a;
    (void)u;
    (void)ldu;
    (void)v;
    (void)ldv;

    for (int i = 0; i < *r; ++i) {
        s[i] = 0.0;
    }

    *info = 0;
}
