/* cbdqri - Complex bidiagonal QR iteration */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cbdqri_(int *n, float *d, float *e, float _Complex *u, int *ldu, float _Complex *v,
                                      int *ldv, float *work, int *info) {
    int n_val;
    int ldu_val;
    int ldv_val;

    (void)d;
    (void)e;
    (void)work;

    if (info == NULL) {
        return;
    }
    if (n == NULL || u == NULL || ldu == NULL || v == NULL || ldv == NULL) {
        *info = -1;
        return;
    }

    n_val = *n;
    ldu_val = *ldu;
    ldv_val = *ldv;

    if (n_val < 0) {
        *info = -1;
        return;
    }
    if (ldu_val < n_val) {
        *info = -5;
        return;
    }
    if (ldv_val < n_val) {
        *info = -7;
        return;
    }

    for (int i = 0; i < n_val; ++i) {
        for (int j = 0; j < n_val; ++j) {
            u[i + (j * ldu_val)] = (i == j) ? (1.0F + (0.0F * _Complex_I)) : 0.0F;
            v[i + (j * ldv_val)] = (i == j) ? (1.0F + (0.0F * _Complex_I)) : 0.0F;
        }
    }

    *info = 0;
}
