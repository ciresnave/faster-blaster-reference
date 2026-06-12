#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlatrz_(int *m, int *n, int *l, double *a, int *lda, double *tau, double *work) {
    if (m == NULL || n == NULL || l == NULL || a == NULL || lda == NULL || tau == NULL || work == NULL) {
        return;
    }

    const int mm = *m;
    const int nn = *n;
    const int ll = *l;
    const int ldav = *lda;
    const char side = 'R';

    if (mm <= 0) {
        return;
    }
    if (ldav < mm) {
        return;
    }
    if (nn == mm || ll == 0) {
        for (int i = 0; i < mm; ++i) {
            tau[i] = 0.0;
        }
        return;
    }

    for (int i = mm - 1; i >= 0; --i) {
        int reflector_order = ll + 1;
        int apply_rows = i;
        int apply_cols = nn - i;
        int inc = ldav;
        double *alpha = &a[i + i * ldav];
        double *vector = &a[i + (nn - ll) * ldav];

        dlarfg_(&reflector_order, alpha, vector, &inc, &tau[i]);

        if (apply_rows > 0) {
            dlarz_((char *)&side, &apply_rows, &apply_cols, l, vector, &inc, &tau[i], &a[i * ldav], lda, work);
        }
    }
}
