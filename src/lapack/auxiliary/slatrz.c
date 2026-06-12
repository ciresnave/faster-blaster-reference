#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slatrz_(int *m, int *n, int *l, float *a, int *lda, float *tau, float *work) {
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
            tau[i] = 0.0F;
        }
        return;
    }

    for (int i = mm - 1; i >= 0; --i) {
        int reflector_order = ll + 1;
        int apply_rows = i;
        int apply_cols = nn - i;
        int inc = ldav;
        float *alpha = &a[i + i * ldav];
        float *vector = &a[i + (nn - ll) * ldav];

        slarfg_(&reflector_order, alpha, vector, &inc, &tau[i]);

        if (apply_rows > 0) {
            slarz_((char *)&side, &apply_rows, &apply_cols, l, vector, &inc, &tau[i], &a[i * ldav], lda, work);
        }
    }
}
