#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void clatrz_(int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau,
                                   float _Complex *work) {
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
        float _Complex alpha = conjf(a[i + i * ldav]);
        float _Complex tau_apply;
        float _Complex *vector = &a[i + (nn - ll) * ldav];

        clacgv_(l, vector, &inc);
        clarfg_(&reflector_order, &alpha, vector, &inc, &tau[i]);
        tau[i] = conjf(tau[i]);

        if (apply_rows > 0) {
            tau_apply = conjf(tau[i]);
            clarz_((char *)&side, &apply_rows, &apply_cols, l, vector, &inc, &tau_apply, &a[i * ldav], lda, work);
        }

        a[i + i * ldav] = conjf(alpha);
    }
}
