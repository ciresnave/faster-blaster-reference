#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlatrz_(int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau,
                                   double _Complex *work) {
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
        double _Complex alpha = conj(a[i + i * ldav]);
        double _Complex tau_apply;
        double _Complex *vector = &a[i + (nn - ll) * ldav];

        zlacgv_(l, vector, &inc);
        zlarfg_(&reflector_order, &alpha, vector, &inc, &tau[i]);
        tau[i] = conj(tau[i]);

        if (apply_rows > 0) {
            tau_apply = conj(tau[i]);
            zlarz_((char *)&side, &apply_rows, &apply_cols, l, vector, &inc, &tau_apply, &a[i * ldav], lda, work);
        }

        a[i + i * ldav] = conj(alpha);
    }
}
