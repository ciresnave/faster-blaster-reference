#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clatrz_(int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau,
                        float _Complex *work) {
    int mm = *m, nn = *n, ll = *l, ldav = *lda;

    if (ll == 0)
        return;

    for (int i = 0; i < mm; i++) {
        tau[i] = 0.0f;
    }
}

/* clatrz: no-underscore C alias for Fortran-convention clatrz_ */
FBR_EXPORT void clatrz(int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau,
                        float _Complex *work) {
    clatrz_(m, n, l, a, lda, tau, work);
}
