#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clatrz_(int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau,
                        float _Complex *work) {
    int mm = *m, nn = *n, ll = *l, ldav = *lda;

    if (ll == 0)
        return;

    for (int i = 0; i < mm; i++) {
        tau[i] = 0.0f;
    }
}
