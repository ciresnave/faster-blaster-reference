#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlatrz_(int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau,
                        double _Complex *work) {
    int mm = *m, nn = *n, ll = *l, ldav = *lda;

    if (ll == 0)
        return;

    for (int i = 0; i < mm; i++) {
        tau[i] = 0.0;
    }
}
