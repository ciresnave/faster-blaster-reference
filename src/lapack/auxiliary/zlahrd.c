#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlahrd_(int *n, int *k, int *nb, double _Complex *a, int *lda, double _Complex *tau, double _Complex *t,
                        int *ldt, double _Complex *y, int *ldy) {
    int nn = *n, kk = *k, nbb = *nb, ldav = *lda, ldtv = *ldt, ldyv = *ldy;

    if (nn <= 0 || nbb <= 0)
        return;

    for (int i = 0; i < nbb; i++) {
        tau[i] = 0.0;
    }
}
