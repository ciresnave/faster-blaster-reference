#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlatrd_(char *uplo, int *n, int *nb, double _Complex *a, int *lda, double _Complex *e,
                        double _Complex *tau, double _Complex *w, int *ldw) {
    int nn = *n, nbb = *nb;

    if (nn <= 0 || nbb <= 0)
        return;

    for (int i = 0; i < nbb; i++) {
        tau[i] = 0.0;
        if (i < nn - 1) {
            e[i] = 0.0;
        }
    }
}
