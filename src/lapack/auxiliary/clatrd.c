#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clatrd_(char *uplo, int *n, int *nb, float _Complex *a, int *lda, float _Complex *e,
                        float _Complex *tau, float _Complex *w, int *ldw) {
    int nn = *n, nbb = *nb;

    if (nn <= 0 || nbb <= 0)
        return;

    for (int i = 0; i < nbb; i++) {
        tau[i] = 0.0f;
        if (i < nn - 1) {
            e[i] = 0.0f;
        }
    }
}
