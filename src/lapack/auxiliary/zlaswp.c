/**
 * @file zlaswp.c
 * @brief ZLASWP - LAPACK auxiliary operation
 */
#include "../../../include/complex_math_builtins.h"

#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void zlaswp_(int *n, double _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx) {
    int nn = *n, ldav = *lda, k1v = *k1 - 1, k2v = *k2 - 1, inc = *incx;
    if (inc > 0) {
        for (int i = k1v; i <= k2v; i++) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    double _Complex temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
}
}
}
}
