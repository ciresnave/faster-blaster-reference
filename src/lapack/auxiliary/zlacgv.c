#include <blas_reference.h>
#include <math.h>

/**
 * @file zlacgv.c
 * @brief ZLACGV - LAPACK auxiliary operation
 */

LAPACK_AUX
void zlacgv_(int *n, double _Complex *x, int *incx) {
    int nn = *n;
    int inc = *incx;
    if (nn <= 0 || inc <= 0) {
        return;
    }
    if (inc == 1) {
        for (int i = 0; i < nn; i++) {
            x[i] = conj(x[i]);
        }
    }
}
