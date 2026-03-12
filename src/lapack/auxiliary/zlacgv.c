#include <blas_reference.h>

/**
 * @file zlacgv.c
 * @brief ZLACGV - LAPACK auxiliary operation
 */

LAPACK_AUX
FBR_EXPORT void zlacgv_(int *n, double _Complex *x, int *incx) {
    int nn = *n;
    int inc = *incx;
    if (nn <= 0 || inc <= 0) {
        return;
    }
    for (int i = 0; i < nn; i++) {
        x[i * inc] = conj(x[i * inc]);
    }
}

