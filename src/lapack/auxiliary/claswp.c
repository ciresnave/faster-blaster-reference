/**
 * @file claswp.c
 * @brief CLASWP - Perform a series of row interchanges on a complex matrix
 *
 * Applies row interchanges to a general complex matrix A using pivot array.
 * Rows k1..k2 (1-based) are interchanged as specified by ipiv[].
 * incx > 0: apply pivots k1..k2 in forward order
 * incx < 0: apply pivots k2..k1 in backward order (undo forward)
 */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void claswp_(int *n, float _Complex *a, int *lda, int *k1, int *k2,
                        int *ipiv, int *incx) {
    int nn = *n, ldav = *lda, k1v = *k1 - 1, k2v = *k2 - 1, inc = *incx;

    if (nn <= 0) return;

    if (inc > 0) {
        for (int i = k1v; i <= k2v; i++) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    float _Complex temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
            }
        }
    } else if (inc < 0) {
        for (int i = k2v; i >= k1v; i--) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    float _Complex temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
            }
        }
    }
}

