#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clapmt_(int *forwrd, int *m, int *n, float _Complex *x, int *ldx, int *k) {
    int mm = *m, nn = *n, ldxv = *ldx;

    if (*forwrd) {
        for (int j = 0; j < nn; j++) {
            int kk = k[j] - 1;
            if (kk != j) {
                for (int i = 0; i < mm; i++) {
                    float _Complex temp = x[i + j * ldxv];
                    x[i + j * ldxv] = x[i + kk * ldxv];
                    x[i + kk * ldxv] = temp;
                }
            }
        }
    }
}
