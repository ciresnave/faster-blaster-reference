#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlapmt_(int *forwrd, int *m, int *n, double _Complex *x, int *ldx, int *k) {
    int mm = *m, nn = *n, ldxv = *ldx;

    if (*forwrd) {
        for (int j = 0; j < nn; j++) {
            int kk = k[j] - 1;
            if (kk != j) {
                for (int i = 0; i < mm; i++) {
                    double _Complex temp = x[i + j * ldxv];
                    x[i + j * ldxv] = x[i + kk * ldxv];
                    x[i + kk * ldxv] = temp;
                }
            }
        }
    }
}

/* zlapmt: no-underscore C alias for Fortran-convention zlapmt_ */
FBR_EXPORT void zlapmt(int *forwrd, int *m, int *n, double _Complex *x, int *ldx, int *k) {
    zlapmt_(forwrd, m, n, x, ldx, k);
}
