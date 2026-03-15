#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slapmt_(int *forwrd, int *m, int *n, float *x, int *ldx, int *k) {
    int mm = *m, nn = *n, ldxv = *ldx;

    if (*forwrd) {
        for (int j = 0; j < nn; j++) {
            int kk = k[j] - 1;
            if (kk != j) {
                for (int i = 0; i < mm; i++) {
                    float temp = x[i + j * ldxv];
                    x[i + j * ldxv] = x[i + kk * ldxv];
                    x[i + kk * ldxv] = temp;
                }
            }
        }
    }
}

/* slapmt: no-underscore C alias for Fortran-convention slapmt_ */
FBR_EXPORT void slapmt(int *forwrd, int *m, int *n, float *x, int *ldx, int *k) {
    slapmt_(forwrd, m, n, x, ldx, k);
}
