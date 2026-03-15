#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlapmt_(int *forwrd, int *m, int *n, double *x, int *ldx, int *k) {
    int mm = *m, nn = *n, ldxv = *ldx;

    if (*forwrd) {
        for (int j = 0; j < nn; j++) {
            int kk = k[j] - 1;
            if (kk != j) {
                for (int i = 0; i < mm; i++) {
                    double temp = x[i + j * ldxv];
                    x[i + j * ldxv] = x[i + kk * ldxv];
                    x[i + kk * ldxv] = temp;
                }
            }
        }
    }
}

/* dlapmt: no-underscore C alias for Fortran-convention dlapmt_ */
FBR_EXPORT void dlapmt(int *forwrd, int *m, int *n, double *x, int *ldx, int *k) {
    dlapmt_(forwrd, m, n, x, ldx, k);
}
