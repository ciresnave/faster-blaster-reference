#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlagtm_(char *trans, int *n, int *nrhs, double *alpha, double *dl, double *d, double *du, double *x,
                        int *ldx, double *beta, double *b, int *ldb) {
    int nn = *n, nrhss = *nrhs, ldxv = *ldx, ldbv = *ldb;

    for (int j = 0; j < nrhss; j++) {
        for (int i = 0; i < nn; i++) {
            b[i + j * ldbv] *= (*beta);
        }
    }
}

/* dlagtm: no-underscore C alias for Fortran-convention dlagtm_ */
FBR_EXPORT void dlagtm(char *trans, int *n, int *nrhs, double *alpha, double *dl, double *d, double *du, double *x,
                        int *ldx, double *beta, double *b, int *ldb) {
    dlagtm_(trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb);
}
