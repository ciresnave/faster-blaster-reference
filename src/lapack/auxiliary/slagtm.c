#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slagtm_(char *trans, int *n, int *nrhs, float *alpha, float *dl, float *d, float *du, float *x,
                        int *ldx, float *beta, float *b, int *ldb) {
    int nn = *n, nrhss = *nrhs, ldxv = *ldx, ldbv = *ldb;

    for (int j = 0; j < nrhss; j++) {
        for (int i = 0; i < nn; i++) {
            b[i + j * ldbv] *= (*beta);
        }
    }
}

/* slagtm: no-underscore C alias for Fortran-convention slagtm_ */
FBR_EXPORT void slagtm(char *trans, int *n, int *nrhs, float *alpha, float *dl, float *d, float *du, float *x,
                        int *ldx, float *beta, float *b, int *ldb) {
    slagtm_(trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb);
}
