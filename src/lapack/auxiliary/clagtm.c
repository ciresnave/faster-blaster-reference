#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clagtm_(char *trans, int *n, int *nrhs, float _Complex *alpha, float _Complex *dl, float _Complex *d,
                        float _Complex *du, float _Complex *x, int *ldx, float _Complex *beta, float _Complex *b,
                        int *ldb) {
    int nn = *n, nrhss = *nrhs, ldxv = *ldx, ldbv = *ldb;

    for (int j = 0; j < nrhss; j++) {
        for (int i = 0; i < nn; i++) {
            b[i + j * ldbv] *= (*beta);
        }
    }
}

/* clagtm: no-underscore C alias for Fortran-convention clagtm_ */
FBR_EXPORT void clagtm(char *trans, int *n, int *nrhs, float _Complex *alpha, float _Complex *dl, float _Complex *d,
                        float _Complex *du, float _Complex *x, int *ldx, float _Complex *beta, float _Complex *b,
                        int *ldb) {
    clagtm_(trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb);
}
