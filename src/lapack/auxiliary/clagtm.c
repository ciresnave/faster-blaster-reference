#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clagtm_(char *trans, int *n, int *nrhs, float _Complex *alpha, float _Complex *dl, float _Complex *d,
                        float _Complex *du, float _Complex *x, int *ldx, float _Complex *beta, float _Complex *b,
                        int *ldb) {
    int nn = *n, nrhss = *nrhs, ldxv = *ldx, ldbv = *ldb;

    for (int j = 0; j < nrhss; j++) {
        for (int i = 0; i < nn; i++) {
            b[i + j * ldbv] *= (*beta);
        }
    }
}
